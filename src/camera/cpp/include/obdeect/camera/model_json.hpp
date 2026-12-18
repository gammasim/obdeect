#pragma once

// Loads a camera model JSON file without Python (docs/camera/model.md). The steps follow
// python/obdeect/camera/model.py: the key and schema checks (a port of check() there), then the
// shared conversion obdeect::camera::source::to_model, the same code the nanobind loader runs.
//
// Number rules (see JsonSection::to_integer): json::Value keeps every number as a double, and
// json::Value::integer_literal tells whether the literal was an integer (no fraction or exponent).
// An integer field takes an integer literal in int64 range, so 3.0 is rejected as in Python. Exact
// int64 values above 2^53 are not preserved (the value is a double).
//
// Messages: key-check errors and value errors use std::invalid_argument with the same text as
// the Python ModelError and the nanobind loader. Syntax errors are std::invalid_argument too
// ("<name>: not valid JSON (...)"). A file that cannot be opened is std::runtime_error.

#include "obdeect/camera/model.hpp"
#include "obdeect/camera/model_source.hpp"
#include "obdeect/stream/json.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace obdeect::camera {

namespace json = obdeect::stream::json;

namespace json_model {

using Kind = json::Value::Kind;

// ---- Python-style rendering for messages (repr of a JSON value) ----

inline std::string py_number(double d) {
  if (std::isfinite(d) && d == std::trunc(d) && std::fabs(d) < 1e15)
    return std::to_string(static_cast<long long>(d));
  char buf[64];
  const auto result = std::to_chars(buf, buf + sizeof buf, d);
  return std::string(buf, result.ptr);
}

inline std::string py_string_repr(const std::string &s) {
  const char quote =
      (s.find('\'') != std::string::npos && s.find('"') == std::string::npos) ? '"' : '\'';
  std::string out(1, quote);
  for (const char c : s) {
    const auto u = static_cast<unsigned char>(c);
    if (c == quote || c == '\\') {
      out += '\\';
      out += c;
    } else if (c == '\n') {
      out += "\\n";
    } else if (c == '\r') {
      out += "\\r";
    } else if (c == '\t') {
      out += "\\t";
    } else if (u < 0x20 || u == 0x7f) {
      constexpr char hex[] = "0123456789abcdef";
      out += "\\x";
      out += hex[u >> 4];
      out += hex[u & 0xf];
    } else {
      out += c;
    }
  }
  out += quote;
  return out;
}

inline std::string py_repr(const json::Value &v) {
  switch (v.kind()) {
  case Kind::null:
    return "None";
  case Kind::boolean:
    return std::get<bool>(v.data) ? "True" : "False";
  case Kind::number:
    return py_number(std::get<double>(v.data));
  case Kind::string:
    return py_string_repr(std::get<std::string>(v.data));
  case Kind::array: {
    std::string out = "[";
    bool first = true;
    for (const json::Value &item : std::get<json::Value::Array>(v.data)) {
      out += first ? "" : ", ";
      out += py_repr(item);
      first = false;
    }
    return out + "]";
  }
  case Kind::object: {
    const auto &object = std::get<json::Value::Object>(v.data);
    std::string out = "{";
    for (std::size_t i = 0; i < object.names.size(); ++i) {
      out += i ? ", " : "";
      out += py_string_repr(object.names[i]) + ": " + py_repr(object.values[i]);
    }
    return out + "}";
  }
  }
  return "";
}

// Python str(): a string is itself, anything else its repr.
inline std::string py_str(const json::Value &v) {
  return v.kind() == Kind::string ? std::get<std::string>(v.data) : py_repr(v);
}

// ---- Section over json::Value (the interface of model_source.hpp) ----

class JsonSection {
public:
  JsonSection(const json::Value &value, std::string path) : value_(&value), path_(std::move(path)) {
    if (value.kind() != Kind::object)
      source::bad(path_, "expected a dictionary");
  }

  [[nodiscard]] std::string where(const char *key) const { return path_ + "." + key; }

  [[nodiscard]] bool has_value(const char *key) const {
    const json::Value *v = value_->find(key);
    return v && v->kind() != Kind::null;
  }

  [[nodiscard]] JsonSection section(const char *key) const { return {get(key), where(key)}; }

  [[nodiscard]] JsonSection element(const char *key, std::size_t i) const {
    return {list(key)[i], where(key) + "[" + std::to_string(i) + "]"};
  }

  [[nodiscard]] std::size_t count(const char *key) const { return list(key).size(); }

  [[nodiscard]] std::size_t member_count(const char *key, std::size_t i) const {
    const json::Value &m = list(key)[i];
    if (m.kind() != Kind::array)
      source::bad(where(key), "expected a list per member");
    return std::get<json::Value::Array>(m.data).size();
  }

  [[nodiscard]] std::int64_t member_integer(const char *key, std::size_t i, std::size_t j) const {
    return to_integer(std::get<json::Value::Array>(list(key)[i].data)[j], where(key));
  }

  [[nodiscard]] bool flag(const char *key) const {
    const json::Value &v = get(key);
    if (v.kind() != Kind::boolean)
      source::bad(where(key), "expected true or false");
    return std::get<bool>(v.data);
  }

  [[nodiscard]] double real(const char *key) const { return to_real(get(key), where(key)); }

  [[nodiscard]] std::int64_t integer(const char *key) const {
    return to_integer(get(key), where(key));
  }

  [[nodiscard]] std::string text(const char *key) const {
    const json::Value &v = get(key);
    if (v.kind() != Kind::string)
      source::bad(where(key), "expected a string");
    return std::get<std::string>(v.data);
  }

  [[nodiscard]] std::vector<double> reals(const char *key) const {
    std::vector<double> out;
    const std::string w = where(key);
    for (const json::Value &item : list(key))
      out.push_back(to_real(item, w));
    return out;
  }

  template <class Int> [[nodiscard]] std::vector<Int> integers(const char *key) const {
    std::vector<Int> out;
    const std::string w = where(key);
    for (const json::Value &item : list(key))
      out.push_back(source::integer_in_range<Int>(to_integer(item, w), w));
    return out;
  }

  [[nodiscard]] std::vector<std::int64_t> signed_integers(const char *key) const {
    std::vector<std::int64_t> out;
    const std::string w = where(key);
    for (const json::Value &item : list(key))
      out.push_back(to_integer(item, w));
    return out;
  }

  [[nodiscard]] Curve curve(const char *key) const {
    const JsonSection c = section(key);
    return Curve{c.reals("x"), c.reals("y")};
  }

private:
  [[nodiscard]] const json::Value &get(const char *key) const {
    const json::Value *v = value_->find(key);
    if (!v)
      source::bad(where(key), "missing");
    return *v;
  }

  [[nodiscard]] const json::Value::Array &list(const char *key) const {
    const json::Value &v = get(key);
    if (v.kind() != Kind::array)
      source::bad(where(key), "expected a list");
    return std::get<json::Value::Array>(v.data);
  }

  static double to_real(const json::Value &v, const std::string &w) {
    if (v.kind() != Kind::number)
      source::bad(w, "expected a number");
    const double out = std::get<double>(v.data);
    if (!std::isfinite(out))
      source::bad(w, "expected a finite number");
    return out;
  }

  // See the header note: only an integer literal is an integer (3.0 is not).
  static std::int64_t to_integer(const json::Value &v, const std::string &w) {
    if (v.kind() != Kind::number || !v.integer_literal)
      source::bad(w, "expected an integer");
    const double d = std::get<double>(v.data);
    if (!std::isfinite(d))
      source::bad(w, "expected an integer");
    // -2^63 is representable; 2^63 is not.
    if (d < -9223372036854775808.0 || d >= 9223372036854775808.0)
      source::bad(w, "integer out of range");
    return static_cast<std::int64_t>(d);
  }

  const json::Value *value_;
  std::string path_;
};

// ---- Key and schema checks: a port of obdeect/camera/model.py check() ----

using Keys = std::vector<std::string_view>;

inline Keys concat(std::initializer_list<Keys> parts) {
  Keys out;
  for (const Keys &p : parts)
    out.insert(out.end(), p.begin(), p.end());
  return out;
}

inline constexpr std::string_view kSchema = "obdeect.camera.model";
inline constexpr std::string_view kSchemaVersion = "1.0.0";

inline const Keys kCurve{"x", "y"};
inline const Keys kTable{"u", "v", "values"};
inline const Keys kLayout{
    "id", "module",      "enabled",       "x",        "y",          "z", "nx", "ny",
    "nz", "relative_qe", "relative_gain", "nsb_rate", "time_offset"};
inline const Keys kTop{"schema", "schema_version", "name", "camera", "conditions",
                       "run",    "provenance"};
inline const Keys kTopOptional{"optics"};
inline const Keys kCamera{"pixels",    "entrance", "photodetector", "signal_chain",
                          "digitiser", "readout",  "trigger"};
inline const Keys kPixels{"shape",        "size",   "rotation",   "frame",
                          "mirror_class", "layout", "light_guide"};
inline const Keys kPixelsOptional{"light_guide", "frame", "mirror_class"};
inline const Keys kEntrance{"window", "transmission"};
inline const Keys kEntranceOptional{"transmission"};
inline const Keys kPhotodetector{
    "type",   "detection_efficiency", "collection_efficiency", "gain", "sipm", "pmt",
    "timing", "single_pe_response",   "equalisation"};
inline const Keys kPhotodetectorOptional{"sipm", "pmt"};
inline const Keys kRelativeSigma{"relative_sigma"};
inline const Keys kSipm{"cell_count"};
inline const Keys kPmt{"transit_time", "transit_time_first_dynode", "first_dynode_fraction",
                       "gain_index", "relative_sigma"};
inline const Keys kTiming{"measurement_error", "photon_jitter", "event_sigma"};
inline const Keys kTimingOptional{"measurement_error", "event_sigma"};
inline const Keys kSpe{"amplitude_pdf", "amplitude_pdf_nsb"};
inline const Keys kSpeOptional{"amplitude_pdf_nsb"};
inline const Keys kEqualisation{"flatfielding"};
inline const Keys kSignalChain{"coupling", "gain_channels"};
inline const Keys kSignalChainOptional{"photon_delay", "sensitivity_shared_between_gains",
                                       "transit_time_compensation"};
inline const Keys kTtc{"step", "error"};
inline const Keys kGainChannel{"name",     "pulse_shape", "amplitude",
                               "pedestal", "noise",       "saturation"};
inline const Keys kGainChannelOptional{"intensity_templates", "pedestal_sigma",
                                       "pedestal_event_sigma", "pedestal_calibration_sigma",
                                       "sensitivity_relative_sigma"};
inline const Keys kIntensityTemplate{"intensity", "pulse_shape"};
inline const Keys kDigitiser{"sampling_rate"};
inline const Keys kReadout{"window"};
inline const Keys kReadoutWindow{"bins", "offset"};
inline const Keys kTrigger{"algorithm", "groups", "delay_compensation", "time_step"};
inline const Keys kTriggerOptional{"current_limit", "pixel_signal", "analog_sum",
                                   "majority",      "digital_sum",  "sector_output"};
inline const Keys kCurrentLimit{"limit", "spe_norm", "elementary_charge_c"};
inline const Keys kPixelSignal{"amplitude", "coupling", "pulse_shape"};
inline const Keys kAnalogSum{"threshold", "clipping", "offset"};
inline const Keys kMajority{"threshold",          "threshold_scaling", "gate_length",
                            "gate_strict",        "hysteresis",        "signal_integral_threshold",
                            "output_amplitude",   "rise_time",         "fall_time",
                            "time_over_threshold"};
inline const Keys kMajorityOptional{"threshold_sigma", "gate_length_sigma",
                                    "time_over_threshold_sigma", "output_amplitude_sigma_percent",
                                    "multiplicity_offset"};
inline const Keys kDigitalSum{
    "threshold",          "clipping",     "input_threshold", "offset",   "pedestal_subtraction",
    "pre_clipping",       "shaping",      "shaping_centre",  "prescale", "presummation_limit",
    "presummation_shift", "zero_clipping"};
inline const Keys kPrescale{"multiplier", "divisor"};
inline const Keys kSectorOutput{"minimum_time", "minimum_signal_sum"};
inline const Keys kGroup{"id", "pixels", "required", "multiplicity"};
inline const Keys kGroupOptional{"presum_from"};
inline const Keys kConditions{"night_sky"};
inline const Keys kNightSky{"airmass_scaling"};
inline const Keys kAirmass{"airglow_fraction", "extinction_coefficient"};
inline const Keys kOptics{"focal_length", "effective_focal_length"};
inline const Keys kRun{"analog_step", "trace_start", "trace_length"};
inline const Keys kRunOptional{"trigger_path_offset", "trigger_length", "min_photons",
                               "min_photoelectrons", "store_photoelectrons"};
inline const Keys kProvenance{"model_version", "telescope", "parameters"};
inline const Keys kProvenanceOptional{"ignored", "applied_upstream"};
inline const Keys kUpstream{"name", "applied_by", "value"};

inline bool contains(const Keys &keys, std::string_view key) {
  return std::find(keys.begin(), keys.end(), key) != keys.end();
}

inline std::string joined(std::vector<std::string> names) {
  std::sort(names.begin(), names.end());
  std::string list;
  for (const std::string &name : names)
    list += (list.empty() ? "" : ", ") + name;
  return list;
}

// Python _keys(section, where, required, optional): an object with every required key that is not
// optional, and no key outside required and optional. Missing keys are reported before unknown
// keys, both sorted.
inline void check_keys(const json::Value &section, const std::string &where, const Keys &required,
                       const Keys &optional = {}) {
  if (section.kind() != Kind::object)
    source::bad(where, "expected an object");
  const auto &object = std::get<json::Value::Object>(section.data);
  std::vector<std::string> missing;
  for (const std::string_view key : required)
    if (!contains(optional, key) && !section.find(key))
      missing.emplace_back(key);
  if (!missing.empty())
    source::bad(where, "missing " + joined(missing));
  std::vector<std::string> unknown;
  for (const std::string &name : object.names)
    if (!contains(required, name) && !contains(optional, name))
      unknown.push_back(name);
  if (!unknown.empty())
    source::bad(where, "unknown " + joined(unknown));
}

// Python `value.get(key) is not None` for an optional key.
inline bool present(const json::Value &section, std::string_view key) {
  const json::Value *v = section.find(key);
  return v && v->kind() != Kind::null;
}

inline const json::Value &at(const json::Value &section, std::string_view key) {
  return *section.find(key);
}

inline void check_curve(const json::Value &section, const std::string &where) {
  check_keys(section, where, kCurve);
}

inline bool is_in(const json::Value &v, std::initializer_list<std::string_view> names) {
  if (v.kind() != Kind::string)
    return false;
  const auto &s = std::get<std::string>(v.data);
  return std::find(names.begin(), names.end(), s) != names.end();
}

inline bool is_integer(const json::Value &v) {
  return v.kind() == Kind::number && v.integer_literal;
}

// A list value (Python len() and iteration); anything else is reported as not a list.
inline const json::Value::Array &array_of(const json::Value &v, const std::string &where) {
  if (v.kind() != Kind::array)
    source::bad(where, "expected a list");
  return std::get<json::Value::Array>(v.data);
}

// Python membership of a JSON value in a list of ids (1 == 1.0, as in Python).
inline bool same_value(const json::Value &a, const json::Value &b) {
  if (a.kind() == Kind::number && b.kind() == Kind::number)
    return std::get<double>(a.data) == std::get<double>(b.data);
  return py_repr(a) == py_repr(b);
}

inline void check_intensity_templates(const json::Value &value, const std::string &where) {
  const std::string name = where + ".intensity_templates";
  if (value.kind() != Kind::array || std::get<json::Value::Array>(value.data).size() < 2)
    source::bad(name, "expected a list of at least two templates");
  double previous = 0.0;
  bool first = true;
  std::size_t j = 0;
  for (const json::Value &entry : std::get<json::Value::Array>(value.data)) {
    const std::string w = name + "[" + std::to_string(j) + "]";
    check_keys(entry, w, kIntensityTemplate);
    const json::Value &intensity = at(entry, "intensity");
    if (intensity.kind() != Kind::number)
      source::bad(w + ".intensity", "expected a number");
    const double v = std::get<double>(intensity.data);
    if (!std::isfinite(v) || v < 1.0)
      source::bad(w + ".intensity", "expected a finite value >= 1 p.e.");
    if (!first && !(v > previous))
      source::bad(w + ".intensity", "intensities must be strictly increasing");
    previous = v;
    first = false;
    check_curve(at(entry, "pulse_shape"), w + ".pulse_shape");
    ++j;
  }
}

inline std::vector<const json::Value *> check_layout(const json::Value &layout) {
  const std::string where = "model.camera.pixels.layout";
  check_keys(layout, where, kLayout);
  const std::string ids_where = where + ".id";
  const auto &ids = array_of(at(layout, "id"), ids_where);
  const std::size_t count = ids.size();
  if (count == 0)
    source::bad(where, "no pixels");
  for (const std::string_view key : kLayout) {
    const std::string w = where + "." + std::string(key);
    if (array_of(at(layout, key), w).size() != count)
      source::bad(w, "expected " + std::to_string(count) + " values");
  }
  std::vector<const json::Value *> unique;
  for (const json::Value &id : ids) {
    const bool seen = std::any_of(unique.begin(), unique.end(),
                                  [&](const json::Value *u) { return same_value(*u, id); });
    if (seen)
      source::bad(where + ".id", "pixel ids must be unique");
    unique.push_back(&id);
  }
  return unique;
}

inline void check_window(const json::Value &value) {
  const std::string where = "model.camera.entrance.window";
  if (value.kind() == Kind::null)
    return;
  if (value.kind() != Kind::object || !value.find("type") ||
      !is_in(at(value, "type"), {"traced", "filter"}))
    source::bad(where, "expected null or a type of traced, filter");
  if (is_in(at(value, "type"), {"traced"})) {
    check_keys(value, where, {"type"});
    return;
  }
  check_keys(value, where, {"type", "filter"});
  const json::Value &table = at(value, "filter");
  check_keys(table, where + ".filter", concat({kTable, {"angle"}}));
  if (!is_in(at(table, "angle"), {"pixel_normal", "camera_axis"}))
    source::bad(where + ".filter.angle", "expected one of pixel_normal, camera_axis");
}

inline void check_photodetector(const json::Value &pd) {
  const std::string where = "model.camera.photodetector";
  check_keys(pd, where, kPhotodetector, kPhotodetectorOptional);
  if (!is_in(at(pd, "type"), {"pmt", "sipm"}))
    source::bad(where + ".type", "expected one of pmt, sipm");
  check_keys(at(pd, "detection_efficiency"), where + ".detection_efficiency",
             concat({kCurve, kRelativeSigma}), kRelativeSigma);
  check_keys(at(pd, "gain"), where + ".gain", concat({{"value"}, kRelativeSigma}), kRelativeSigma);
  if (present(pd, "sipm"))
    check_keys(at(pd, "sipm"), where + ".sipm", kSipm);
  if (present(pd, "pmt"))
    check_keys(at(pd, "pmt"), where + ".pmt", kPmt, kRelativeSigma);
  check_keys(at(pd, "timing"), where + ".timing", kTiming, kTimingOptional);
  const json::Value &spe = at(pd, "single_pe_response");
  check_keys(spe, where + ".single_pe_response", kSpe, kSpeOptional);
  check_curve(at(spe, "amplitude_pdf"), where + ".single_pe_response.amplitude_pdf");
  if (present(spe, "amplitude_pdf_nsb"))
    check_curve(at(spe, "amplitude_pdf_nsb"), where + ".single_pe_response.amplitude_pdf_nsb");
  check_keys(at(pd, "equalisation"), where + ".equalisation", kEqualisation);
}

inline void check_signal_chain(const json::Value &chain) {
  const std::string where = "model.camera.signal_chain";
  check_keys(chain, where, kSignalChain, kSignalChainOptional);
  const json::Value &gains = at(chain, "gain_channels");
  if (gains.kind() != Kind::array || std::get<json::Value::Array>(gains.data).empty())
    source::bad(where + ".gain_channels", "expected a non-empty list");
  const auto &list = std::get<json::Value::Array>(gains.data);
  constexpr std::array<std::string_view, 2> names{"high_gain", "low_gain"};
  bool ordered = list.size() <= names.size();
  for (std::size_t i = 0; ordered && i < list.size(); ++i) {
    const json::Value *name = list[i].kind() == Kind::object ? list[i].find("name") : nullptr;
    ordered = name && name->kind() == Kind::string && std::get<std::string>(name->data) == names[i];
  }
  if (!ordered)
    source::bad(where + ".gain_channels", "names must be high_gain, then low_gain");
  for (std::size_t i = 0; i < list.size(); ++i) {
    const std::string w = where + ".gain_channels[" + std::to_string(i) + "]";
    check_keys(list[i], w, concat({kGainChannel, kGainChannelOptional}), kGainChannelOptional);
    check_curve(at(list[i], "pulse_shape"), w + ".pulse_shape");
    if (list[i].find("intensity_templates"))
      check_intensity_templates(at(list[i], "intensity_templates"), w);
  }
  if (chain.find("transit_time_compensation"))
    check_keys(at(chain, "transit_time_compensation"), where + ".transit_time_compensation", kTtc);
}

inline void check_trigger(const json::Value &trigger,
                          const std::vector<const json::Value *> &pixel_ids) {
  const std::string where = "model.camera.trigger";
  check_keys(trigger, where, concat({kTrigger, kTriggerOptional}), kTriggerOptional);
  const json::Value &algorithm = at(trigger, "algorithm");
  if (!is_in(algorithm, {"analog_sum", "majority", "digital_sum"}))
    source::bad(where + ".algorithm", "expected one of analog_sum, majority, digital_sum");
  const std::string kind = std::get<std::string>(algorithm.data);
  for (const std::string_view key : {std::string_view("analog_sum"), std::string_view("majority"),
                                     std::string_view("digital_sum")})
    if (present(trigger, key) != (key == kind))
      source::bad(where + "." + std::string(key), "must be given for " + kind + " only");
  if (kind == "digital_sum") {
    if (present(trigger, "pixel_signal"))
      source::bad(where + ".pixel_signal", "not used by a digital sum");
  } else {
    if (!present(trigger, "pixel_signal"))
      source::bad(where + ".pixel_signal", "required for " + kind);
    check_keys(at(trigger, "pixel_signal"), where + ".pixel_signal", kPixelSignal);
    check_curve(at(at(trigger, "pixel_signal"), "pulse_shape"),
                where + ".pixel_signal.pulse_shape");
  }
  if (present(trigger, "current_limit"))
    check_keys(at(trigger, "current_limit"), where + ".pixel.current_limit", kCurrentLimit);
  if (present(trigger, "analog_sum"))
    check_keys(at(trigger, "analog_sum"), where + ".analog_sum", kAnalogSum);
  if (present(trigger, "majority"))
    check_keys(at(trigger, "majority"), where + ".majority", concat({kMajority, kMajorityOptional}),
               kMajorityOptional);
  if (present(trigger, "digital_sum")) {
    const json::Value &ds = at(trigger, "digital_sum");
    check_keys(ds, where + ".digital_sum", kDigitalSum);
    check_keys(at(ds, "prescale"), where + ".digital_sum.prescale", kPrescale);
  }
  if (present(trigger, "sector_output"))
    check_keys(at(trigger, "sector_output"), where + ".sector_output", kSectorOutput);
  const json::Value &groups = at(trigger, "groups");
  if (groups.kind() != Kind::array || std::get<json::Value::Array>(groups.data).empty())
    source::bad(where + ".group.definition", "expected a non-empty list");
  std::size_t i = 0;
  for (const json::Value &group : std::get<json::Value::Array>(groups.data)) {
    const std::string w = where + ".group.definition[" + std::to_string(i++) + "]";
    check_keys(group, w, concat({kGroup, kGroupOptional}), kGroupOptional);
    const json::Value &multiplicity = at(group, "multiplicity");
    if (!is_integer(multiplicity) || std::get<double>(multiplicity.data) < 1.0)
      source::bad(w + ".multiplicity", "expected an integer >= 1, found " + py_repr(multiplicity));
    const std::string members_where = w + ".pixels";
    const auto &members = array_of(at(group, "pixels"), members_where);
    std::string unknown;
    for (const json::Value &pixel : members) {
      const bool known = std::any_of(pixel_ids.begin(), pixel_ids.end(),
                                     [&](const json::Value *id) { return same_value(*id, pixel); });
      if (!known)
        unknown += (unknown.empty() ? "" : ", ") + py_repr(pixel);
    }
    if (!unknown.empty())
      source::bad(w + ".pixels", "unknown pixel ids [" + unknown + "]");
    if (array_of(at(group, "required"), w + ".required").size() != members.size())
      source::bad(w + ".required", "expected one value per member");
    if (group.find("presum_from")) {
      if (kind == "analog_sum")
        source::bad(w + ".presum_from", "not allowed for analog sums");
      if (array_of(at(group, "presum_from"), w + ".presum_from").size() != members.size())
        source::bad(w + ".presum_from", "expected one list per member");
    }
  }
}

// Mirrors check() in model.py, in the same order, so the first error is the same one.
inline void check_model(const json::Value &model) {
  check_keys(model, "model", kTop, kTopOptional);
  const json::Value &schema = at(model, "schema");
  if (schema.kind() != Kind::string || std::get<std::string>(schema.data) != kSchema)
    source::bad("model", "schema must be " + py_string_repr(std::string(kSchema)) + ", not " +
                             py_repr(schema));
  const std::string version = py_str(at(model, "schema_version"));
  const std::string major = version.substr(0, version.find('.'));
  const std::string reader_major(kSchemaVersion.substr(0, kSchemaVersion.find('.')));
  if (major != reader_major)
    source::bad("model", "unsupported schema_version " + version + " (reader " +
                             std::string(kSchemaVersion) + ")");
  const json::Value &camera = at(model, "camera");
  check_keys(camera, "model.camera", kCamera);
  const json::Value &pixels = at(camera, "pixels");
  check_keys(pixels, "model.camera.pixels", kPixels, kPixelsOptional);
  if (!is_in(at(pixels, "shape"), {"circle", "hexagon", "square"}))
    source::bad("model.camera.pixels.shape", "expected one of circle, hexagon, square");
  const std::vector<const json::Value *> pixel_ids = check_layout(at(pixels, "layout"));
  if (present(pixels, "light_guide"))
    check_curve(at(pixels, "light_guide"), "model.camera.pixels.light_guide");
  const json::Value &entrance = at(camera, "entrance");
  check_keys(entrance, "model.camera.entrance", kEntrance, kEntranceOptional);
  check_window(at(entrance, "window"));
  check_photodetector(at(camera, "photodetector"));
  check_signal_chain(at(camera, "signal_chain"));
  check_keys(at(camera, "digitiser"), "model.camera.digitiser", kDigitiser);
  const json::Value &readout = at(camera, "readout");
  check_keys(readout, "model.camera.readout", kReadout);
  check_keys(at(readout, "window"), "model.camera.readout.window", kReadoutWindow);
  check_trigger(at(camera, "trigger"), pixel_ids);
  const json::Value &conditions = at(model, "conditions");
  check_keys(conditions, "model.conditions", kConditions);
  const json::Value &night_sky = at(conditions, "night_sky");
  check_keys(night_sky, "model.conditions.night_sky", kNightSky);
  if (present(night_sky, "airmass_scaling"))
    check_keys(at(night_sky, "airmass_scaling"), "model.conditions.night_sky.airmass_scaling",
               kAirmass);
  check_keys(at(model, "run"), "model.run", concat({kRun, kRunOptional}), kRunOptional);

  const json::Value &provenance = at(model, "provenance");
  check_keys(provenance, "model.provenance", kProvenance, kProvenanceOptional);
  if (const json::Value *upstream = provenance.find("applied_upstream")) {
    // Python iterates the value: a list of entries; a string or object iterates to strings, which
    // fail the object check at [0]; other values are a TypeError in Python (reported here).
    if (upstream->kind() == Kind::array) {
      std::size_t i = 0;
      for (const json::Value &entry : std::get<json::Value::Array>(upstream->data)) {
        check_keys(entry, "model.provenance.applied_upstream[" + std::to_string(i) + "]",
                   kUpstream);
        ++i;
      }
    } else if (upstream->kind() == Kind::string) {
      if (!std::get<std::string>(upstream->data).empty())
        source::bad("model.provenance.applied_upstream[0]", "expected an object");
    } else if (upstream->kind() == Kind::object) {
      if (!std::get<json::Value::Object>(upstream->data).names.empty())
        source::bad("model.provenance.applied_upstream[0]", "expected an object");
    } else {
      source::bad("model.provenance.applied_upstream", "expected a list");
    }
  }
  if (present(model, "optics"))
    check_keys(at(model, "optics"), "model.optics", kOptics);
}

// Parses and checks; `name` labels syntax errors (the file path, or "model" for text).
inline json::Value parse_checked(std::string_view text, const std::string &name) {
  json::Value root;
  try {
    root = json::Parser::parse(text);
  } catch (const std::runtime_error &error) {
    throw std::invalid_argument(name + ": not valid JSON (" + error.what() + ")");
  }
  check_model(root);
  return root;
}

// ---- Canonical text: equal for two documents that hold the same model ----
// Object keys are sorted, strings escaped, and a number keeps its JSON kind (an integer literal
// prints as an integer, any other number as a float: 1 and 1.0 differ, as in Python's
// json.dumps(model, sort_keys=True), which this follows).

inline void canonical_string(const std::string &s, std::string &out) {
  out += '"';
  for (const char c : s) {
    const auto u = static_cast<unsigned char>(c);
    if (c == '"' || c == '\\') {
      out += '\\';
      out += c;
    } else if (u < 0x20) {
      constexpr char hex[] = "0123456789abcdef";
      out += "\\u00";
      out += hex[u >> 4];
      out += hex[u & 0xf];
    } else {
      out += c;
    }
  }
  out += '"';
}

inline void canonical_append(const json::Value &v, std::string &out) {
  switch (v.kind()) {
  case Kind::null:
    out += "null";
    return;
  case Kind::boolean:
    out += std::get<bool>(v.data) ? "true" : "false";
    return;
  case Kind::number: {
    const double d = std::get<double>(v.data);
    char buf[512];
    if (v.integer_literal) {
      // Fixed notation prints every integer digit (no exponent), for any magnitude.
      const auto result = std::to_chars(buf, buf + sizeof buf, d, std::chars_format::fixed);
      out.append(buf, result.ptr);
    } else {
      const auto result = std::to_chars(buf, buf + sizeof buf, d);
      const std::string_view text(buf, static_cast<std::size_t>(result.ptr - buf));
      out.append(text);
      if (text.find_first_of(".e") == std::string_view::npos)
        out += ".0";
    }
    return;
  }
  case Kind::string:
    canonical_string(std::get<std::string>(v.data), out);
    return;
  case Kind::array: {
    out += '[';
    bool first = true;
    for (const json::Value &item : std::get<json::Value::Array>(v.data)) {
      out += first ? "" : ",";
      canonical_append(item, out);
      first = false;
    }
    out += ']';
    return;
  }
  case Kind::object: {
    const auto &object = std::get<json::Value::Object>(v.data);
    std::vector<std::size_t> order(object.names.size());
    for (std::size_t i = 0; i < order.size(); ++i)
      order[i] = i;
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b) { return object.names[a] < object.names[b]; });
    out += '{';
    bool first = true;
    for (const std::size_t i : order) {
      out += first ? "" : ",";
      canonical_string(object.names[i], out);
      out += ':';
      canonical_append(object.values[i], out);
      first = false;
    }
    out += '}';
    return;
  }
  }
}

inline std::string canonical_text(const json::Value &root) {
  std::string out;
  canonical_append(root, out);
  return out;
}

} // namespace json_model

// Loads and validates a camera model from JSON text (the schema of docs/camera/model.md).
inline CameraModel load_camera_model_json(std::string_view text) {
  const json::Value root = json_model::parse_checked(text, "model");
  return source::to_model(json_model::JsonSection(root, "model"));
}

// A checked camera model file: the model, and the canonical text of its document (see
// json_model::canonical_text), by which the models of one run are compared.
struct CameraModelFile {
  CameraModel model;
  std::string canonical;
};

// Loads and validates a camera model from a JSON file; errors name the file.
inline CameraModelFile load_camera_model_document(const std::filesystem::path &path) {
  std::ifstream file(path, std::ios::binary);
  if (!file)
    throw std::runtime_error("cannot open camera model file " + path.string());
  std::ostringstream buffer;
  buffer << file.rdbuf();
  const std::string text = buffer.str();
  const json::Value root = json_model::parse_checked(text, path.string());
  return CameraModelFile{source::to_model(json_model::JsonSection(root, "model")),
                         json_model::canonical_text(root)};
}

// Loads and validates a camera model from a JSON file.
inline CameraModel load_camera_model_file(const std::filesystem::path &path) {
  return load_camera_model_document(path).model;
}

} // namespace obdeect::camera
