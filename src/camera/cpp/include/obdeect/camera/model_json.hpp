#pragma once

// Loads a camera model JSON file without Python (docs/camera/model.md): the key and schema checks
// (check_model, the only definition of the key tables; the Python check() calls it through
// _core.check_model), then the shared conversion obdeect::camera::source::to_model, the same code
// the nanobind loader runs.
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
inline constexpr std::string_view kSchemaVersion = "0.1.0";

inline const Keys kTop{"schema",     "schema_version", "name",        "pixel_shape",
                       "pixel_size", "pixel_rotation", "pixel_frame", "mirror_class",
                       "pixels",     "detection",      "spe",         "electronics",
                       "trigger",    "provenance",     "variations",  "optics"};
inline const Keys kTopOptional{"variations", "optics", "pixel_frame", "mirror_class"};
inline const Keys kCurve{"x", "y"};
inline const Keys kTable{"u", "v", "values"};
inline const Keys kPixelColumns{"x",          "y",        "z",          "nx",      "ny",
                                "nz",         "id",       "module",     "enabled", "qe_scale",
                                "gain_scale", "nsb_rate", "time_offset"};
inline const Keys kOptics{"focal_length", "effective_focal_length"};
inline const Keys kDetection{
    "quantum_efficiency",  "filter",     "filter_angle", "light_guide", "collection_efficiency",
    "camera_transmission", "pixel_cells"};
inline const Keys kDetectionOptional{"filter", "filter_angle", "camera_transmission", "light_guide",
                                     "pixel_cells"};
inline const Keys kSpe{"amplitude_pdf", "time_jitter", "amplitude_pdf_nsb"};
inline const Keys kSpeOptional{"amplitude_pdf_nsb"};
inline const Keys kElectronics{"sampling_rate",
                               "n_samples",
                               "readout_offset",
                               "analog_step",
                               "trace_start",
                               "trace_length",
                               "gains",
                               "fadc_ac_coupled",
                               "disc_ac_coupled",
                               "trigger_path_offset",
                               "photon_delay",
                               "pixel_current",
                               "nsb_autoscale_airmass",
                               "saturation_grouping_window_ns"};
inline const Keys kElectronicsOptional{
    "fadc_ac_coupled", "disc_ac_coupled",       "trigger_path_offset",          "photon_delay",
    "pixel_current",   "nsb_autoscale_airmass", "saturation_grouping_window_ns"};
inline const Keys kPixelCurrent{"limit_ua", "pm_gain", "spe_norm", "elementary_charge_c"};
inline const Keys kGain{"pulse_shape",
                        "amplitude",
                        "pedestal",
                        "noise",
                        "max_signal",
                        "response_templates",
                        "saturation_grouping_window_ns"};
inline const Keys kGainOptional{"response_templates", "saturation_grouping_window_ns"};
inline const Keys kResponseTemplate{"intensity", "pulse_shape"};
inline const Keys kTriggerAnalogPath{"pulse_shape", "amplitude"};
inline const Keys kTriggerSkip{"min_photons", "min_photoelectrons", "store_photoelectrons"};
inline const Keys kTriggerSim{"threshold_scale",  "time_over_threshold", "sigsum_over_threshold",
                              "gate_strict",      "output_amplitude",    "output_rise_time",
                              "output_fall_time", "multiplicity_offset", "min_time",
                              "min_sigsum",       "asum_shape",          "asum_offset"};
inline const Keys kTriggerDsum{"dsum_pedsub",       "dsum_pre_clipping", "dsum_shape",
                               "dsum_shape_offset", "dsum_offset",       "dsum_ignore_below",
                               "dsum_zero_clip",    "dsum_prescale",     "dsum_presum_shift",
                               "dsum_presum_max"};
inline const Keys kTriggerOptional =
    concat({kTriggerAnalogPath, kTriggerSim, kTriggerDsum, kTriggerSkip});
inline const Keys kTrigger = concat(
    {{"kind", "groups", "threshold", "clipping", "gate_length", "hysteresis", "time_step", "delay"},
     kTriggerOptional});
inline const Keys kGroup{"pixels", "required", "multiplicity", "presum_from"};
inline const Keys kGroupOptional{"presum_from"};
inline const Keys kProvenance{"model_version", "telescope", "parameters", "ignored",
                              "applied_upstream"};
inline const Keys kProvenanceOptional{"ignored", "applied_upstream"};
inline const Keys kUpstream{"name", "applied_by", "value"};
inline const Keys kVariations{"qe_relative_sigma",
                              "gain_relative_sigma",
                              "voltage_relative_sigma",
                              "sensitivity_relative_sigma",
                              "pedestal_sigma",
                              "discriminator_threshold_sigma",
                              "discriminator_gate_length_sigma",
                              "discriminator_time_over_threshold_sigma",
                              "transit_time_sigma",
                              "pedestal_event_sigma",
                              "pedestal_calibration_sigma",
                              "flatfielding",
                              "voltage",
                              "sensitivity_shared_between_gains",
                              "transit_time_error",
                              "transit_time_compensate_step",
                              "transit_time_compensate_error",
                              "discriminator_output_var_percent"};
inline const Keys kVariationsOptional{"pedestal_calibration_sigma",
                                      "sensitivity_shared_between_gains",
                                      "transit_time_error",
                                      "transit_time_compensate_step",
                                      "transit_time_compensate_error",
                                      "discriminator_output_var_percent"};
inline const Keys kVariationsLists{"sensitivity_relative_sigma", "pedestal_sigma",
                                   "pedestal_event_sigma", "pedestal_calibration_sigma"};
inline const Keys kVoltage{"transit_time", "transit_time_first_dynode", "first_dynode_fraction",
                           "gain_index"};

inline bool contains(const Keys &keys, std::string_view key) {
  return std::find(keys.begin(), keys.end(), key) != keys.end();
}

// An object with every required key except the optional ones, and no key
// outside the required set. Missing keys are reported before unknown keys, both sorted.
inline void check_keys(const json::Value &section, const std::string &where, const Keys &required,
                       const Keys &optional = {}) {
  if (section.kind() != Kind::object)
    source::bad(where, "expected an object");
  const auto &object = std::get<json::Value::Object>(section.data);
  std::vector<std::string> missing;
  for (const std::string_view key : required)
    if (!contains(optional, key) && !section.find(key))
      missing.emplace_back(key);
  if (!missing.empty()) {
    std::sort(missing.begin(), missing.end());
    std::string list;
    for (const std::string &name : missing)
      list += (list.empty() ? "" : ", ") + name;
    source::bad(where, "missing " + list);
  }
  std::vector<std::string> unknown;
  for (const std::string &name : object.names)
    if (!contains(required, name))
      unknown.push_back(name);
  if (!unknown.empty()) {
    std::sort(unknown.begin(), unknown.end());
    std::string list;
    for (const std::string &name : unknown)
      list += (list.empty() ? "" : ", ") + name;
    source::bad(where, "unknown " + list);
  }
}

// Python `value.get(key) is not None` for an optional key.
inline bool present(const json::Value &section, std::string_view key) {
  const json::Value *v = section.find(key);
  return v && v->kind() != Kind::null;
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

inline void check_variations(const json::Value &v) {
  check_keys(v, "model.variations", kVariations, kVariationsOptional);
  for (const std::string_view key : kVariationsLists) {
    const json::Value *item = v.find(key);
    if (item && item->kind() != Kind::array)
      source::bad(std::string("model.variations.") + std::string(key),
                  "expected a list (one value per gain)");
  }
  const json::Value *flat = v.find("flatfielding");
  if (flat->kind() != Kind::boolean)
    source::bad("model.variations.flatfielding", "expected true or false");
  const json::Value *shared = v.find("sensitivity_shared_between_gains");
  if (shared && shared->kind() != Kind::boolean)
    source::bad("model.variations.sensitivity_shared_between_gains", "expected true or false");
  check_keys(*v.find("voltage"), "model.variations.voltage", kVoltage);
}

// Structure check of a model document: schema name and version, keys, enumerations.
inline void check_model(const json::Value &model) {
  check_keys(model, "model", kTop, kTopOptional);
  const json::Value &schema = *model.find("schema");
  if (schema.kind() != Kind::string || std::get<std::string>(schema.data) != kSchema)
    source::bad("model", "schema must be " + py_string_repr(std::string(kSchema)) + ", not " +
                             py_repr(schema));
  const std::string version = py_str(*model.find("schema_version"));
  if (version != kSchemaVersion)
    source::bad("model", "unsupported schema_version " + version + " (expected " +
                             std::string(kSchemaVersion) + ")");
  if (!is_in(*model.find("pixel_shape"), {"circle", "hexagon", "square"}))
    source::bad("model.pixel_shape", "expected one of circle, hexagon, square");
  check_keys(*model.find("pixels"), "model.pixels", kPixelColumns);

  const json::Value &detection = *model.find("detection");
  check_keys(detection, "model.detection", kDetection, kDetectionOptional);
  check_curve(*detection.find("quantum_efficiency"), "model.detection.quantum_efficiency");
  if (present(detection, "filter"))
    check_keys(*detection.find("filter"), "model.detection.filter", kTable);
  if (present(detection, "filter_angle")) {
    if (!is_in(*detection.find("filter_angle"), {"pixel_normal", "camera_axis"}))
      source::bad("model.detection.filter_angle", "expected one of pixel_normal, camera_axis");
    if (!present(detection, "filter"))
      source::bad("model.detection.filter_angle", "needs a detection filter table");
  }
  if (present(detection, "light_guide"))
    check_curve(*detection.find("light_guide"), "model.detection.light_guide");

  const json::Value &spe = *model.find("spe");
  check_keys(spe, "model.spe", kSpe, kSpeOptional);
  check_curve(*spe.find("amplitude_pdf"), "model.spe.amplitude_pdf");
  if (present(spe, "amplitude_pdf_nsb"))
    check_curve(*spe.find("amplitude_pdf_nsb"), "model.spe.amplitude_pdf_nsb");

  const json::Value &electronics = *model.find("electronics");
  check_keys(electronics, "model.electronics", kElectronics, kElectronicsOptional);
  const json::Value &gains = *electronics.find("gains");
  if (gains.kind() != Kind::array || std::get<json::Value::Array>(gains.data).empty())
    source::bad("model.electronics.gains", "expected a non-empty list");
  std::size_t g = 0;
  for (const json::Value &gain : std::get<json::Value::Array>(gains.data)) {
    const std::string where = "model.electronics.gains[" + std::to_string(g) + "]";
    check_keys(gain, where, kGain, kGainOptional);
    check_curve(*gain.find("pulse_shape"), where + ".pulse_shape");
    if (present(gain, "response_templates")) {
      const json::Value &templates = *gain.find("response_templates");
      if (templates.kind() != Kind::array)
        source::bad(where + ".response_templates", "expected a list");
      std::size_t r = 0;
      for (const json::Value &response : std::get<json::Value::Array>(templates.data)) {
        const std::string response_where = where + ".response_templates[" + std::to_string(r) + "]";
        check_keys(response, response_where, kResponseTemplate);
        check_curve(*response.find("pulse_shape"), response_where + ".pulse_shape");
        ++r;
      }
    }
    ++g;
  }
  if (present(electronics, "pixel_current"))
    check_keys(*electronics.find("pixel_current"), "model.electronics.pixel_current",
               kPixelCurrent);
  if (present(electronics, "nsb_autoscale_airmass")) {
    const json::Value &airmass = *electronics.find("nsb_autoscale_airmass");
    bool ok =
        airmass.kind() == Kind::array && std::get<json::Value::Array>(airmass.data).size() == 2;
    if (ok)
      for (const json::Value &v : std::get<json::Value::Array>(airmass.data))
        ok = ok && v.kind() == Kind::number;
    if (!ok)
      source::bad("model.electronics.nsb_autoscale_airmass", "expected [fraction, extinction]");
  }

  const json::Value &trigger = *model.find("trigger");
  check_keys(trigger, "model.trigger", kTrigger, kTriggerOptional);
  if (!is_in(*trigger.find("kind"), {"analog_sum", "majority", "digital_sum"}))
    source::bad("model.trigger.kind", "expected one of analog_sum, majority, digital_sum");
  if (!is_in(*trigger.find("kind"), {"digital_sum"})) {
    // Python sorts the analog path keys: amplitude, then pulse_shape.
    for (const std::string_view key :
         {std::string_view("amplitude"), std::string_view("pulse_shape")})
      if (!present(trigger, key))
        source::bad("model.trigger", "missing " + std::string(key) + " (analog trigger path)");
    check_curve(*trigger.find("pulse_shape"), "model.trigger.pulse_shape");
  }
  const json::Value &groups = *trigger.find("groups");
  if (groups.kind() != Kind::array || std::get<json::Value::Array>(groups.data).empty())
    source::bad("model.trigger.groups", "expected a non-empty list");
  std::size_t k = 0;
  for (const json::Value &group : std::get<json::Value::Array>(groups.data)) {
    check_keys(group, "model.trigger.groups[" + std::to_string(k) + "]", kGroup, kGroupOptional);
    ++k;
  }

  const json::Value &provenance = *model.find("provenance");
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

  if (present(model, "variations"))
    check_variations(*model.find("variations"));
  if (present(model, "optics"))
    check_keys(*model.find("optics"), "model.optics", kOptics);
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
