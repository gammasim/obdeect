#pragma once

// The array part of `obdeect camera run`: the array decision of each array event, the readout
// mask of --array-config, the MC truth and the EventIO output. The C++ counterpart of
// _stream_array_config, _check_array_telescopes, _require_pointing, _summaries, _decide_events,
// _array_fields, _apply_readout_mask, _hessio_primary, _core_at_reuse, _mc_truth,
// _write_mc_run_header and _write_eventio in python/obdeect/camera/cli.py. Errors are
// std::invalid_argument (the messages follow the Python ones).

#include "obdeect/camera/array_config.hpp"
#include "obdeect/camera/array_trigger.hpp"
#include "obdeect/camera/eventio_output.hpp"
#include "obdeect/camera/model_json.hpp"
#include "obdeect/camera/run.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace obdeect::camera::run {

// Python list repr of integers: [1, 2].
inline std::string id_list(const std::vector<std::uint32_t> &ids) {
  std::string out = "[";
  for (std::size_t i = 0; i < ids.size(); ++i) {
    out += (i == 0 ? "" : ", ") + std::to_string(ids[i]);
  }
  return out + "]";
}

// The array of a stream without --array-config: the stream's telescope positions, one group per
// telescope (multiplicity 1), so every triggered telescope is read out; no delays.
inline ArrayConfig
stream_array_config(const std::set<std::uint32_t> &telescopes,
                    const std::map<std::uint32_t, std::array<double, 3>> &positions) {
  std::vector<std::uint32_t> no_position;
  for (const std::uint32_t t : telescopes) {
    if (positions.count(t) == 0) {
      no_position.push_back(t);
    }
  }
  if (!no_position.empty()) {
    throw std::invalid_argument("telescopes " + id_list(no_position) +
                                " have no position in the stream (x_m, y_m, z_m); give "
                                "--array-config");
  }
  ArrayConfig out;
  for (const std::uint32_t t : telescopes) {
    const auto &p = positions.at(t);
    out.decide.telescopes.push_back(ArrayTelescope{t, p[0], p[1], p[2]});
    CoincidenceGroup group;
    group.telescopes = {t};
    group.multiplicity = 1;
    group.window = 1.0;
    group.hard_stereo = false;
    out.decide.groups.push_back(group);
  }
  return out;
}

// Every telescope of the stream (the first n_stream records) must be in the array configuration.
inline void check_array_telescopes(const ArrayConfig &array,
                                   const std::vector<EventRecord> &records, std::size_t n_stream) {
  std::set<std::uint32_t> known;
  for (const ArrayTelescope &t : array.decide.telescopes) {
    known.insert(t.telescope);
  }
  std::set<std::uint32_t> absent;
  for (std::size_t i = 0; i < n_stream; ++i) {
    if (known.count(records[i].telescope) == 0) {
      absent.insert(records[i].telescope);
    }
  }
  if (!absent.empty()) {
    throw std::invalid_argument("--array-config lacks telescopes " +
                                id_list(std::vector<std::uint32_t>(absent.begin(), absent.end())) +
                                " of the stream");
  }
}

// The telescope pointing (zenith, azimuth [rad]) of the array decision, or an error naming the
// sources of it (`use`: what needs it).
inline std::array<double, 2> require_pointing(const std::optional<std::array<double, 2>> &pointing,
                                              const std::string &use) {
  if (!pointing) {
    throw std::invalid_argument(
        use + " needs the telescope pointing: give --pointing-zenith-deg and "
              "--pointing-azimuth-deg, pointing_zenith and pointing_azimuth in --array-config, or "
              "the run keys telescope_pointing_zenith_rad and telescope_pointing_azimuth_rad of "
              "the stream (the shower direction zenith_rad, azimuth_rad of the event records is "
              "not the telescope pointing)");
  }
  return *pointing;
}

// Per-telescope summary of the array decision (fixed delay from the configuration). The trigger
// time is the ADC-frame time relative to the time origin, as the central time needs it.
inline TelescopeSummary summary_of(const EventRecord &record,
                                   const std::map<std::uint32_t, double> &delays) {
  const EventResult &e = record.result;
  TelescopeSummary s;
  s.telescope = record.telescope;
  s.status = e.skipped ? TelescopeStatus::skipped : TelescopeStatus::completed;
  s.triggered = e.local.trigger.triggered;
  s.trigger_bits = s.triggered ? 1U : 0U;
  s.time_origin = e.time_origin;
  const auto it = delays.find(record.telescope);
  s.delay = it == delays.end() ? 0.0 : it->second;
  if (s.triggered) {
    s.trigger_time = e.local.trigger.time - e.time_origin;
  }
  return s;
}

// The array decision of one array event: the stream records (indices) of one stream event with the
// same array index (reuse).
struct ArrayEvent {
  std::uint32_t event{};
  std::uint32_t reuse{};
  std::vector<std::size_t> indices; // into the records, stream order
  ArrayDecision decision;
};

// Array decisions of the stream records [first, last), in order of first appearance of
// (event, reuse). `pointing` is the telescope pointing (zenith, azimuth [rad]). The indices of the
// array events are into `records`.
inline std::vector<ArrayEvent> decide_events(const ArrayConfig &array,
                                             const std::vector<EventRecord> &records,
                                             std::size_t first, std::size_t last,
                                             const std::array<double, 2> &pointing) {
  std::vector<ArrayEvent> events;
  std::map<std::pair<std::uint32_t, std::uint32_t>, std::size_t> index;
  for (std::size_t i = first; i < last; ++i) {
    const auto key = std::make_pair(records[i].event, records[i].reuse);
    const auto [it, inserted] = index.emplace(key, events.size());
    if (inserted) {
      events.push_back(ArrayEvent{key.first, key.second, {}, {}});
    }
    events[it->second].indices.push_back(i);
  }
  for (ArrayEvent &event : events) {
    ArrayTriggerConfig config = array.decide;
    config.pointing_zenith = pointing[0];
    config.pointing_azimuth = pointing[1];
    std::vector<TelescopeSummary> summaries;
    summaries.reserve(event.indices.size());
    for (const std::size_t i : event.indices) {
      summaries.push_back(summary_of(records[i], array.delays));
    }
    event.decision = decide(config, summaries);
  }
  return events;
}

// Array decisions of the stream records (the first n_stream).
inline std::vector<ArrayEvent> decide_events(const ArrayConfig &array,
                                             const std::vector<EventRecord> &records,
                                             std::size_t n_stream,
                                             const std::array<double, 2> &pointing) {
  return decide_events(array, records, 0, n_stream, pointing);
}

// The array fields of the npz output, one row per record (pedestal rows and untriggered
// telescopes: false, and NaN for the time).
struct ArrayFields {
  std::vector<std::uint8_t> accepted;
  std::vector<std::uint8_t> in_coincidence;
  std::vector<std::uint8_t> readout;
  std::vector<double> central_time;
};

inline ArrayFields array_fields(const ArrayConfig &array, const std::vector<EventRecord> &records,
                                const std::vector<ArrayEvent> &events) {
  const std::size_t n = records.size();
  ArrayFields fields;
  fields.accepted.assign(n, 0);
  fields.in_coincidence.assign(n, 0);
  fields.readout.assign(n, 0);
  fields.central_time.assign(n, std::numeric_limits<double>::quiet_NaN());
  std::map<std::uint32_t, std::size_t> column; // telescope -> config index
  for (std::size_t k = 0; k < array.decide.telescopes.size(); ++k) {
    column[array.decide.telescopes[k].telescope] = k;
  }
  for (const ArrayEvent &event : events) {
    for (const std::size_t i : event.indices) {
      const std::size_t k = column.at(records[i].telescope);
      fields.accepted[i] = event.decision.accepted ? 1 : 0;
      fields.in_coincidence[i] = event.decision.in_coincidence[k];
      fields.readout[i] = event.decision.readout[k];
      fields.central_time[i] = event.decision.central_time[k];
    }
  }
  return fields;
}

// Drops the readout of the stream records (the first n_stream) that the array decision does not
// read out. The EventIO output reads only telescopes that the decision reads out, so it is not
// affected by the mask.
inline void apply_readout_mask(std::vector<EventRecord> &records, std::size_t n_stream,
                               const ArrayFields &fields) {
  for (std::size_t i = 0; i < n_stream; ++i) {
    EventResult &e = records[i].result;
    if (fields.readout[i] == 0 && e.read) {
      e.read = false;
      e.samples.clear();
      e.readout_start = std::numeric_limits<double>::quiet_NaN();
    }
  }
}

// CORSIKA particle codes of the stream (EVTH) to their hessio primary ids (sim_conv2hess.c);
// unknown particles are 99, nuclei 100 A + Z.
inline std::int64_t hessio_primary(std::int64_t corsika_id) {
  switch (corsika_id) {
  case 1:
    return 0;
  case 2:
    return -1;
  case 3:
    return 1;
  case 5:
    return -2;
  case 6:
    return 2;
  case 13:
    return 100;
  case 14:
    return 101;
  case 15:
    return -101;
  default:
    return corsika_id >= 100 ? corsika_id : 99;
  }
}

// The event-record fields of the MC truth that must be present (Python _EVENT_KEYS). The array
// rotation is optional: streams without it (older producers) use a rotation of 0.
inline constexpr std::array<const char *, 7> mc_event_keys{
    "primary_id",          "energy_gev", "zenith_rad", "azimuth_rad",
    "first_interaction_m", "core_x_m",   "core_y_m"};

inline const obdeect::stream::Value &metadata_value(const Metadata &record, const char *key,
                                                    std::uint32_t event) {
  const auto it = record.find(key);
  if (it == record.end()) {
    throw std::invalid_argument("event " + std::to_string(event) + ": no " + key);
  }
  return it->second;
}

inline double metadata_number(const Metadata &record, const char *key, std::uint32_t event) {
  const obdeect::stream::Value &v = metadata_value(record, key, event);
  if (const auto *d = std::get_if<double>(&v)) {
    return *d;
  }
  if (const auto *i = std::get_if<std::int64_t>(&v)) {
    return static_cast<double>(*i);
  }
  throw std::invalid_argument("event " + std::to_string(event) + ": " + key + " must be a number");
}

// Shower core (m) at one array index: the stream has one value per index of the record's list.
inline double core_at_reuse(const Metadata &record, const char *key, std::uint32_t reuse,
                            std::uint32_t event) {
  const obdeect::stream::Value &v = metadata_value(record, key, event);
  if (const auto *list = std::get_if<std::vector<double>>(&v)) {
    if (reuse >= list->size()) {
      throw std::invalid_argument("event " + std::to_string(event) + ": array index " +
                                  std::to_string(reuse) + " has no " + key + " (the record has " +
                                  std::to_string(list->size()) + ")");
    }
    return (*list)[reuse];
  }
  if (std::holds_alternative<double>(v)) {
    throw std::invalid_argument("object of type 'float' has no len()");
  }
  if (std::holds_alternative<std::int64_t>(v)) {
    throw std::invalid_argument("object of type 'int' has no len()");
  }
  throw std::invalid_argument("event " + std::to_string(event) + ": " + key + " must be a list");
}

// MC truth of an array event (shower and photo-electron sums; Python _mc_truth). Absent without an
// event record of the stream that has all the EVTH values. `array_index` selects the reuse of an
// event without telescope events (no indices).
struct McTruth {
  eventio_output::McShower shower;
  std::vector<std::uint32_t> telescopes;
  std::vector<std::int32_t> npe;
  std::vector<double> photons;
  std::vector<double> photons_atm_qe;
};

// Photons of the MC truth: at the telescope's fiducial sphere (the photons_fiducial of the stream);
// without it (as for the telescope runs of artificial light sources) the weight sum of the photons
// entering the camera, which is zero for a pedestal event.
inline double fiducial_photons(const EventResult &e) {
  return std::isnan(e.photons_fiducial) ? e.counts.weight_in : e.photons_fiducial;
}

inline std::optional<McTruth> mc_truth(std::uint32_t event, const std::vector<EventRecord> &records,
                                       const std::vector<std::size_t> &indices,
                                       const std::map<std::uint32_t, Metadata> &events,
                                       std::optional<std::uint32_t> array_index = std::nullopt) {
  const auto it = events.find(event);
  if (it == events.end()) {
    return std::nullopt;
  }
  const Metadata &record = it->second;
  for (const char *key : mc_event_keys) {
    if (record.count(key) == 0) {
      return std::nullopt;
    }
  }
  // The reuse of the telescope events; a given array index is the one of a reuse without them.
  const std::uint32_t reuse =
      array_index ? *array_index : (indices.empty() ? 0U : records[indices.front()].reuse);
  McTruth truth;
  const auto primary = metadata_number(record, "primary_id", event);
  truth.shower.shower = event;
  truth.shower.primary_id =
      static_cast<std::int32_t>(hessio_primary(static_cast<std::int64_t>(primary)));
  truth.shower.energy_gev = metadata_number(record, "energy_gev", event);
  const double array_rotation = record.count("array_rotation_rad") == 0
                                    ? 0.0
                                    : metadata_number(record, "array_rotation_rad", event);
  truth.shower.azimuth_rad =
      eventio_output::hessio_azimuth(metadata_number(record, "azimuth_rad", event), array_rotation);
  truth.shower.altitude_rad = std::numbers::pi / 2.0 - metadata_number(record, "zenith_rad", event);
  // hessio: the height is the absolute value of EVTH word 7 (sim_conv2hess.c: h1int).
  truth.shower.first_interaction_m =
      std::fabs(metadata_number(record, "first_interaction_m", event));
  // hessio: the core is -0.01 * TELOFF (sim_skeleton.c:1003); the stream keeps TELOFF / 100.
  truth.shower.core_x_m = -core_at_reuse(record, "core_x_m", reuse, event);
  truth.shower.core_y_m = -core_at_reuse(record, "core_y_m", reuse, event);
  for (const std::size_t i : indices) {
    const EventRecord &r = records[i];
    truth.telescopes.push_back(r.telescope);
    truth.npe.push_back(static_cast<std::int32_t>(r.result.local.primary_photoelectrons));
    truth.photons.push_back(fiducial_photons(r.result));
    truth.photons_atm_qe.push_back(r.result.counts.weight_qe);
  }
  return truth;
}

// Number of array reuses of a shower: the stream has one core position per array index.
inline std::uint32_t reuse_count(const Metadata &record) {
  const auto it = record.find("core_x_m");
  if (it == record.end()) {
    return 0;
  }
  const auto *list = std::get_if<std::vector<double>>(&it->second);
  return list ? static_cast<std::uint32_t>(list->size()) : 0U;
}

// The MC run header (2001) with the shower count, energy range (TeV) and reuse factor of all event
// records of the stream; not written without the shower energies (Python _write_mc_run_header).
inline void write_mc_run_header(std::ostream &out,
                                const std::map<std::uint32_t, Metadata> &events) {
  if (events.empty()) {
    return;
  }
  for (const auto &[event, record] : events) {
    (void)event;
    if (record.count("energy_gev") == 0) {
      return;
    }
  }
  std::vector<double> tev;
  for (const auto &[event, record] : events) {
    tev.push_back(metadata_number(record, "energy_gev", event) / 1000.0);
  }
  const auto [low, high] = std::minmax_element(tev.begin(), tev.end());
  // The reuse factor: the array reuses of a shower (core positions of its event record, at least
  // 1). The header has one value, so all showers must have the same number.
  std::optional<std::uint32_t> n_use;
  for (const auto &[event, record] : events) {
    (void)event;
    if (record.count("core_x_m") == 0) {
      continue;
    }
    const std::uint32_t count = reuse_count(record);
    if (n_use && *n_use != count) {
      throw std::invalid_argument("event records have different numbers of core positions (array "
                                  "reuses): the MC run header has one reuse factor");
    }
    n_use = count;
  }
  eventio_output::write_mc_run_header(
      out, {static_cast<std::int32_t>(events.size()), *low, *high,
            static_cast<std::int32_t>(std::max<std::uint32_t>(1U, n_use.value_or(1U)))});
}

// Photo-electron lists (1208) of the records of one MC event that kept them (EventResult pe_list),
// in array index order. The records are grouped by pixel: per pixel with photo-electrons, the count
// and its sorted times (ns, absolute photon-frame arrival times).
inline std::vector<eventio_output::PhotoelectronRecord>
photoelectron_records(const ArrayTriggerConfig &config, const std::vector<EventRecord> &records,
                      const std::vector<std::size_t> &indices, const Models &models) {
  std::vector<eventio_output::PhotoelectronRecord> out;
  for (const std::size_t i : indices) {
    const EventRecord &r = records[i];
    const EventResult &e = r.result;
    if (!e.pe_list) {
      continue;
    }
    std::uint32_t index = 0;
    bool found = false;
    for (std::size_t k = 0; k < config.telescopes.size(); ++k) {
      if (config.telescopes[k].telescope == r.telescope) {
        index = static_cast<std::uint32_t>(k);
        found = true;
      }
    }
    if (!found) {
      throw std::invalid_argument("photo-electron list of telescope " +
                                  std::to_string(r.telescope) + " which is not in the array");
    }
    eventio_output::PhotoelectronRecord p;
    p.index = index;
    p.n_pixels = static_cast<std::uint32_t>(models.at(r.telescope).pixels.size());
    p.npe = static_cast<std::int32_t>(e.pe_pixel.size());
    const std::size_t n = e.pe_pixel.size();
    for (std::size_t k = 0; k < n;) {
      std::size_t end = k;
      while (end < n && e.pe_pixel[end] == e.pe_pixel[k]) {
        ++end;
      }
      p.pixels.push_back(e.pe_pixel[k]);
      p.counts.push_back(static_cast<std::uint32_t>(end - k));
      p.times.insert(p.times.end(), e.pe_time.begin() + static_cast<std::ptrdiff_t>(k),
                     e.pe_time.begin() + static_cast<std::ptrdiff_t>(end));
      k = end;
    }
    out.push_back(std::move(p));
  }
  std::stable_sort(out.begin(), out.end(),
                   [](const auto &a, const auto &b) { return a.index < b.index; });
  return out;
}

// Event number of an array event as sim_telarray writes it (sim_skeleton.c: shower * 100 + array
// index): the shower number (stream event) and the array index (reuse) of the array event. Python
// _sim_telarray_event_number.
inline std::uint32_t sim_telarray_event_number(std::uint32_t shower, std::uint32_t reuse) {
  constexpr std::uint32_t max_number = 2147483647U; // identifiers are written as signed 32-bit
  if (reuse >= 100) {
    throw std::invalid_argument("array index " + std::to_string(reuse) + " of shower " +
                                std::to_string(shower) +
                                " is not below 100 (event number = 100 * shower + array index)");
  }
  if (shower > (max_number - reuse) / 100) {
    throw std::invalid_argument("event number of shower " + std::to_string(shower) +
                                " exceeds 2^31 - 1");
  }
  return 100U * shower + reuse;
}

// Python repr() of a finite double: the shortest digits that round-trip, in fixed notation for a
// decimal exponent from -4 to 15 and in scientific notation (1e+16, 1e-05) otherwise; -0.0 keeps
// its sign.
inline std::string python_float_repr(double value) {
  char buffer[64];
  const auto result =
      std::to_chars(buffer, buffer + sizeof buffer, value, std::chars_format::scientific);
  const std::string scientific(buffer, result.ptr); // [-]d[.ddd]e(+|-)XX
  const std::size_t e = scientific.find('e');
  const bool negative = scientific.front() == '-';
  std::string digits;
  for (std::size_t i = negative ? 1 : 0; i < e; ++i) {
    if (scientific[i] != '.') {
      digits += scientific[i];
    }
  }
  const int exponent = std::stoi(scientific.substr(e + 1));
  std::string text = negative ? "-" : "";
  if (exponent < -4 || exponent >= 16) {
    text += digits.substr(0, 1);
    if (digits.size() > 1) {
      text += "." + digits.substr(1);
    }
    text += scientific.substr(e, 2); // 'e' and the sign
    const std::string magnitude = std::to_string(std::abs(exponent));
    text += (magnitude.size() < 2 ? "0" : "") + magnitude;
  } else if (exponent < 0) {
    text += "0." + std::string(static_cast<std::size_t>(-exponent - 1), '0') + digits;
  } else if (digits.size() <= static_cast<std::size_t>(exponent) + 1) {
    text +=
        digits + std::string(static_cast<std::size_t>(exponent) + 1 - digits.size(), '0') + ".0";
  } else {
    text += digits.substr(0, static_cast<std::size_t>(exponent) + 1) + "." +
            digits.substr(static_cast<std::size_t>(exponent) + 1);
  }
  return text;
}

// The text of a scalar history value, as Python str() writes it (the Python _read_history): a
// string is itself, true and false are True and False, an integer literal its digits (exact, also
// above 2^53), any other number its Python float repr (2.0, 1.5, 1e+16, -0.0).
inline std::string history_text(const json::Value &value) {
  if (value.kind() == json::Value::Kind::number) {
    if (!value.integer_literal) {
      return python_float_repr(std::get<double>(value.data));
    }
    if (!value.integer_text.empty()) {
      return value.integer_text;
    }
  }
  return json_model::py_str(value);
}

// A telescope id of the metadata: 0 to 32767 (the EventIO small-id range; none is the global
// identifier -1). The key is converted as Python int() does: surrounding whitespace, a sign and
// single underscores between digits are accepted.
inline std::uint32_t history_telescope_id(const std::string &key) {
  const auto is_space = [](char c) {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v';
  };
  std::size_t first = 0;
  std::size_t last = key.size();
  while (first < last && is_space(key[first])) {
    ++first;
  }
  while (last > first && is_space(key[last - 1])) {
    --last;
  }
  bool negative = false;
  if (first < last && (key[first] == '+' || key[first] == '-')) {
    negative = key[first] == '-';
    ++first;
  }
  std::string digits;
  bool valid = first < last;
  for (std::size_t i = first; valid && i < last; ++i) {
    if (key[i] >= '0' && key[i] <= '9') {
      digits += key[i];
    } else if (!(key[i] == '_' && i > first && i + 1 < last && key[i - 1] != '_' &&
                 key[i + 1] != '_')) {
      valid = false;
    }
  }
  if (!valid) {
    throw std::invalid_argument("--metadata: telescope id '" + key + "' is not an integer");
  }
  const std::size_t nonzero = digits.find_first_not_of('0');
  digits.erase(0, nonzero == std::string::npos ? digits.size() - 1 : nonzero);
  if (digits.size() > 5 || (negative && digits != "0") || std::stoul(digits) > 32767) {
    throw std::invalid_argument("--metadata: telescope id " + key + " is outside 0 to 32767");
  }
  return static_cast<std::uint32_t>(std::stoul(digits));
}

// The key/value section of the metadata: scalar values as text, null values left out.
inline eventio_output::HistoryValues history_values(const json::Value &section,
                                                    const std::string &name) {
  if (section.kind() != json::Value::Kind::object) {
    throw std::invalid_argument("--metadata: '" + name + "' must be an object");
  }
  const auto &object = std::get<json::Value::Object>(section.data);
  eventio_output::HistoryValues values;
  for (std::size_t i = 0; i < object.names.size(); ++i) {
    const json::Value &value = object.values[i];
    if (value.kind() == json::Value::Kind::array || value.kind() == json::Value::Kind::object) {
      throw std::invalid_argument("--metadata: value of '" + object.names[i] +
                                  "' must be a scalar");
    }
    if (value.kind() != json::Value::Kind::null) {
      values[object.names[i]] = history_text(value);
    }
  }
  return values;
}

// Reads the simulation metadata of --metadata (Python _read_history): JSON
// {"global": {key: value}, "telescopes": {telescope id: {key: value}}} with exactly these two
// sections.
inline eventio_output::HistoryMetadata load_history(const std::string &path) {
  std::ifstream file(path, std::ios::binary);
  if (!file) {
    throw std::runtime_error("cannot open metadata file: " + path);
  }
  const std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
  json::Value document;
  try {
    document = json::Parser::parse(text);
  } catch (const std::runtime_error &error) {
    throw std::invalid_argument(path + ": not valid JSON (" + error.what() + ")");
  }
  const json::Value *global = document.find("global");
  const json::Value *telescopes = document.find("telescopes");
  if (document.kind() != json::Value::Kind::object ||
      std::get<json::Value::Object>(document.data).names.size() != 2 || !global || !telescopes) {
    throw std::invalid_argument("--metadata: expected exactly the keys 'global' and 'telescopes'");
  }
  if (telescopes->kind() != json::Value::Kind::object) {
    throw std::invalid_argument("--metadata: 'telescopes' must be an object");
  }
  eventio_output::HistoryMetadata history;
  history.global = history_values(*global, "global");
  const auto &object = std::get<json::Value::Object>(telescopes->data);
  for (std::size_t i = 0; i < object.names.size(); ++i) {
    history.telescopes[history_telescope_id(object.names[i])] =
        history_values(object.values[i], "telescope " + object.names[i]);
  }
  return history;
}

// The array decision configuration with the telescope pointing (zenith, azimuth [rad]).
inline ArrayTriggerConfig decision_config(const ArrayConfig &array,
                                          const std::array<double, 2> &pointing) {
  ArrayTriggerConfig config = array.decide;
  config.pointing_zenith = pointing[0];
  config.pointing_azimuth = pointing[1];
  return config;
}

// Everything of the EventIO file before the events: the history (first, as in the Python writer),
// the run header, the MC run header (of all event records of the stream), the input card and the
// atmospheric profiles of the CORSIKA file, verbatim (none if absent), and the camera and the
// telescope description of each telescope of the array.
inline void write_eventio_prefix(std::ostream &out, const ArrayTriggerConfig &config,
                                 const RunInfo &info, const Models &models,
                                 std::optional<double> focal_length,
                                 const eventio_output::HistoryMetadata *history) {
  if (history != nullptr) {
    eventio_output::write_history(out, *history);
  }
  eventio_output::RunInfo header;
  header.run = info.run ? static_cast<std::int32_t>(*info.run) : 1;
  header.time = 0;
  header.telescopes = config.telescopes;
  header.direction_az = config.pointing_azimuth;
  header.direction_alt = std::numbers::pi / 2.0 - config.pointing_zenith;
  eventio_output::write_run_header(out, header);
  write_mc_run_header(out, info.events);
  for (const std::vector<std::uint8_t> &block : info.input_cards) {
    out.write(reinterpret_cast<const char *>(block.data()),
              static_cast<std::streamsize>(block.size()));
  }
  for (const std::vector<std::uint8_t> &block : info.atmospheric_profiles) {
    out.write(reinterpret_cast<const char *>(block.data()),
              static_cast<std::streamsize>(block.size()));
  }
  for (const ArrayTelescope &t : config.telescopes) {
    const CameraModel &model = models.at(t.telescope);
    eventio_output::write_camera(out, t.telescope, model, focal_length);
    eventio_output::write_telescope_description(out, t.telescope, model,
                                                eventio_output::TrackingSetup{});
  }
}

// One event of the EventIO output: an array event of a shower, or (array_event null) a reuse of a
// shower without telescope events, which has MC blocks only (as sim_telarray, which writes the MC
// event of every reuse of every shower, whether photons reach a telescope or not).
struct Slot {
  std::uint32_t event;
  std::uint32_t reuse;
  const ArrayEvent *array_event;
};

// The running state of the EventIO events: the count of read-out events of each telescope and the
// number of array events written.
struct EventioState {
  std::map<std::uint32_t, std::uint32_t> local_count;
  std::size_t written{0};
};

// The slots of one shower in file order: its array events (first appearance of (event, reuse)),
// then each reuse of the shower that has none. `array_events` are the array events of the shower
// (empty for a shower without telescope events).
inline std::vector<Slot> shower_slots(std::uint32_t shower,
                                      const std::vector<const ArrayEvent *> &array_events,
                                      const std::map<std::uint32_t, Metadata> &events) {
  std::vector<Slot> slots;
  std::set<std::uint32_t> have;
  for (const ArrayEvent *event : array_events) {
    slots.push_back({shower, event->reuse, event});
    have.insert(event->reuse);
  }
  const auto record = events.find(shower);
  const std::uint32_t n_reuse = record == events.end() ? 0U : reuse_count(record->second);
  for (std::uint32_t reuse = 0; reuse < n_reuse; ++reuse) {
    if (have.count(reuse) == 0) {
      slots.push_back({shower, reuse, nullptr});
    }
  }
  return slots;
}

// Writes the blocks of one slot. `shower_block`: the first slot of its shower (the MC shower block
// is written with it). `records` are the telescope events that the array events index.
inline void write_slot(std::ostream &out, const Slot &slot, bool shower_block,
                       const std::vector<EventRecord> &records, const ArrayTriggerConfig &config,
                       const ArrayConfig &array, const RunInfo &info, const Models &models,
                       EventioState &state) {
  if (slot.array_event == nullptr) {
    const std::uint32_t array_event = sim_telarray_event_number(slot.event, slot.reuse);
    if (const auto mc = mc_truth(slot.event, records, {}, info.events, slot.reuse); mc) {
      eventio_output::write_mc_event(out, array_event, mc->shower,
                                     std::vector<eventio_output::McPeSum>(config.telescopes.size()),
                                     shower_block, false, {});
    }
    return;
  }
  const ArrayEvent &event = *slot.array_event;
  const std::uint32_t array_event = sim_telarray_event_number(event.event, event.reuse);
  std::set<std::uint32_t> read_out;
  for (std::size_t k = 0; k < config.telescopes.size(); ++k) {
    if (event.decision.readout[k] != 0) {
      read_out.insert(config.telescopes[k].telescope);
    }
  }
  std::vector<eventio_output::TelescopeReadout> readouts;
  std::vector<TelescopeSummary> summaries;
  for (const std::size_t i : event.indices) {
    const EventRecord &r = records[i];
    summaries.push_back(summary_of(r, array.delays));
    if (read_out.count(r.telescope) == 0) {
      continue;
    }
    const EventResult &e = r.result;
    if (!e.read) {
      throw std::invalid_argument("event " + std::to_string(event.event) + ": telescope " +
                                  std::to_string(r.telescope) + " has no readout");
    }
    const std::uint32_t count = state.local_count[r.telescope]++;
    const CameraModel &model = models.at(r.telescope);
    const double start_bin =
        std::nearbyint((e.readout_start - e.grid_origin) * model.electronics.sampling_rate);
    if (!(start_bin >= 0.0 && start_bin <= 4294967295.0)) {
      throw std::invalid_argument("readouts[" + std::to_string(readouts.size()) +
                                  "].start_bin: expected an integer from 0 to 2^32 - 1");
    }
    eventio_output::TelescopeReadout x;
    x.telescope = r.telescope;
    x.local_count = count;
    x.n_gains = static_cast<std::uint32_t>(model.electronics.gains.size());
    x.n_pixels = static_cast<std::uint32_t>(model.pixels.size());
    x.n_samples = model.electronics.n_samples;
    x.start_bin = static_cast<std::uint32_t>(start_bin);
    x.readout_time = e.readout_start + e.time_origin;
    x.relative_trigger_time = (e.local.trigger.time - e.time_origin) - e.readout_start;
    x.samples = e.samples;
    // Trigger pixels of a triggered telescope (majority trigger; pixel list 2027).
    if (e.local.trigger.triggered) {
      for (std::size_t p = 0; p < e.local.trigger.pixel_fired.size(); ++p) {
        if (e.local.trigger.pixel_fired[p] != 0) {
          x.trigger_pixels.push_back(static_cast<std::uint32_t>(p));
        }
      }
    }
    readouts.push_back(std::move(x));
  }
  // Only an event with a triggered telescope is written as an array event, with its
  // photo-electron sum; its MC shower and MC event are written in any case (sim_telarray).
  const bool triggered = eventio_output::any_triggered(summaries);
  if (const auto mc = mc_truth(event.event, records, event.indices, info.events); mc) {
    // Photo-electron sums in the array configuration order; a telescope listed twice keeps its
    // last entry, a telescope not listed has zeros.
    std::vector<eventio_output::McPeSum> sums(config.telescopes.size());
    for (std::size_t i = 0; i < config.telescopes.size(); ++i) {
      for (std::size_t j = 0; j < mc->telescopes.size(); ++j) {
        if (mc->telescopes[j] == config.telescopes[i].telescope) {
          sums[i] = eventio_output::McPeSum{mc->npe[j], mc->photons[j], mc->photons_atm_qe[j]};
        }
      }
    }
    eventio_output::write_mc_event(out, array_event, mc->shower, sums, shower_block, triggered,
                                   photoelectron_records(config, records, event.indices, models));
  }
  if (triggered) {
    eventio_output::write_array_event(out, array_event, config, event.decision, summaries,
                                      readouts);
    ++state.written;
  }
}

// Writes the array events as EventIO (hessio layout; Python _write_eventio). `records` are the
// stream records (the first n_stream are the telescope events; the readout mask of --array-config
// does not change what is written). `pointing` is the telescope pointing (zenith, azimuth [rad]).
// An event without a triggered telescope writes its MC blocks only (no array event). Returns the
// number of array events written. `history` (the simulation metadata) is written first.
inline std::size_t write_eventio(const std::filesystem::path &path,
                                 const std::vector<EventRecord> &records,
                                 const std::vector<ArrayEvent> &events, const ArrayConfig &array,
                                 const std::array<double, 2> &pointing, const RunInfo &info,
                                 const Models &models, std::optional<double> focal_length,
                                 const eventio_output::HistoryMetadata *history = nullptr) {
  std::ofstream out(path, std::ios::binary);
  if (!out) {
    throw std::invalid_argument("cannot open EventIO file '" + path.string() + "' for writing");
  }
  const ArrayTriggerConfig config = decision_config(array, pointing);
  write_eventio_prefix(out, config, info, models, focal_length, history);

  EventioState state;
  std::set<std::uint32_t> shower_written;
  // Per shower: the array events of the stream, then each reuse of the shower without telescope
  // events, which has MC blocks only.
  std::vector<Slot> slots;
  {
    std::map<std::uint32_t, std::vector<const ArrayEvent *>> present;
    std::vector<std::uint32_t> order;
    for (const ArrayEvent &event : events) {
      if (present.count(event.event) == 0) {
        order.push_back(event.event);
      }
      present[event.event].push_back(&event);
    }
    for (const auto &[shower, record] : info.events) {
      if (present.count(shower) == 0) {
        order.push_back(shower); // ascending: std::map order
        present[shower];
      }
    }
    for (const std::uint32_t shower : order) {
      const auto more = shower_slots(shower, present[shower], info.events);
      slots.insert(slots.end(), more.begin(), more.end());
    }
  }
  for (const Slot &slot : slots) {
    const bool shower_block = shower_written.insert(slot.event).second;
    write_slot(out, slot, shower_block, records, config, array, info, models, state);
  }
  out.close();
  return state.written;
}

} // namespace obdeect::camera::run
