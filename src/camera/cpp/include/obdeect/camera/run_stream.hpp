#pragma once

// The telescope blocks of a camera-frame photon stream and the efficiency bounds that the stream's
// efficiency status asks of the camera (docs/stream/efficiency-status.md).

#include "obdeect/camera/simulate.hpp"
#include "obdeect/stream/eventio.hpp"
#include "obdeect/stream/stream.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <istream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace obdeect::camera::run {

using obdeect::stream::Column;
using obdeect::stream::Metadata;
using obdeect::stream::RecordType;

// Telescope pointing keys of the run record (simtools convention, rad).
inline constexpr const char *run_pointing_keys[2] = {"telescope_pointing_zenith_rad",
                                                     "telescope_pointing_azimuth_rad"};

// Efficiency factors that the camera applies itself: absent or pending, in full; envelope, divided
// by the bound; applied, rejected (it would be applied twice).
inline constexpr std::array<const char *, 2> camera_factors{"qe", "camera_filter"};
inline constexpr const char *camera_transmission = "camera_transmission";
// Factors of camera-frame photons that the camera does not apply: they must be applied upstream.
inline constexpr std::array<const char *, 7> upstream_factors{
    "atmosphere", "camera_window",          "mirror_reflectivity",
    "scattering", "telescope_transmission", "telescope_transmission_constant",
    "wavelength"};

struct StatusEntry {
  std::string state{"pending"};
  std::optional<std::vector<double>> wavelength_nm;
  std::optional<std::vector<double>> value;
};
using Status = std::map<std::string, StatusEntry>;

// One telescope event of the stream: the photons are the camera-frame columns concatenated.
struct Block {
  std::uint32_t event{};
  std::uint32_t telescope{};
  std::uint32_t reuse{};
  std::optional<std::array<double, 3>> position; // m, ground frame
  Status status;                                 // run status overridden by the telescope status
  std::optional<double> photons_fiducial;        // telescope_end photons_fiducial (skip cut)
  std::uint64_t first_index{};
  PhotonColumns photons; // views into `storage`
  std::array<std::vector<float>, obdeect::stream::n_columns> storage;
};

// What the run and event records say.
struct RunInfo {
  std::optional<std::uint32_t> run;
  std::optional<std::array<double, 2>> run_pointing; // zenith, azimuth [rad]
  Status run_status;
  std::map<std::uint32_t, Metadata> events;
  // Set by the streaming run: a second event record of a shower with other metadata is an error
  // (the shower may be written already; `--buffered` takes the last record).
  bool strict_events{false};
  // Input EventIO blocks of the CORSIKA/IACT file (blob records of types 1212 and 1216), kept
  // verbatim (sync tag, header and body) in stream order. The camera writes them after the MC run
  // header.
  std::vector<std::vector<std::uint8_t>> input_cards;          // InputCard (1212)
  std::vector<std::vector<std::uint8_t>> atmospheric_profiles; // AtmosphericProfile (1216)
};

[[nodiscard]] inline std::vector<double> doubles_of(const obdeect::stream::Value &v) {
  if (const auto *a = std::get_if<std::vector<double>>(&v)) {
    return *a;
  }
  if (const auto *d = std::get_if<double>(&v)) {
    return {*d};
  }
  if (const auto *i = std::get_if<std::int64_t>(&v)) {
    return {static_cast<double>(*i)};
  }
  throw std::invalid_argument("efficiency status: expected a number or a list of numbers");
}

[[nodiscard]] inline double number_of(const obdeect::stream::Value &v, const std::string &key) {
  if (const auto *d = std::get_if<double>(&v)) {
    return *d;
  }
  if (const auto *i = std::get_if<std::int64_t>(&v)) {
    return static_cast<double>(*i);
  }
  throw std::invalid_argument(key + ": expected a number");
}

// An id, a run or event number or an array index: an integer from 0 to 2^32 - 1 (the keys of the
// random numbers). A fractional, negative or larger value is rejected, never truncated or wrapped.
// `max` is the largest accepted value (the telescope id is limited by the random-number key).
[[nodiscard]] inline std::uint32_t
uint32_of(const obdeect::stream::Value &v, const std::string &key, std::int64_t max = 4294967295) {
  const std::string range =
      key + ": must be an integer from 0 to " + std::to_string(max) + ", not ";
  if (const auto *i = std::get_if<std::int64_t>(&v)) {
    if (*i < 0 || *i > max) {
      throw std::invalid_argument(range + std::to_string(*i));
    }
    return static_cast<std::uint32_t>(*i);
  }
  if (const auto *d = std::get_if<double>(&v)) {
    if (!std::isfinite(*d) || std::trunc(*d) != *d || *d < 0.0 || *d > static_cast<double>(max)) {
      throw std::invalid_argument(range + std::to_string(*d));
    }
    return static_cast<std::uint32_t>(*d);
  }
  throw std::invalid_argument(key + ": expected an integer");
}

// (zenith, azimuth) in rad from a run record, or nothing when it has none.
[[nodiscard]] inline std::optional<std::array<double, 2>> run_pointing(const Metadata &metadata) {
  const bool z = metadata.count(run_pointing_keys[0]) != 0;
  const bool a = metadata.count(run_pointing_keys[1]) != 0;
  if (!z && !a) {
    return std::nullopt;
  }
  if (!(z && a)) {
    throw std::invalid_argument(std::string("run record: give both ") + run_pointing_keys[0] +
                                " and " + run_pointing_keys[1] + " or neither");
  }
  return std::array<double, 2>{number_of(metadata.at(run_pointing_keys[0]), run_pointing_keys[0]),
                               number_of(metadata.at(run_pointing_keys[1]), run_pointing_keys[1])};
}

[[nodiscard]] inline std::optional<std::array<double, 3>> position_of(const Metadata &metadata) {
  if (metadata.count("x_m") && metadata.count("y_m") && metadata.count("z_m")) {
    return std::array<double, 3>{number_of(metadata.at("x_m"), "x_m"),
                                 number_of(metadata.at("y_m"), "y_m"),
                                 number_of(metadata.at("z_m"), "z_m")};
  }
  return std::nullopt;
}

// Factor -> state and table of an efficiency_status record (a factor without a state is pending).
[[nodiscard]] inline Status status_entries(const Metadata &metadata) {
  Status out;
  const auto it = metadata.find("factors");
  if (it == metadata.end()) {
    return out;
  }
  const auto *list = std::get_if<std::string>(&it->second);
  if (list == nullptr) {
    throw std::invalid_argument("efficiency_status: factors must be a string");
  }
  std::size_t at = 0;
  while (at <= list->size()) {
    const std::size_t comma = list->find(',', at);
    std::string name =
        list->substr(at, comma == std::string::npos ? std::string::npos : comma - at);
    const auto first = name.find_first_not_of(" \t");
    const auto last = name.find_last_not_of(" \t");
    name = first == std::string::npos ? std::string() : name.substr(first, last - first + 1);
    if (!name.empty()) {
      StatusEntry entry;
      if (const auto s = metadata.find(name + ".state"); s != metadata.end()) {
        const auto *text = std::get_if<std::string>(&s->second);
        if (text == nullptr) {
          throw std::invalid_argument("efficiency_status: " + name + ".state must be a string");
        }
        entry.state = *text;
      }
      if (const auto w = metadata.find(name + ".wavelength_nm"); w != metadata.end()) {
        entry.wavelength_nm = doubles_of(w->second);
      }
      if (const auto v = metadata.find(name + ".value"); v != metadata.end()) {
        entry.value = doubles_of(v->second);
      }
      out[name] = std::move(entry);
    }
    if (comma == std::string::npos) {
      break;
    }
    at = comma + 1;
  }
  return out;
}

// The envelope (wavelength_nm, bound) of a camera factor in state envelope; throws unless the
// table is valid and the photon wavelengths lie inside it.
[[nodiscard]] inline std::pair<std::vector<double>, std::vector<double>>
bound_of(const std::string &where, const std::string &name, const StatusEntry &entry,
         std::optional<std::pair<double, double>> wavelengths) {
  if (!entry.wavelength_nm || !entry.value) {
    throw std::invalid_argument(where + ": " + name + " is envelope but has no " + name +
                                ".wavelength_nm and value");
  }
  const auto &nodes = *entry.wavelength_nm;
  const auto &values = *entry.value;
  bool valid = nodes.size() == values.size() && !nodes.empty();
  for (std::size_t i = 0; valid && i < nodes.size(); ++i) {
    valid = std::isfinite(nodes[i]) && std::isfinite(values[i]) && values[i] > 0.0 &&
            (i == 0 || nodes[i] > nodes[i - 1]);
  }
  if (!valid) {
    throw std::invalid_argument(where + ": the envelope of " + name +
                                " needs increasing wavelengths and positive values of the same "
                                "length");
  }
  if (wavelengths && (wavelengths->first < nodes.front() || wavelengths->second > nodes.back())) {
    throw std::invalid_argument(
        where + ": photon wavelengths [" + std::to_string(wavelengths->first) + ", " +
        std::to_string(wavelengths->second) + "] nm lie outside the envelope of " + name + " [" +
        std::to_string(nodes.front()) + ", " + std::to_string(nodes.back()) + "] nm");
  }
  return {nodes, values};
}

template <class Range>
[[nodiscard]] inline bool contains(const Range &range, const std::string &s) {
  return std::any_of(range.begin(), range.end(), [&](const char *n) { return s == n; });
}

// True if a camera window was traced upstream. camera_filter is the flat-window description of
// the same element, so the camera then does not apply it.
[[nodiscard]] inline bool upstream_camera_window(const Status &status) {
  const auto it = status.find("camera_window");
  return it != status.end() && it->second.state == "applied";
}

// Efficiency bounds of the camera factors of one telescope event:
// {factor: (wavelength_nm, bound)} for the camera factors in state envelope. Throws for a status
// the camera cannot apply.
[[nodiscard]] inline EfficiencyBounds
envelopes_of(const Status &status, std::uint32_t telescope,
             std::optional<std::pair<double, double>> wavelengths) {
  const std::string where = "telescope " + std::to_string(telescope);
  if (!status.empty() && status.count("atmosphere") == 0) {
    throw std::invalid_argument(where +
                                ": the efficiency status lacks atmosphere, which must be applied "
                                "upstream for camera-frame photons");
  }
  if (const auto filter = status.find("camera_filter");
      upstream_camera_window(status) && filter != status.end() && filter->second.state != "pending") {
    throw std::invalid_argument(where + ": the efficiency status says camera_window is applied and "
                                        "camera_filter is " +
                                filter->second.state +
                                "; both describe the same window, apply only one upstream");
  }
  EfficiencyBounds out;
  for (const auto &[name, entry] : status) {
    const std::string &state = entry.state;
    if (contains(camera_factors, name)) {
      if (state == "applied") {
        throw std::invalid_argument(where + ": the efficiency status says " + name +
                                    " is applied; the camera applies " + name +
                                    " itself and cannot apply it again");
      }
      if (state == "envelope") {
        out[name] = bound_of(where, name, entry, wavelengths);
      }
    } else if (name == camera_transmission) {
      if (state == "envelope") {
        throw std::invalid_argument(where +
                                    ": camera_transmission has an envelope; the camera does not "
                                    "divide its constant factor by an envelope (use applied or "
                                    "pending)");
      }
    } else if (contains(upstream_factors, name)) {
      if (state != "applied") {
        throw std::invalid_argument(where + ": the efficiency status says " + name + " is " +
                                    state + "; the camera does not apply " + name +
                                    ", so it must be applied upstream");
      }
    } else {
      throw std::invalid_argument(where + ": unknown efficiency factor '" + name + "'");
    }
  }
  return out;
}

// True if camera_transmission is applied upstream (the camera then uses 1 for it).
[[nodiscard]] inline bool upstream_camera_transmission(const Status &status) {
  const auto it = status.find(camera_transmission);
  return it != status.end() && it->second.state == "applied";
}

// Smallest and largest wavelength of the block (nm), or nothing without photons.
[[nodiscard]] inline std::optional<std::pair<double, double>> wavelength_range(const Block &b) {
  const auto &w = b.storage[static_cast<std::uint32_t>(Column::wavelength)];
  if (w.empty()) {
    return std::nullopt;
  }
  const auto [lo, hi] = std::minmax_element(w.begin(), w.end());
  return std::pair<double, double>{*lo, *hi};
}

// Reads the stream and calls `handle(Block&&)` for each telescope event of a selected telescope
// (all if `selected` is empty), in stream order. `info` receives the run and event records. A
// stream has one run record at most. Photon records must be in the camera frame.
inline void read_blocks(std::istream &in, const std::set<std::uint32_t> &selected, RunInfo &info,
                        const std::function<void(Block &&)> &handle) {
  using obdeect::stream::Frame;
  // The columns of the simulation: the required ones, and the optional z.
  static constexpr std::array<Column, 8> required{Column::x,  Column::y,         Column::cx,
                                                  Column::cy, Column::cz,        Column::t,
                                                  Column::w,  Column::wavelength};
  obdeect::stream::Reader reader(in);
  if (!selected.empty()) {
    reader.keep_photons_of(std::vector<std::uint32_t>(selected.begin(), selected.end()));
  }
  obdeect::stream::Record record;
  std::int64_t event_index = -1;
  std::optional<std::uint32_t> event;
  std::optional<Block> block;
  Status telescope_status;
  int runs = 0;
  while (reader.next(record)) {
    switch (record.type) {
    case RecordType::run: {
      if (++runs > 1) {
        throw std::invalid_argument(
            "the stream has more than one run record; obdeect camera reads one run");
      }
      if (const auto it = record.metadata.find("run_number"); it != record.metadata.end()) {
        info.run = uint32_of(it->second, "run_number");
      }
      info.run_pointing = run_pointing(record.metadata);
      break;
    }
    case RecordType::efficiency_status: {
      if (!event) {
        for (auto &item : status_entries(record.metadata)) {
          info.run_status[item.first] = std::move(item.second);
        }
      } else if (block) {
        for (auto &item : status_entries(record.metadata)) {
          telescope_status[item.first] = std::move(item.second);
        }
      }
      break;
    }
    case RecordType::event: {
      ++event_index;
      const auto it = record.metadata.find("event_number");
      event = it != record.metadata.end() ? uint32_of(it->second, "event_number")
                                          : static_cast<std::uint32_t>(event_index);
      if (const auto known = info.events.find(*event);
          info.strict_events && known != info.events.end() && known->second != record.metadata) {
        throw std::invalid_argument("event " + std::to_string(*event) +
                                    ": a second event record with other metadata; run with "
                                    "--buffered");
      }
      info.events[*event] = record.metadata;
      break;
    }
    case RecordType::telescope: {
      const auto &metadata = record.metadata;
      const auto id = metadata.find("telescope_id");
      if (id == metadata.end()) {
        throw std::invalid_argument("telescope record lacks telescope_id");
      }
      if (!event) {
        throw std::invalid_argument("telescope record outside an event");
      }
      const std::uint32_t telescope =
          uint32_of(id->second, "telescope_id", obdeect::stream::max_telescope);
      if (selected.empty() || selected.count(telescope) != 0) {
        block.emplace();
        block->event = *event;
        block->telescope = telescope;
        const auto index = metadata.find("array_index");
        block->reuse = index == metadata.end() ? 0U : uint32_of(index->second, "array_index");
        block->position = position_of(metadata);
        telescope_status.clear();
      } else {
        block.reset();
      }
      break;
    }
    case RecordType::photons: {
      if (!block) {
        break;
      }
      const auto &chunk = record.chunk;
      if (chunk.frame != Frame::camera) {
        throw std::invalid_argument("telescope " + std::to_string(chunk.telescope_id) +
                                    " has photons in another frame than the camera frame; "
                                    "obdeect camera run needs camera-frame (C, frame 3) photons");
      }
      if (chunk.telescope_id != block->telescope) {
        throw std::invalid_argument("photon record of another telescope inside a telescope block");
      }
      if (chunk.rows() == 0) {
        break;
      }
      const std::string who = "telescope " + std::to_string(block->telescope);
      if (block->photons.rows == 0) {
        block->first_index = chunk.first_index;
        for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c) {
          block->storage[c] = chunk.columns[c];
        }
      } else {
        const std::uint64_t expected = block->first_index + block->photons.rows;
        if (chunk.first_index != expected) {
          throw std::invalid_argument(who + ": photon records are not contiguous (first_index " +
                                      std::to_string(chunk.first_index) + ", expected " +
                                      std::to_string(expected) + ")");
        }
        for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c) {
          if (chunk.columns[c].empty() != block->storage[c].empty()) {
            throw std::invalid_argument(who + ": photon records have different columns");
          }
          block->storage[c].insert(block->storage[c].end(), chunk.columns[c].begin(),
                                   chunk.columns[c].end());
        }
      }
      block->photons.rows += chunk.rows();
      break;
    }
    case RecordType::telescope_end: {
      if (!block) {
        break;
      }
      Block done = std::move(*block);
      block.reset();
      if (done.photons.rows > 0) {
        for (const Column c : required) {
          if (done.storage[static_cast<std::uint32_t>(c)].empty()) {
            throw std::invalid_argument("telescope " + std::to_string(done.telescope) +
                                        ": photon columns lack " + obdeect::stream::column_name(c));
          }
          done.photons.arrays.push_back({c, done.storage[static_cast<std::uint32_t>(c)].data()});
        }
        if (!done.storage[static_cast<std::uint32_t>(Column::z)].empty()) {
          done.photons.arrays.push_back(
              {Column::z, done.storage[static_cast<std::uint32_t>(Column::z)].data()});
        }
      } else {
        for (const Column c : required) {
          done.photons.arrays.push_back({c, nullptr});
        }
      }
      if (const auto it = record.metadata.find("photons_fiducial"); it != record.metadata.end()) {
        const double value = number_of(it->second, "telescope " + std::to_string(done.telescope) +
                                                       ": photons_fiducial");
        if (!(value >= 0.0 && std::isfinite(value))) {
          throw std::invalid_argument("telescope " + std::to_string(done.telescope) +
                                      ": photons_fiducial must be finite and >= 0");
        }
        done.photons_fiducial = value;
      }
      done.status = info.run_status;
      for (auto &item : telescope_status) {
        done.status[item.first] = std::move(item.second);
      }
      telescope_status.clear();
      handle(std::move(done));
      break;
    }
    case RecordType::blob: {
      if (record.blob_eventio_type == obdeect::stream::iact::inputcfg) {
        info.input_cards.push_back(record.blob);
      } else if (record.blob_eventio_type == obdeect::stream::iact::atmprof) {
        info.atmospheric_profiles.push_back(record.blob);
      }
      break;
    }
    default:
      break;
    }
  }
  // The loop also ends at EOF: the stream must end with stream_end and nothing may follow it.
  reader.require_complete();
}

} // namespace obdeect::camera::run
