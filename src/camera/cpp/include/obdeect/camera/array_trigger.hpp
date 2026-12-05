#pragma once

// Array trigger: joins compact per-telescope camera results into one array decision.
// A coincidence group is satisfied when `multiplicity` triggered members lie within one window;
// a triggered mono telescope accepts the event alone (mono alternative). Without hard stereo,
// every triggered telescope of an accepted stereo event is read out (parasitic readout); when
// only the mono alternative accepts, the other triggered telescopes are suppressed. Hard stereo
// is a property of a group (readout_ok): a triggered telescope that belongs to a hard-stereo group
// is read out only if it is a mono telescope, belongs to a non-hard group, or belongs to a
// satisfied hard group. A group with min_separation and multiplicity > 1 that is not hard stereo
// also needs separated members (see separation_ok). Required trigger types of groups are not
// supported yet.
//
// Frame and units: ground frame, x north, y west, z up (m); times ns; angles rad.
// Pointing: azimuth measured from north towards east (east = -y), zenith from the vertical.
// The unit vector towards the sky is s = (sin(zen) cos(az), -sin(zen) sin(az), cos(zen)),
// the direction of the nominal-delay reference (altitude = 90 deg - zenith).
// Wavefront: a plane front arriving from s reaches a position r earlier by (s . r) / c, so
// the correction added to the local time is +(s . r) / c. This equals -(p . r) / c with
// p = -s the direction of light travel. The plan's "-(p . r)" with p towards the sky would
// have the opposite sign; the sign used here is pinned by the tests.

#include "obdeect/stream/constants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::camera {

enum class TelescopeStatus : std::uint8_t { completed = 0, skipped = 1, failed = 2 };

// Compact per-telescope result of the camera task (no waveforms).
struct TelescopeSummary {
  std::uint32_t telescope{}; // telescope id
  TelescopeStatus status{TelescopeStatus::completed};
  bool triggered{false};
  std::uint32_t trigger_bits{}; // local trigger type bits (pass through)
  double trigger_time{};        // local trigger time (ns), relative to the ADC time origin
  double time_origin{};         // ADC time origin of the telescope (ns)
  double delay{};               // fixed + phase delay (ns)
  bool mono{false};             // telescope may trigger readout on its own
};

// Position of an expected telescope (m, ground frame, relative to the array centre including
// reuse and core offsets applied by the caller).
struct ArrayTelescope {
  std::uint32_t telescope{};
  double x{}, y{}, z{};
};

struct CoincidenceGroup {
  std::vector<std::uint32_t> telescopes; // ids
  std::uint32_t multiplicity{2};
  double window{}; // ns, > 0
  bool hard_stereo{false};
  double min_separation{0.0}; // m; 0 = none. Active only for multiplicity > 1 and not hard stereo
};

struct ArrayTriggerConfig {
  std::vector<ArrayTelescope> telescopes;                           // expected telescope set
  std::vector<CoincidenceGroup> groups;                             // at least one
  double pointing_azimuth{};                                        // rad, from north towards east
  double pointing_zenith{};                                         // rad
  double wavefront_speed{obdeect::stream::speed_of_light_m_per_ns}; // m/ns
};

struct ArrayDecision {
  bool accepted{false};
  std::vector<std::uint8_t> readout;        // per expected telescope (config order)
  std::vector<std::uint8_t> in_coincidence; // triggered member of a satisfied group
  // Per expected telescope, NaN if not triggered: the central time relative to the earliest
  // triggered telescope of the event (that telescope is at 0 ns). Reported in this frame, as the
  // central event of sim_telarray (EventIO interop, docs/camera/eventio.md, central event).
  std::vector<double> central_time;
  std::vector<std::uint32_t> missing; // expected ids with no summary or status failed
};

namespace array_trigger_detail {

struct Direction {
  double x, y, z;
};

[[noreturn]] inline void fail(const std::string &what) {
  throw std::invalid_argument("array trigger: " + what);
}

// Unit vector towards the sky (see the header comment for the convention).
inline Direction sky_direction(const ArrayTriggerConfig &config) {
  const double sin_zen = std::sin(config.pointing_zenith);
  return {sin_zen * std::cos(config.pointing_azimuth), -sin_zen * std::sin(config.pointing_azimuth),
          std::cos(config.pointing_zenith)};
}

inline double corrected_time(const TelescopeSummary &summary, const ArrayTelescope &telescope,
                             const Direction &s, double speed, double origin) {
  const double along = s.x * telescope.x + s.y * telescope.y + s.z * telescope.z;
  const double time =
      (summary.time_origin - origin) + summary.trigger_time + summary.delay + along / speed;
  if (!std::isfinite(time)) {
    fail("telescope " + std::to_string(summary.telescope) + " has non-finite central time");
  }
  return time;
}

inline void validate_config(const ArrayTriggerConfig &config) {
  if (config.telescopes.empty()) {
    fail("no expected telescopes");
  }
  if (config.groups.empty()) {
    fail("no coincidence group configured");
  }
  if (!std::isfinite(config.pointing_azimuth) || !std::isfinite(config.pointing_zenith)) {
    fail("pointing angles must be finite");
  }
  if (!(config.wavefront_speed > 0.0) || !std::isfinite(config.wavefront_speed)) {
    fail("wavefront_speed must be finite and > 0");
  }
  std::set<std::uint32_t> ids;
  for (const ArrayTelescope &t : config.telescopes) {
    if (!std::isfinite(t.x) || !std::isfinite(t.y) || !std::isfinite(t.z)) {
      fail("telescope " + std::to_string(t.telescope) + " needs a finite position");
    }
    if (!ids.insert(t.telescope).second) {
      fail("duplicate expected telescope " + std::to_string(t.telescope));
    }
  }
  for (std::size_t g = 0; g < config.groups.size(); ++g) {
    const CoincidenceGroup &group = config.groups[g];
    const std::string name = "group " + std::to_string(g);
    if (group.telescopes.empty()) {
      fail(name + " has no telescopes");
    }
    if (group.multiplicity == 0 || group.multiplicity > group.telescopes.size()) {
      fail(name + " needs 1 <= multiplicity <= members");
    }
    if (!(group.window > 0.0) || !std::isfinite(group.window)) {
      fail(name + " needs a finite window > 0");
    }
    if (!(group.min_separation >= 0.0) || !std::isfinite(group.min_separation)) {
      fail(name + " needs a finite min_separation >= 0");
    }
    std::set<std::uint32_t> members;
    for (const std::uint32_t id : group.telescopes) {
      if (ids.count(id) == 0) {
        fail(name + " refers to unknown telescope " + std::to_string(id));
      }
      if (!members.insert(id).second) {
        fail(name + " lists telescope " + std::to_string(id) + " twice");
      }
    }
  }
}

inline double distance(const ArrayTelescope &a, const ArrayTelescope &b) {
  return std::sqrt((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) +
                   (a.z - b.z) * (a.z - b.z));
}

// Called after the time-window test, so there are at least multiplicity hits. A member counts
// when at least multiplicity - 1 other triggered hits are at least min_separation away.
inline bool separation_ok(const ArrayTriggerConfig &config, const CoincidenceGroup &group,
                          const std::vector<std::size_t> &hits) {
  if (group.min_separation <= 0.0 || group.multiplicity <= 1 || group.hard_stereo) {
    return true;
  }
  const std::size_t required = group.multiplicity - 1;
  std::size_t counted = 0;
  for (const std::size_t k : hits) {
    std::size_t apart = 0;
    for (const std::size_t l : hits) {
      if (l != k && distance(config.telescopes[k], config.telescopes[l]) >= group.min_separation &&
          ++apart == required) {
        if (++counted == required) {
          return true;
        }
        break;
      }
    }
  }
  return false;
}

// Early allowance of the group gate (ns): an anchor accepts members up to this much earlier.
// Timing tolerance of the group gate, a convention taken from sim_telarray (not a physical value).
inline constexpr double group_window_allowance_ns = 0.1;

// Group gate (sim_telarray convention): an anchor accepts members up to group_window_allowance_ns
// earlier and strictly less than `window` later. `hits` are sorted by central time.
inline bool window_satisfied(const std::vector<std::size_t> &hits,
                             const std::vector<double> &central_time, double window,
                             std::uint32_t multiplicity) {
  std::size_t first = 0;
  std::size_t end = 0;
  for (const std::size_t anchor : hits) {
    const double t = central_time[anchor];
    while (first < hits.size() && central_time[hits[first]] - t + group_window_allowance_ns < 0.0) {
      ++first;
    }
    while (end < hits.size() && central_time[hits[end]] - t < window) {
      ++end;
    }
    if (end - first >= multiplicity) {
      return true;
    }
  }
  return false;
}

} // namespace array_trigger_detail

// Central time (ns, absolute) of a telescope: time origin + local trigger time + delay +
// wavefront correction (s . r) / c, with s the sky direction of the pointing and r the telescope
// position. Telescopes hit by the same plane front from the pointing direction get equal times.
[[nodiscard]] inline double central_time(const TelescopeSummary &summary,
                                         const ArrayTelescope &telescope,
                                         const ArrayTriggerConfig &config) {
  using namespace array_trigger_detail;
  if (summary.telescope != telescope.telescope) {
    fail("summary for telescope " + std::to_string(summary.telescope) + " paired with telescope " +
         std::to_string(telescope.telescope));
  }
  if (!(config.wavefront_speed > 0.0) || !std::isfinite(config.wavefront_speed)) {
    fail("wavefront_speed must be finite and > 0");
  }
  return corrected_time(summary, telescope, sky_direction(config), config.wavefront_speed, 0.0);
}

// Joins the summaries of the expected telescopes. The result does not depend on the order of
// `summaries`. Throws std::invalid_argument for an invalid config, a duplicate summary, a summary
// for an unknown telescope, or a triggered telescope with non-finite times.
// A telescope without summary or with status failed is listed in `missing` and does not
// contribute; a skipped telescope does not contribute and is not missing.
inline ArrayDecision decide(const ArrayTriggerConfig &config,
                            const std::vector<TelescopeSummary> &summaries) {
  using namespace array_trigger_detail;
  validate_config(config);
  const std::size_t n = config.telescopes.size();
  std::map<std::uint32_t, std::size_t> index; // telescope id -> config index
  for (std::size_t i = 0; i < n; ++i) {
    index.emplace(config.telescopes[i].telescope, i);
  }

  std::vector<const TelescopeSummary *> by_index(n, nullptr);
  for (const TelescopeSummary &s : summaries) {
    const auto it = index.find(s.telescope);
    if (it == index.end()) {
      fail("summary for unknown telescope " + std::to_string(s.telescope));
    }
    if (by_index[it->second] != nullptr) {
      fail("duplicate summary for telescope " + std::to_string(s.telescope));
    }
    by_index[it->second] = &s;
  }

  ArrayDecision decision;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  decision.readout.assign(n, 0);
  decision.in_coincidence.assign(n, 0);
  decision.central_time.assign(n, nan);

  // Contributing telescopes: completed and triggered.
  std::vector<std::uint8_t> contributes(n, 0);
  bool mono_accepted = false;
  const Direction pointing = sky_direction(config);
  double origin = 0.0;
  bool have_origin = false;
  for (std::size_t i = 0; i < n; ++i) {
    const TelescopeSummary *s = by_index[i];
    const std::uint32_t id = config.telescopes[i].telescope;
    if (s == nullptr || s->status == TelescopeStatus::failed) {
      decision.missing.push_back(id);
      continue;
    }
    if (s->status == TelescopeStatus::skipped || !s->triggered) {
      continue;
    }
    if (!std::isfinite(s->trigger_time) || !std::isfinite(s->time_origin) ||
        !std::isfinite(s->delay)) {
      fail("triggered telescope " + std::to_string(id) + " needs finite times and delay");
    }
    contributes[i] = 1;
    // Remove the shared epoch before adding the nanosecond-scale corrections.
    if (!have_origin) {
      origin = s->time_origin;
      have_origin = true;
    }
    decision.central_time[i] =
        corrected_time(*s, config.telescopes[i], pointing, config.wavefront_speed, origin);
    mono_accepted = mono_accepted || s->mono;
  }

  // Coincidence: a group is satisfied if some window of length `window` holds at least
  // `multiplicity` triggered members (with the allowance group_window_allowance_ns below t, see
  // window_satisfied). Every triggered member of a satisfied group is in coincidence (readout_ok =
  // 2 for hard groups). Ties are sorted by telescope id. readout_ok: 0 undecided, -1 blocked by a
  // hard group, 1 safe, 2 safe through a satisfied hard group.
  std::vector<int> readout_ok(n, 0);
  bool with_hard_stereo = false;
  for (std::size_t i = 0; i < n; ++i) {
    if (contributes[i] != 0 && by_index[i]->mono) {
      readout_ok[i] = 1;
    }
  }
  bool stereo_accepted = false;
  for (const CoincidenceGroup &group : config.groups) {
    with_hard_stereo = with_hard_stereo || group.hard_stereo;
    std::vector<std::size_t> hits; // config indices of triggered members
    for (const std::uint32_t id : group.telescopes) {
      const std::size_t i = index.at(id);
      if (contributes[i] != 0) {
        hits.push_back(i);
        if (group.hard_stereo) {
          if (readout_ok[i] == 0) {
            readout_ok[i] = -1;
          }
        } else {
          readout_ok[i] = std::max(readout_ok[i], 1);
        }
      }
    }
    std::sort(hits.begin(), hits.end(), [&](std::size_t a, std::size_t b) {
      const double ta = decision.central_time[a];
      const double tb = decision.central_time[b];
      if (ta != tb) {
        return ta < tb;
      }
      return config.telescopes[a].telescope < config.telescopes[b].telescope;
    });
    const bool satisfied =
        window_satisfied(hits, decision.central_time, group.window, group.multiplicity) &&
        separation_ok(config, group, hits);
    if (satisfied) {
      stereo_accepted = true;
      for (const std::size_t i : hits) {
        decision.in_coincidence[i] = 1;
        if (group.hard_stereo) {
          readout_ok[i] = 2;
        }
      }
    }
  }

  decision.accepted = stereo_accepted || mono_accepted;
  for (std::size_t i = 0; i < n; ++i) {
    if (contributes[i] == 0) {
      continue;
    }
    if (stereo_accepted) {
      // Every triggered telescope is read out unless a hard-stereo group blocks it.
      if (!with_hard_stereo || readout_ok[i] != -1) {
        decision.readout[i] = 1;
      }
    } else if (mono_accepted && by_index[i]->mono) {
      // Mono alternative: the mono telescopes are read out alone.
      decision.readout[i] = 1;
    }
  }

  // Reference frame of the reported central times: the earliest triggered telescope is at 0 ns.
  // Coincidence and readout use differences only, so the decision does not change.
  double reference = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < n; ++i) {
    if (contributes[i] != 0) {
      reference = std::min(reference, decision.central_time[i]);
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (contributes[i] != 0) {
      decision.central_time[i] -= reference;
    }
  }
  return decision;
}

} // namespace obdeect::camera
