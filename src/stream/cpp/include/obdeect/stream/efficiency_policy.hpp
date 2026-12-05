#pragma once

// Efficiency status of a photon stream (docs/stream/efficiency-status.md): the state of each
// efficiency factor (applied, envelope or pending) as the records of a run or telescope give it,
// and the rules for updating it. Format-neutral: used by the sim_telarray and GrISU adapters.
// Header-only, standard library only.

#include "obdeect/stream/photons.hpp"

#include <cstddef>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>

namespace obdeect::stream {

// Light path of the efficiency factors. A photon travels from its source through the atmosphere,
// the telescope optics and, after the mirrors, to the camera entrance. Two photon frames mark
// points on that path:
//   - ground frame (G): the photon is at the telescope, before its mirrors;
//   - camera frame (C): the photon is at the camera entrance, after the mirrors. The camera-map
//     telescopes (camera-frame and telescope-frame photons) use this frame; their mirror and
//     telescope losses are applied upstream, by the trace.
// A factor is still to be applied to the photons of a frame when its place on the light path lies
// downstream of that frame.

enum class PhotonFrame { ground, camera };

// Place on the light path of a factor.
enum class PathStage {
  atmosphere, // between the source and the telescope
  telescope,  // the mirrors and the telescope transmission
  camera,     // the camera entrance and the detector
  none        // no place on the light path (wavelength: a spectral weight)
};

// Place on the light path of a factor name of the efficiency status vocabulary
// (docs/stream/efficiency-status.md); nullopt for any other name.
inline std::optional<PathStage> factor_stage(const std::string &factor) {
  if (factor == "atmosphere" || factor == "scattering") {
    return PathStage::atmosphere;
  }
  if (factor == "mirror_reflectivity" || factor == "telescope_transmission" ||
      factor == "telescope_transmission_constant") {
    return PathStage::telescope;
  }
  if (factor == "qe" || factor == "camera_transmission" || factor == "camera_filter" ||
      factor == "camera_window") {
    return PathStage::camera;
  }
  if (factor == "wavelength") {
    return PathStage::none;
  }
  return std::nullopt;
}

inline bool known_factor(const std::string &factor) { return factor_stage(factor).has_value(); }

// True when a factor at `stage` still acts on the photons of `frame`, i.e. its place lies
// downstream of the frame.
inline bool acts_downstream_of(PhotonFrame frame, PathStage stage) {
  switch (frame) {
  case PhotonFrame::ground:
    return stage == PathStage::telescope || stage == PathStage::camera;
  case PhotonFrame::camera:
    return stage == PathStage::camera;
  }
  return false;
}

// Factor -> state of one efficiency status record.
using EfficiencyStates = std::map<std::string, std::string>;

inline int efficiency_state_rank(const std::string &state) {
  if (state == "pending")
    return 0;
  if (state == "envelope")
    return 1;
  return 2; // applied; callers validate the state before ranking it.
}

inline EfficiencyStates efficiency_status_states(const Metadata &efficiency_status) {
  const auto factors = efficiency_status.find("factors");
  if (factors == efficiency_status.end()) {
    throw std::runtime_error("efficiency status lacks 'factors'");
  }
  const auto *list = std::get_if<std::string>(&factors->second);
  if (list == nullptr) {
    throw std::runtime_error("efficiency status 'factors' is not a string");
  }
  EfficiencyStates states;
  std::istringstream in(*list);
  std::string name;
  while (std::getline(in, name, ',')) {
    const auto first = name.find_first_not_of(" \t");
    if (first == std::string::npos) {
      continue;
    }
    name = name.substr(first, name.find_last_not_of(" \t") - first + 1);
    const auto state_it = efficiency_status.find(name + ".state");
    if (state_it == efficiency_status.end()) {
      throw std::runtime_error("efficiency status lacks '" + name + ".state'");
    }
    const auto *state = std::get_if<std::string>(&state_it->second);
    if (state == nullptr || (*state != "applied" && *state != "envelope" && *state != "pending")) {
      throw std::runtime_error("efficiency status factor '" + name +
                               "' has an unknown state (applied, envelope or pending)");
    }
    if (!states.emplace(name, *state).second) {
      throw std::runtime_error("efficiency status lists factor '" + name + "' twice");
    }
  }
  return states;
}

inline void apply_efficiency_status_update(EfficiencyStates &states, const Metadata &metadata,
                                           const std::string &scope) {
  for (const auto &[name, state] : efficiency_status_states(metadata)) {
    const auto previous = states.find(name);
    if (previous == states.end()) {
      states.emplace(name, state);
      continue;
    }
    if (efficiency_state_rank(state) <= efficiency_state_rank(previous->second)) {
      throw std::runtime_error("efficiency status factor '" + name + "' in " + scope +
                               " has an invalid transition from " + previous->second + " to " +
                               state);
    }
    previous->second = state;
  }
}

} // namespace obdeect::stream
