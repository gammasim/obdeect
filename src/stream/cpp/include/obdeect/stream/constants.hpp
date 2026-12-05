#pragma once

// Physical and mathematical constants shared by all obdeect components.

#include <numbers>

namespace obdeect::stream {

inline constexpr double pi = std::numbers::pi;
inline constexpr double two_pi = 2.0 * std::numbers::pi;

// Speed of light in vacuum [m/ns].
inline constexpr double speed_of_light_m_per_ns = 0.299792458;

// Curvature reference radius [m]: the Earth radius of CORSIKA's CURVED option (6371.315 km). It is
// the default of the propagation's Earth radius (curvature model, obdeect propagation) and is
// recorded with the efficiency status of the atmosphere. Name kept for the existing users.
inline constexpr double earth_radius_m = 6371315.0;

} // namespace obdeect::stream
