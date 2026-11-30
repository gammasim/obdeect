#pragma once

#include "obdeect/propagation/profile.hpp"
#include "obdeect/propagation/satellite_scattering.hpp"
#include "obdeect/propagation/scattering.hpp"

#include <array>
#include <limits>
#include <optional>

namespace obdeect::propagation::satellite {

// These helpers operate on ECEF vectors in metres or unit directions.
inline Vec3 product(Vec3 a, Vec3 b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

struct RayInterval {
  double begin{};
  double end{};
};

inline RayInterval sphere_interval(Vec3 p, Vec3 k, double radius) {
  const double projection = -dot(p, k);
  const Vec3 impact = p + projection * k;
  const double discriminant = radius * radius - dot(impact, impact);
  if (discriminant <= 0) {
    return {};
  }
  const double half = std::sqrt(discriminant);
  return {projection - half, projection + half};
}

inline constexpr double wgs84_a_m = 6378137.0;
inline constexpr double wgs84_b_m = wgs84_a_m * (1.0 - 1.0 / 298.257223563);

inline double ellipsoid_entry(Vec3 p, Vec3 k) {
  // WGS84 flattening maps the ellipsoid to a sphere in a stretched coordinate frame.
  constexpr double stretch = wgs84_a_m / wgs84_b_m;
  p.z *= stretch;
  k.z *= stretch;
  const double scale = norm(k);
  const auto interval = sphere_interval(p, (1.0 / scale) * k, wgs84_a_m);
  return interval.end > 0 ? std::max(0.0, interval.begin) / scale
                          : std::numeric_limits<double>::infinity();
}

struct SatellitePrimary {
  Vec3 origin;
  Vec3 direction;
  double emission_time_ns;
  double weight;
  double wavelength_nm;
  std::optional<Vec3> polarization;
};

struct ReceiverSphere {
  Vec3 centre;
  std::array<Vec3, 3> local_axes;
  double radius_m;
};

struct Coefficients {
  double molecular;
  double extinction;
};

inline Coefficients coefficients(const ScatteringTable &table, double lambda, double h) {
  const auto edges = table.altitude_nodes_m();
  if (h < edges.front() || h >= edges.back()) {
    return {};
  }
  const auto upper = std::upper_bound(edges.begin(), edges.end(), h);
  const double lo = *(upper - 1);
  const double hi = *upper;
  const auto lower = table.state(lambda, lo);
  const auto higher = table.state(lambda, hi);
  const double inverse = 1.0 / (h * std::log(hi / lo));
  const double molecular = (lower.tau_mol - higher.tau_mol) * inverse;
  return {molecular, molecular + (lower.tau_aer - higher.tau_aer) * inverse};
}

inline double optical_depth(const ScatteringTable &table, double lambda, Vec3 origin,
                            Vec3 direction, double length, double radius) {
  double depth = 0;
  for_each_curved_segment_sample(
      origin, direction, length, radius, table.altitude_nodes_m(), [&](const auto &sample) {
        depth += coefficients(table, lambda, sample.altitude_m).extinction * sample.quadrature_ds_m;
      });
  return depth;
}

inline double extra_path_m(const AtmosphereProfile &profile, std::span<const double> heights,
                           Vec3 start, Vec3 direction, double length, double earth_radius) {
  double extra = 0;
  for_each_curved_segment_sample(
      start, direction, length, earth_radius, heights, [&](const auto &sample) {
        extra += profile.index_minus_one_cm(100 * sample.altitude_m) * sample.quadrature_ds_m;
      });
  return extra;
}

struct ApertureRay {
  Vec3 direction;
  double path;
  double solid_angle;
};

// Draw uniformly in the solid angle subtended by the telescope sphere. A ray
// emitted inside it starts at the scattering point and can travel in any direction.
inline ApertureRay sample_aperture(Vec3 to_centre, double radius, double u, double v) {
  const double range = norm(to_centre);
  const bool inside = range < radius;
  const Vec3 axis = inside ? Vec3{0, 0, 1} : (1.0 / range) * to_centre;
  const Vec3 reference = std::abs(axis.z) < 0.9 ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
  const Vec3 tangent = product(axis, reference);
  const Vec3 ex = (1.0 / norm(tangent)) * tangent;
  const Vec3 ey = product(axis, ex);
  const double sin2_max = inside ? 1.0 : std::pow(radius / range, 2);
  const double cap = inside ? 2.0 : sin2_max / (1 + std::sqrt(1 - sin2_max));
  const double delta = u * cap;
  const double cosine = 1 - delta;
  const double sine = std::sqrt(delta * (2 - delta));
  const double azimuth = 2 * std::numbers::pi * v;
  const Vec3 q = cosine * axis + (sine * std::cos(azimuth)) * ex + (sine * std::sin(azimuth)) * ey;
  const double radial = std::sqrt(std::max(0.0, radius * radius - range * range * sine * sine));
  const double path = inside ? 0.0 : std::max(0.0, range * cosine - radial);
  return {q, path, 2 * std::numbers::pi * cap};
}

// Sample a uniform solid angle over the visible telescope sphere. The sum of
// the sample weights estimates the full aperture integral for each primary.
template <typename Emit>
void scatter_satellite(const SatellitePrimary &primary, const ReceiverSphere &receiver,
                       const ScatteringTable &table, double earth_radius_m, std::uint32_t points,
                       obdeect::stream::DrawKey key, const AtmosphereProfile *air_profile,
                       std::span<const double> air_heights, Emit &&emit) {
  const Vec3 k = primary.direction;
  const Vec3 origin = primary.origin;
  const double lambda = primary.wavelength_nm;
  const auto shell = sphere_interval(origin, k, earth_radius_m + table.max_altitude_m());
  const double start = std::max(0.0, shell.begin);
  const double end = std::min(shell.end, ellipsoid_entry(origin, k));
  if (end <= start || primary.weight <= 0) {
    return;
  }
  const double ds = (end - start) / points;
  for (std::uint32_t i = 0; i < points; ++i) {
    const auto u = obdeect::stream::uniform4(key, i);
    const double incoming = start + (i + u[0]) * ds;
    const Vec3 point = origin + incoming * k;
    const double height = norm(point) - earth_radius_m;
    const double beta = coefficients(table, lambda, height).molecular;
    if (!(beta > 0)) {
      continue;
    }
    const Vec3 to_centre = receiver.centre + (-1.0) * point;
    const auto [q, outgoing, solid_angle] =
        sample_aperture(to_centre, receiver.radius_m, u[1], u[2]);
    if (ellipsoid_entry(point, q) < outgoing) {
      continue;
    }
    const double phase = primary.polarization
                             ? polarized_rayleigh_phase(k, q, *primary.polarization)
                             : rayleigh_phase(dot(k, q), table.rayleigh_gamma());
    const double tau = optical_depth(table, lambda, origin, k, incoming, earth_radius_m) +
                       optical_depth(table, lambda, point, q, outgoing, earth_radius_m);
    const double weight = primary.weight * beta * ds * phase * solid_angle * std::exp(-tau);
    if (!(weight > 0)) {
      continue;
    }
    const double delay_m =
        air_profile
            ? extra_path_m(*air_profile, air_heights, origin, k, incoming, earth_radius_m) +
                  extra_path_m(*air_profile, air_heights, point, q, outgoing, earth_radius_m)
            : 0.0;
    const Vec3 offset = outgoing * q + (-1.0) * to_centre;
    const auto &basis = receiver.local_axes;
    emit(std::array{dot(offset, basis[0]), dot(offset, basis[1]), dot(offset, basis[2]),
                    dot(q, basis[0]), dot(q, basis[1]), dot(q, basis[2]),
                    primary.emission_time_ns +
                        (incoming + outgoing + delay_m) / speed_of_light_m_per_ns,
                    height, weight, lambda, outgoing});
  }
}

} // namespace obdeect::propagation::satellite
