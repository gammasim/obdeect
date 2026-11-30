#pragma once

// Deterministic spherical-shell quadrature and normalized polarized molecular phase function
// for straight satellite-to-atmosphere and atmosphere-to-receiver segments.

#include "obdeect/propagation/quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <stdexcept>

namespace obdeect::propagation::satellite {

struct Vec3 {
  double x{};
  double y{};
  double z{};
};

struct SegmentSample {
  Vec3 position_ecef{};
  double distance_m{};
  double altitude_m{};
  double quadrature_ds_m{};
};

[[nodiscard]] inline double dot(Vec3 a, Vec3 b) noexcept {
  return a.x * b.x + a.y * b.y + a.z * b.z;
}

[[nodiscard]] inline double norm(Vec3 a) noexcept { return std::sqrt(dot(a, a)); }

[[nodiscard]] inline Vec3 operator+(Vec3 a, Vec3 b) noexcept {
  return {a.x + b.x, a.y + b.y, a.z + b.z};
}

[[nodiscard]] inline Vec3 operator*(double scale, Vec3 a) noexcept {
  return {scale * a.x, scale * a.y, scale * a.z};
}

// Integrates a segment through spherical shells. shell_heights_m contains strictly ascending
// shell boundaries (the first is the atmospheric lower bound and the last the upper bound).
// The callback receives GL8 samples only inside those bounds. Segments with a component outside
// the outer shell or below the inner shell are clipped by splitting at every shell crossing.
// Earth occultation is a separate geometry decision (typically WGS84) and is not inferred here.
template <class F>
void for_each_curved_segment_sample(Vec3 start_ecef, Vec3 unit_direction, double length_m,
                                    double sphere_radius_m, std::span<const double> shell_heights_m,
                                    F &&callback) {
  if (shell_heights_m.size() < 2 || !std::isfinite(length_m) || length_m < 0.0 ||
      !std::isfinite(sphere_radius_m) || !(sphere_radius_m > 0.0) || !std::isfinite(start_ecef.x) ||
      !std::isfinite(start_ecef.y) || !std::isfinite(start_ecef.z) ||
      !std::isfinite(unit_direction.x) || !std::isfinite(unit_direction.y) ||
      !std::isfinite(unit_direction.z) || std::abs(norm(unit_direction) - 1.0) > 1e-10) {
    throw std::invalid_argument("satellite segment: invalid geometry or shell boundaries");
  }
  for (std::size_t i = 0; i < shell_heights_m.size(); ++i) {
    if (!std::isfinite(shell_heights_m[i]) ||
        (i > 0 && !(shell_heights_m[i] > shell_heights_m[i - 1])) ||
        !(sphere_radius_m + shell_heights_m[i] > 0.0)) {
      throw std::invalid_argument("satellite segment: shell heights must be finite and ascending");
    }
  }
  const double closest = -dot(start_ecef, unit_direction);
  const Vec3 impact = start_ecef + closest * unit_direction;
  const double impact_squared = dot(impact, impact);
  const auto height_at = [&](double s) {
    return norm(start_ecef + s * unit_direction) - sphere_radius_m;
  };
  const auto sample_interval = [&](auto &&self, double a, double b) -> void {
    const double mid = 0.5 * (a + b);
    const double lowest = std::min(height_at(a), height_at(b));
    const double highest = std::max(height_at(a), height_at(b));
    // The extinction coefficient varies as 1/h inside each table interval.
    // Split wide positive-height intervals so GL8 resolves that variation.
    if (lowest > 0.0 && highest > 2.0 * lowest && a < mid && mid < b) {
      self(self, a, mid);
      self(self, mid, b);
      return;
    }
    const double half = 0.5 * (b - a);
    for (std::size_t k = 0; k < detail::gauss_points; ++k) {
      const double s = mid + half * detail::gauss_nodes[k];
      const Vec3 position = start_ecef + s * unit_direction;
      const double ds = half * detail::gauss_weights[k];
      callback(SegmentSample{position, s, norm(position) - sphere_radius_m, ds});
    }
  };
  const auto visit = [&](double a, double b, bool inbound) {
    if (a >= b) {
      return;
    }
    const auto integrate = [&](double lo, double hi) {
      const double altitude = height_at(0.5 * (lo + hi));
      if (hi > lo && altitude >= shell_heights_m.front() && altitude <= shell_heights_m.back()) {
        sample_interval(sample_interval, lo, hi);
      }
    };
    // Height is monotone on each side of the closest point. Walk the
    // boundaries in travel order without storing a list of crossings.
    double previous = a;
    for (std::size_t i = 0; i < shell_heights_m.size(); ++i) {
      const std::size_t node = inbound ? shell_heights_m.size() - 1 - i : i;
      const double radius = sphere_radius_m + shell_heights_m[node];
      const double discriminant = radius * radius - impact_squared;
      if (discriminant <= 0.0) {
        continue;
      }
      const double root = std::sqrt(discriminant);
      const double crossing = closest + (inbound ? -root : root);
      if (crossing >= b) {
        break;
      }
      if (crossing > previous) {
        integrate(previous, crossing);
        previous = crossing;
      }
    }
    integrate(previous, b);
  };
  const double split = std::clamp(closest, 0.0, length_m);
  visit(0.0, split, true);
  visit(split, length_m, false);
}

// Normalized molecular single-scattering phase for incident k, outgoing q, and linear
// polarization reference e. Projecting e into k's transverse plane removes roundoff normal to k;
// opposite e vectors give the same intensity. Phase units are sr^-1.
[[nodiscard]] inline double polarized_rayleigh_phase(Vec3 k, Vec3 q, Vec3 e) {
  const double kn = norm(k), qn = norm(q);
  if (!std::isfinite(kn) || !std::isfinite(qn) || std::abs(kn - 1.0) > 1e-10 ||
      std::abs(qn - 1.0) > 1e-10 || !std::isfinite(e.x) || !std::isfinite(e.y) ||
      !std::isfinite(e.z)) {
    throw std::invalid_argument("polarized Rayleigh phase: k and q must be unit vectors");
  }
  const Vec3 transverse = e + (-dot(e, k)) * k;
  const double en = norm(transverse);
  if (!(en > 0.0) || !std::isfinite(en)) {
    throw std::invalid_argument("polarized Rayleigh phase: e must not be parallel to k");
  }
  const double cosine = std::clamp(dot((1.0 / en) * transverse, q), -1.0, 1.0);
  return 3.0 / (8.0 * std::numbers::pi) * (1.0 - cosine * cosine);
}

} // namespace obdeect::propagation::satellite
