#pragma once

#include "obdeect/ray_tracing/table.hpp"

#include <optional>

namespace obdeect::ray_tracing {

// Random reflection error: with probability fraction2 the Gaussian width is
// sigma2, otherwise sigma1 (radians, per axis). `surface_slopes` perturbs the
// surface slope by half the angle; otherwise the reflected direction is rotated.
struct Scatter {
  double sigma1_rad{}, fraction2{}, sigma2_rad{};
  bool surface_slopes{};
};

struct ElementOptics {
  std::optional<Response> reflectivity;
  std::optional<Scatter> scatter;
};

} // namespace obdeect::ray_tracing
