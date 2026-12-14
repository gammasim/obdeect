#pragma once

#include "obdeect/ray_tracing/model.hpp"

#include <cmath>
#include <optional>

namespace obdeect::ray_tracing {

// Height of the flat rim plate below the outer apex (outer face), along the axis.
[[nodiscard]] inline double flat_rim_depth(const Window &window) {
  const double r = window.radius_of_curvature;
  const double a = window.aperture_radius;
  return r - std::sqrt(r * r - a * a);
}

// Intersect either side of a window surface. Unlike a mirror facet this is a
// transmitting surface, so both signs of the normal are valid. With `flat_rim` the spherical
// cap ends at the aperture radius and a flat ring continues to the outer radius.
[[nodiscard]] inline std::optional<SurfaceHit>
intersect_window_surface(const Window &window, const Ray &ray, bool inner, double t_min) {
  if (window.shape == Window::Shape::flat) {
    const double z = window.outer_apex_z + window.axis_direction * (inner ? window.thickness : 0.0);
    if (ray.direction.z == 0.0)
      return std::nullopt;
    const double t = (z - ray.origin.z) / ray.direction.z;
    if (!(t > t_min))
      return std::nullopt;
    return SurfaceHit{t, ray.at(t), {0.0, 0.0, 1.0}, window.id};
  }
  const double radius = window.radius_of_curvature - (inner ? window.thickness : 0.0);
  const Vec3 centre{0.0, 0.0,
                    window.outer_apex_z + window.axis_direction * window.radius_of_curvature};
  const Vec3 offset = ray.origin - centre;
  const double b = dot(offset, ray.direction);
  const double discriminant = b * b - (dot(offset, offset) - radius * radius);
  std::optional<SurfaceHit> sphere;
  if (discriminant >= 0.0) {
    const double root = std::sqrt(discriminant);
    for (const double t : {-b - root, -b + root}) {
      if (t > t_min) {
        const Vec3 point = ray.at(t);
        if (window.flat_rim && std::hypot(point.x, point.y) > window.aperture_radius)
          continue;
        sphere = SurfaceHit{t, point, normalized(point - centre), window.id};
        break;
      }
    }
  }
  if (!window.flat_rim || ray.direction.z == 0.0)
    return sphere;
  const double z = window.outer_apex_z + window.axis_direction *
                                             (flat_rim_depth(window) + (inner ? window.thickness : 0.0));
  const double t = (z - ray.origin.z) / ray.direction.z;
  if (!(t > t_min) || (sphere && !(t < sphere->t)))
    return sphere;
  const Vec3 point = ray.at(t);
  const double r = std::hypot(point.x, point.y);
  if (r <= window.aperture_radius || r > window.outer_radius)
    return sphere;
  return SurfaceHit{t, point, {0.0, 0.0, 1.0}, window.id};
}

} // namespace obdeect::ray_tracing
