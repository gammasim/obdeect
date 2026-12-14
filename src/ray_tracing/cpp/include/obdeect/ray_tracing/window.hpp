#pragma once

#include "obdeect/ray_tracing/model.hpp"

#include <cmath>
#include <optional>

namespace obdeect::ray_tracing {

// Depth below the outer apex (along the axis) of the flat ring's outer face: the outer sphere's
// height at the aperture radius, so the outer surface is continuous at the cap edge.
[[nodiscard]] inline double flat_rim_depth(const Window &window) {
  const double r = window.radius_of_curvature;
  const double a = window.aperture_radius;
  return r - std::sqrt(r * r - a * a);
}

// Depth of the flat ring's inner face: the inner sphere's height at the aperture radius, so the
// inner surface is continuous at the cap edge too. The ring is then thicker than the window by
// the difference of the two sags (0.31 mm for the LST window); a ring of exactly the window
// thickness would leave a step on the inner side.
[[nodiscard]] inline double flat_rim_inner_depth(const Window &window) {
  const double r = window.radius_of_curvature - window.thickness;
  const double a = window.aperture_radius;
  return window.thickness + r - std::sqrt(r * r - a * a);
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
        // The first root ahead of the ray is the surface it meets. With a flat rim the sphere
        // ends at the aperture radius; beyond it the ring takes over.
        const Vec3 point = ray.at(t);
        if (!window.flat_rim || std::hypot(point.x, point.y) <= window.aperture_radius)
          sphere = SurfaceHit{t, point, normalized(point - centre), window.id};
        break;
      }
    }
  }
  if (!window.flat_rim || ray.direction.z == 0.0)
    return sphere;
  const double z =
      window.outer_apex_z +
      window.axis_direction * (inner ? flat_rim_inner_depth(window) : flat_rim_depth(window));
  const double t = (z - ray.origin.z) / ray.direction.z;
  if (!(t > t_min) || (sphere && !(t < sphere->t)))
    return sphere;
  const Vec3 point = ray.at(t);
  const double r = std::hypot(point.x, point.y);
  // The outer face ends at the outer radius (beyond it the photon is in air). The inner face is
  // not cut there: a photon that reaches it outside the outer radius left the glass through its
  // edge, and the tracer reports that as a window loss.
  if (r <= window.aperture_radius || (!inner && r > window.outer_radius))
    return sphere;
  return SurfaceHit{t, point, {0.0, 0.0, 1.0}, window.id};
}

} // namespace obdeect::ray_tracing
