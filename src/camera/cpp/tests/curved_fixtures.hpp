#pragma once

// Synthetic curved focal surface for the pixel-geometry tests. Square pixels sit on a sphere of
// radius 0.86 m (a labelled synthetic value, not an SST design number) with their centres on the
// sphere: pixel z is the height of the centre above the vertex plane z = 0 (C frame), and the
// sensitive surface of each pixel is the tangent plane of the sphere at its centre, with the normal
// pointing to the centre of curvature (0, 0, R). The flat variant puts every pixel on z = 0 with
// normal (0, 0, 1). Photons start on the camera plane z = 0.

#include "camera_fixtures.hpp"

#include "obdeect/camera/model.hpp"
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace curved_fixtures {

using namespace obdeect::camera;

inline constexpr double sphere_radius = 0.86; // m, focal sphere, synthetic
inline constexpr double pixel_side = 0.006;   // m, square side
inline constexpr double pixel_pitch = 0.0064; // m
inline constexpr double camera_radius = 0.20; // m, pixel centres with r <= camera_radius

struct Vec3 {
  double x{}, y{}, z{};
};

inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(double s, Vec3 a) { return {s * a.x, s * a.y, s * a.z}; }
inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 normalize(Vec3 a) { return (1.0 / std::sqrt(dot(a, a))) * a; }

// Height of the focal sphere above its vertex at radius r (m).
inline double sag(double r) {
  return sphere_radius - std::sqrt(sphere_radius * sphere_radius - r * r);
}

// Unit normal of pixel i.
inline Vec3 pixel_normal(const CameraModel &m, std::size_t i) {
  return {m.pixels.nx[i], m.pixels.ny[i], m.pixels.nz[i]};
}

// Unit direction with polar angle theta (rad, from the camera axis) and azimuth phi (rad).
inline Vec3 direction(double theta, double phi) {
  return {std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)};
}

// Square-pixel camera on the grid of pixel_pitch within camera_radius. tilted: centres on the
// sphere with tangent normals; otherwise flat at z = 0 with normal (0, 0, 1). Flat QE qe.
inline CameraModel focal_camera(bool tilted, double qe = 1.0) {
  CameraModel m;
  m.name = tilted ? "test-focal-sphere-0.86m (synthetic)" : "test-flat-plane (synthetic)";
  m.pixel_shape = PixelShape::square;
  m.pixel_size = pixel_side;
  m.pixel_rotation = 0.0;
  const int k = static_cast<int>(camera_radius / pixel_pitch) + 1;
  for (int i = -k; i <= k; ++i) {
    for (int j = -k; j <= k; ++j) {
      const double x = i * pixel_pitch;
      const double y = j * pixel_pitch;
      const double r = std::hypot(x, y);
      if (r > camera_radius) {
        continue;
      }
      if (tilted) {
        const double z = sag(r);
        const Vec3 n = normalize(Vec3{-x, -y, sphere_radius - z});
        camera_fixtures::add_pixel(m, x, y, z, n.x, n.y, n.z);
      } else {
        camera_fixtures::add_pixel(m, x, y, 0.0, 0.0, 0.0, 1.0);
      }
    }
  }
  camera_fixtures::set_common(m);
  m.detection.quantum_efficiency = Curve{.x = {300.0, 600.0}, .y = {qe, qe}};
  return m;
}

} // namespace curved_fixtures
