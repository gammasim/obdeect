#pragma once

// Synthetic curved focal surface for the geometry tests. Square pixels sit on a sphere of radius
// 0.86 m (a labelled synthetic value, not an SST design number). The sphere is the focal surface:
// the stream x/y of a photon is its hit point on this surface (z is implied by the surface, so
// only x/y are stored). Each pixel's sensitive surface is tangent to the focal surface at the
// pixel centre, with its normal pointing to the centre of curvature (0, 0, R). The pixel `z` is
// the axial offset of the sensitive surface from the focal surface at the pixel centre (0 for
// pixels on the focal surface). The sphere and the sag are used only to generate photons and to
// define the truth; the camera model stores no sag.

#include "camera_fixtures.hpp"

#include "obdeect/camera/model.hpp"
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace curved_fixtures {

using namespace obdeect::camera;

inline constexpr double sphere_radius = 0.86; // m, focal surface, synthetic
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
inline Vec3 cross(Vec3 a, Vec3 b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline Vec3 normalize(Vec3 a) { return (1.0 / std::sqrt(dot(a, a))) * a; }

// Focal-surface sag at radius r (m).
inline double sag(double r) {
  return sphere_radius - std::sqrt(sphere_radius * sphere_radius - r * r);
}

// Unit direction from polar angle theta (rad, from the camera axis) and azimuth phi (rad).
inline Vec3 direction(double theta, double phi) {
  return {std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)};
}

// Orthonormal tangent basis (e1, e2) of a plane with unit normal n; (e1, e2, n) right-handed.
inline void tangent_basis(Vec3 n, Vec3 &e1, Vec3 &e2) {
  const Vec3 xhat{1.0, 0.0, 0.0};
  e1 = normalize(xhat - dot(xhat, n) * n);
  e2 = cross(n, e1);
}

// Intersection of the ray x0 + s d with the plane through p with normal n.
inline Vec3 plane_hit(Vec3 x0, Vec3 d, Vec3 p, Vec3 n) {
  const double s = dot(p - x0, n) / dot(d, n);
  return x0 + s * d;
}

struct CurvedCamera {
  CameraModel model;
  std::vector<int> ring; // square-grid ring of each pixel: max(|i|, |j|)
};

// Square pixels of side pixel_side on a square grid of pitch pixel_pitch, restricted to
// r <= camera_radius. Pixel z = dz (axial offset from the focal surface). Flat QE at qe, no filter
// or light guide unless the caller sets them.
inline CurvedCamera curved_camera(double qe = 1.0, double dz = 0.0) {
  CurvedCamera cam;
  CameraModel &m = cam.model;
  m.name = "test-curved-focal-sphere-0.86m (synthetic)";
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
      const double z = sag(r);
      // Unit normal towards the centre of curvature (0, 0, R).
      const Vec3 n = normalize(Vec3{-x, -y, sphere_radius - z});
      camera_fixtures::add_pixel(m, x, y, dz, n.x, n.y, n.z);
      cam.ring.push_back(std::max(std::abs(i), std::abs(j)));
    }
  }
  camera_fixtures::set_common(m);
  m.detection.quantum_efficiency = Curve{{300.0, 600.0}, {qe, qe}};
  return cam;
}

// Pixel centre on the focal surface (where the lookup x/y of a centred photon lies).
inline Vec3 focal_point(const CameraModel &m, std::size_t i) {
  return {m.pixels.x[i], m.pixels.y[i], sag(std::hypot(m.pixels.x[i], m.pixels.y[i]))};
}
// Centre of the sensitive surface: the focal point moved by the axial offset of the pixel.
inline Vec3 sensitive_centre(const CameraModel &m, std::size_t i) {
  Vec3 p = focal_point(m, i);
  p.z += m.pixels.z[i];
  return p;
}
inline Vec3 pixel_normal(const CameraModel &m, std::size_t i) {
  return {m.pixels.nx[i], m.pixels.ny[i], m.pixels.nz[i]};
}

// Point of the sensitive (tilted) surface of pixel i at local (u, v) (m).
inline Vec3 tangent_point(const CameraModel &m, std::size_t i, double u, double v) {
  Vec3 e1{}, e2{};
  tangent_basis(pixel_normal(m, i), e1, e2);
  return sensitive_centre(m, i) + u * e1 + v * e2;
}

// Containment of a point of pixel i's sensitive surface in its square footprint (side
// pixel_side, local coordinates around the centre).
inline bool in_footprint(const CameraModel &m, std::size_t i, Vec3 point) {
  Vec3 e1{}, e2{};
  tangent_basis(pixel_normal(m, i), e1, e2);
  const Vec3 d = point - sensitive_centre(m, i);
  const double h = 0.5 * pixel_side;
  return std::abs(dot(d, e1)) <= h && std::abs(dot(d, e2)) <= h;
}

// Photon row as stored (single precision in the chunk): x, y is the hit point on the focal
// surface, cx, cy, cz the direction.
struct Ray {
  double x{}, y{}, cx{}, cy{}, cz{}, t{}, w{}, wavelength{};
};

inline double as_float(double v) { return static_cast<double>(static_cast<float>(v)); }

// Ray with direction d that passes through `target` and hits the focal sphere next to it: the
// photon is stored at that hit point. Returns the stored (float-rounded) photon row.
inline Ray ray_through(const Vec3 target, const Vec3 d_in, double w = 1.0,
                       double wavelength = 450.0) {
  Ray r;
  r.cx = as_float(d_in.x);
  r.cy = as_float(d_in.y);
  r.cz = as_float(d_in.z);
  const Vec3 d{r.cx, r.cy, r.cz};
  // Sphere centre C = (0, 0, R): |target + s d - C|^2 = R^2, root with the smallest |s|.
  const Vec3 c_centre{0.0, 0.0, sphere_radius};
  const Vec3 tc = target - c_centre;
  const double b = dot(d, tc);
  const double c = dot(tc, tc) - sphere_radius * sphere_radius;
  const double disc = std::sqrt(b * b - c);
  const double s1 = -b + disc;
  const double s2 = -b - disc;
  const double s = std::abs(s1) < std::abs(s2) ? s1 : s2;
  const Vec3 hit = target + s * d;
  r.x = as_float(hit.x);
  r.y = as_float(hit.y);
  r.t = 0.0;
  r.w = w;
  r.wavelength = wavelength;
  return r;
}

// Point where the stored photon crosses the sensitive surface of pixel j (tangent plane).
inline Vec3 crossing(const CameraModel &m, std::size_t j, const Ray &r) {
  const Vec3 hit{r.x, r.y, sag(std::hypot(r.x, r.y))};
  return plane_hit(hit, Vec3{r.cx, r.cy, r.cz}, sensitive_centre(m, j), pixel_normal(m, j));
}

inline obdeect::stream::PhotonChunk chunk_of(const std::vector<Ray> &rays) {
  using obdeect::stream::Column;
  obdeect::stream::PhotonChunk chunk;
  chunk.frame = obdeect::stream::Frame::camera;
  chunk.first_index = 0;
  const std::uint32_t mask = obdeect::stream::required_columns |
                             obdeect::stream::column_bit(Column::wavelength) |
                             obdeect::stream::column_bit(Column::cz);
  chunk.resize(rays.size(), mask);
  for (std::size_t i = 0; i < rays.size(); ++i) {
    const Ray &r = rays[i];
    chunk[Column::x][i] = static_cast<float>(r.x);
    chunk[Column::y][i] = static_cast<float>(r.y);
    chunk[Column::cx][i] = static_cast<float>(r.cx);
    chunk[Column::cy][i] = static_cast<float>(r.cy);
    chunk[Column::cz][i] = static_cast<float>(r.cz);
    chunk[Column::t][i] = static_cast<float>(r.t);
    chunk[Column::w][i] = static_cast<float>(r.w);
    chunk[Column::wavelength][i] = static_cast<float>(r.wavelength);
  }
  return chunk;
}

} // namespace curved_fixtures
