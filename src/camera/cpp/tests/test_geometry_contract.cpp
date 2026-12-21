// Contract tests of the pixel geometry against independent references: the shapes as plain
// geometry (not through the code under test), the lookup index against brute force, and the
// nearest-centre search including its documented behaviour outside the grid.

#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/geometry.hpp"
#include "obdeect/camera/model.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

using namespace obdeect::camera;

namespace {

constexpr double pi = std::numbers::pi;

// Deterministic 64-bit LCG (Knuth MMIX constants), uniform in [0, 1).
class Lcg {
public:
  explicit Lcg(std::uint64_t seed) : state_(seed) {}
  double next() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state_ >> 11) * 0x1.0p-53;
  }

private:
  std::uint64_t state_;
};

// A model with `n` pixels of one shape, size and rotation at the given centres (flat, z = 0).
CameraModel layout(PixelShape shape, double size, double rotation,
                   const std::vector<std::array<double, 2>> &centres) {
  CameraModel m;
  m.name = "test-layout";
  m.pixel_shape = shape;
  m.pixel_size = size;
  m.pixel_rotation = rotation;
  for (const auto &c : centres)
    camera_fixtures::add_pixel(m, c[0], c[1]);
  camera_fixtures::set_common(m);
  return m;
}

// Point of a pixel at centre c, rotation theta: local (u, v) turned by theta about the centre.
std::array<double, 2> to_global(std::array<double, 2> c, double theta, double u, double v) {
  return {c[0] + u * std::cos(theta) - v * std::sin(theta),
          c[1] + u * std::sin(theta) + v * std::cos(theta)};
}

// Shapes from plain geometry. A circle has diameter `size`, a square side `size`, a hexagon has
// flat sides `size` apart with vertices on the local x axis. Every probe lies 1e-9 m inside or
// outside the boundary (far above the 1e-12 m inclusion tolerance, far below the pixel size).
void shape_boundaries() {
  constexpr double size = 0.05, delta = 1e-9;
  const std::array<double, 2> centre{0.3, -0.2};
  for (const double rotation : {0.0, 0.3, -0.7, pi / 6.0, pi / 4.0, 1.2, 2.5}) {
    for (const PixelShape shape : {PixelShape::circle, PixelShape::square, PixelShape::hexagon}) {
      const CameraModel m = layout(shape, size, rotation, {{9.0, 9.0}, {0.0, 0.0}, centre});
      const std::size_t i = 2;
      const auto probe = [&](double u, double v) {
        const auto g = to_global(centre, rotation, u, v);
        return pixel_contains(m, i, g[0], g[1]);
      };
      CHECK(probe(0.0, 0.0));
      if (shape == PixelShape::circle) {
        const double radius = 0.5 * size;
        for (int k = 0; k < 12; ++k) {
          const double a = 2.0 * pi * k / 12.0 + 0.1;
          CHECK(probe((radius - delta) * std::cos(a), (radius - delta) * std::sin(a)));
          CHECK(!probe((radius + delta) * std::cos(a), (radius + delta) * std::sin(a)));
        }
      } else if (shape == PixelShape::square) {
        const double half = 0.5 * size;
        for (const double t : {0.0, 0.3 * half, -0.9 * half, 0.999 * half}) {
          for (const double s : {-1.0, 1.0}) {
            CHECK(probe(s * (half - delta), t));
            CHECK(!probe(s * (half + delta), t));
            CHECK(probe(t, s * (half - delta)));
            CHECK(!probe(t, s * (half + delta)));
          }
        }
        // Corners.
        for (const double su : {-1.0, 1.0}) {
          for (const double sv : {-1.0, 1.0}) {
            CHECK(probe(su * (half - delta), sv * (half - delta)));
            CHECK(!probe(su * (half + delta), sv * (half - delta)));
            CHECK(!probe(su * (half - delta), sv * (half + delta)));
          }
        }
      } else {
        const double apothem = 0.5 * size;
        const double radius = size / std::sqrt(3.0); // vertex distance = side length
        for (int k = 0; k < 6; ++k) {
          const double a = pi / 6.0 + pi / 3.0 * k; // flat-side normal
          const double nu = std::cos(a), nv = std::sin(a);
          for (const double t : {0.0, 0.4 * 0.5 * radius, -0.9 * 0.5 * radius}) {
            CHECK(probe((apothem - delta) * nu - t * nv, (apothem - delta) * nv + t * nu));
            CHECK(!probe((apothem + delta) * nu - t * nv, (apothem + delta) * nv + t * nu));
          }
          const double w = pi / 3.0 * k; // vertex
          CHECK(probe((radius - delta) * std::cos(w), (radius - delta) * std::sin(w)));
          CHECK(!probe((radius + delta) * std::cos(w), (radius + delta) * std::sin(w)));
        }
      }
    }
  }
}

// The inclusion tolerance (1e-12 m) works outwards: a point within it beyond an edge is inside,
// one clearly beyond it is outside.
void boundary_tolerance() {
  constexpr double size = 0.05;
  for (const PixelShape shape : {PixelShape::circle, PixelShape::square, PixelShape::hexagon}) {
    const CameraModel m = layout(shape, size, 0.0, {{0.0, 0.0}});
    // Along +y: the circle radius, the square half side and the hexagon apothem are all size / 2.
    const double edge = 0.5 * size;
    CHECK(pixel_contains(m, 0, 0.0, edge + 0.5 * pixel_boundary_tolerance));
    CHECK(!pixel_contains(m, 0, 0.0, edge + 4.0 * pixel_boundary_tolerance));
  }
  const CameraModel sq = layout(PixelShape::square, size, 0.0, {{0.0, 0.0}});
  CHECK(pixel_contains(sq, 0, 0.5 * size + 0.5 * pixel_boundary_tolerance, 0.0));
  CHECK(!pixel_contains(sq, 0, 0.5 * size + 4.0 * pixel_boundary_tolerance, 0.0));
  CHECK(!pixel_contains(sq, 0, std::numeric_limits<double>::quiet_NaN(), 0.0));
  CHECK(!pixel_contains(sq, 0, 0.0, std::numeric_limits<double>::infinity()));
  CHECK(throws_with<std::out_of_range>([&] { (void)pixel_contains(sq, 1, 0.0, 0.0); }));
}

// Squares turned by 45 degrees whose tips touch: the tip of every pixel, 1e-10 m inside, must be
// found in that pixel (the index covers the whole circumradius of every pixel, also where a tip
// lies on a cell boundary, and the grid extends to the last tip on every side).
void tips_of_touching_diamonds() {
  constexpr double side = 0.02;
  const double r = side * std::sqrt(2.0) / 2.0; // circumradius: the tip distance
  std::vector<std::array<double, 2>> centres;
  constexpr int rows = 8, columns = 24;
  for (int j = 0; j < rows; ++j)
    for (int k = 0; k < columns; ++k)
      centres.push_back({2.0 * r * k, 2.0 * r * j});
  const CameraModel m = layout(PixelShape::square, side, pi / 4.0, centres);
  const PixelIndex index(m);
  // A diamond of circumradius r: |dx| + |dy| <= r (independent of the code under test).
  const auto expected = [&](double x, double y) {
    for (std::size_t i = 0; i < centres.size(); ++i)
      if (std::abs(x - centres[i][0]) + std::abs(y - centres[i][1]) <= r)
        return static_cast<std::int32_t>(i);
    return std::int32_t{-1};
  };
  for (std::size_t i = 0; i < centres.size(); ++i) {
    for (const double s : {-1.0, 1.0}) {
      const double d = r - 1e-10;
      const std::array<std::array<double, 2>, 2> tips{
          {{centres[i][0] + s * d, centres[i][1]}, {centres[i][0], centres[i][1] + s * d}}};
      for (const auto &tip : tips) {
        const std::int32_t want = expected(tip[0], tip[1]);
        CHECK(want >= 0);
        CHECK(index.find(tip[0], tip[1]) == want);
      }
    }
  }
  // Just beyond the outer tips of the camera: no pixel.
  CHECK(index.find(2.0 * r * (columns - 1) + r + 1e-6, 0.0) == -1);
  CHECK(index.find(-r - 1e-6, 0.0) == -1);
  CHECK(index.find(0.0, 2.0 * r * (rows - 1) + r + 1e-6) == -1);
  CHECK(index.find(0.0, -r - 1e-6) == -1);
}

// find() against brute force over the independent shape definitions, on sparse and overlapping
// layouts, for the three shapes.
void find_matches_brute_force() {
  Lcg rng(2024);
  for (const PixelShape shape : {PixelShape::circle, PixelShape::square, PixelShape::hexagon}) {
    std::vector<std::array<double, 2>> centres;
    for (int i = 0; i < 80; ++i)
      centres.push_back({0.5 * rng.next(), 0.3 * rng.next()});
    constexpr double size = 0.03;
    const double rotation = 0.4;
    const CameraModel m = layout(shape, size, rotation, centres);
    const PixelIndex index(m);
    const auto inside = [&](std::size_t i, double x, double y) {
      const double c = std::cos(rotation), s = std::sin(rotation);
      const double u = c * (x - centres[i][0]) + s * (y - centres[i][1]);
      const double v = -s * (x - centres[i][0]) + c * (y - centres[i][1]);
      switch (shape) {
      case PixelShape::circle:
        return u * u + v * v <= 0.015 * 0.015;
      case PixelShape::square:
        return std::abs(u) <= 0.015 && std::abs(v) <= 0.015;
      case PixelShape::hexagon:
        return std::abs(v) <= 0.015 && std::abs(0.5 * v + 0.5 * std::sqrt(3.0) * u) <= 0.015 &&
               std::abs(0.5 * v - 0.5 * std::sqrt(3.0) * u) <= 0.015;
      }
      return false;
    };
    for (int k = 0; k < 20000; ++k) {
      const double x = -0.05 + 0.6 * rng.next(), y = -0.05 + 0.4 * rng.next();
      std::int32_t want = -1;
      for (std::size_t i = 0; i < centres.size() && want < 0; ++i)
        if (inside(i, x, y))
          want = static_cast<std::int32_t>(i);
      CHECK(index.find(x, y) == want);
    }
  }
}

// nearest() against brute force (exact nearest centre, lowest index on ties) for points inside the
// camera, on sparse layouts that need several rings of cells, and on a dense one.
void nearest_matches_brute_force() {
  Lcg rng(7);
  for (const int n : {2, 5, 60, 400}) {
    std::vector<std::array<double, 2>> centres;
    for (int i = 0; i < n; ++i)
      centres.push_back({1.0 * rng.next(), (n == 5 ? 0.05 : 1.0) * rng.next()});
    const CameraModel m = layout(PixelShape::circle, 0.01, 0.0, centres);
    const PixelIndex index(m);
    double xmin = 1e9, xmax = -1e9, ymin = 1e9, ymax = -1e9;
    for (const auto &c : centres) {
      xmin = std::min(xmin, c[0]);
      xmax = std::max(xmax, c[0]);
      ymin = std::min(ymin, c[1]);
      ymax = std::max(ymax, c[1]);
    }
    for (int k = 0; k < 6000; ++k) {
      const double x = xmin + (xmax - xmin) * rng.next();
      const double y = ymin + (ymax - ymin) * rng.next();
      std::int32_t want = -1;
      double best = std::numeric_limits<double>::infinity();
      for (std::size_t i = 0; i < centres.size(); ++i) {
        const double d2 =
            (centres[i][0] - x) * (centres[i][0] - x) + (centres[i][1] - y) * (centres[i][1] - y);
        if (d2 < best) {
          best = d2;
          want = static_cast<std::int32_t>(i);
        }
      }
      CHECK(index.nearest(x, y) == want);
    }
  }
}

// Many small random layouts: the nearest centre is often several rings of cells away from the
// first one found, which exercises the stopping distance of the ring search.
void nearest_in_distant_rings() {
  Lcg rng(99);
  for (int layout_number = 0; layout_number < 400; ++layout_number) {
    const int n = 2 + layout_number % 4;
    const double extent = (layout_number % 3 == 0) ? 0.2 : 0.6;
    std::vector<std::array<double, 2>> centres;
    for (int i = 0; i < n; ++i)
      centres.push_back({extent * rng.next(), 0.5 * extent * rng.next()});
    const PixelIndex index(layout(PixelShape::square, 0.01, 0.0, centres));
    for (int k = 0; k < 200; ++k) {
      const double x = extent * rng.next(), y = 0.5 * extent * rng.next();
      std::int32_t want = -1;
      double best = std::numeric_limits<double>::infinity();
      for (std::size_t i = 0; i < centres.size(); ++i) {
        const double d2 =
            (centres[i][0] - x) * (centres[i][0] - x) + (centres[i][1] - y) * (centres[i][1] - y);
        if (d2 < best) {
          best = d2;
          want = static_cast<std::int32_t>(i);
        }
      }
      // Points outside the pixel bounding box of the camera are clamped (documented), so only
      // probes inside it are compared with the exact nearest centre.
      double xmin = 1e9, xmax = -1e9, ymin = 1e9, ymax = -1e9;
      for (const auto &c : centres) {
        xmin = std::min(xmin, c[0]);
        xmax = std::max(xmax, c[0]);
        ymin = std::min(ymin, c[1]);
        ymax = std::max(ymax, c[1]);
      }
      if (x < xmin || x > xmax || y < ymin || y > ymax)
        continue;
      CHECK(index.nearest(x, y) == want);
    }
  }
}

// Ties go to the lowest index, whichever order the pixels are stored in or lie in the grid.
void nearest_ties() {
  // Two pixels in one cell: the probe is exactly halfway (powers of two: exact arithmetic).
  const double a = 0.0, b = 0.015625, mid = 0.0078125;
  CHECK(PixelIndex(layout(PixelShape::circle, 0.01, 0.0, {{a, 0.0}, {b, 0.0}})).nearest(mid, 0.0) ==
        0);
  CHECK(PixelIndex(layout(PixelShape::circle, 0.01, 0.0, {{b, 0.0}, {a, 0.0}})).nearest(mid, 0.0) ==
        0);
  // Far apart (different cells): probe halfway along x and along y.
  CHECK(PixelIndex(layout(PixelShape::circle, 0.01, 0.0, {{0.5, 0.0}, {0.0, 0.0}}))
            .nearest(0.25, 0.0) == 0);
  CHECK(PixelIndex(layout(PixelShape::circle, 0.01, 0.0, {{0.0, 0.5}, {0.0, 0.0}}))
            .nearest(0.0, 0.25) == 0);
  CHECK(PixelIndex(layout(PixelShape::circle, 0.01, 0.0, {{0.0, 0.0}, {0.5, 0.0}}))
            .nearest(0.25, 0.0) == 0);
  // Non-finite input and an empty request.
  const PixelIndex one(layout(PixelShape::circle, 0.01, 0.0, {{0.0, 0.0}}));
  CHECK(one.nearest(std::numeric_limits<double>::quiet_NaN(), 0.0) == -1);
  CHECK(one.nearest(0.0, std::numeric_limits<double>::infinity()) == -1);
  CHECK(one.nearest(100.0, -100.0) == 0);
}

// Outside the grid the point is clamped onto it first (documented): the result is the centre
// nearest to the clamped point, not the exact nearest centre of the far point.
void nearest_outside_the_grid() {
  // Pixel 0 at the origin and pixel 1 off to the side along y. For a point far beyond +x, the exact
  // nearest centre is pixel 1 (smaller distance), but the clamped point is near pixel 0.
  {
    const PixelIndex index(layout(PixelShape::circle, 0.01, 0.0, {{0.0, 0.0}, {0.03, 0.2}}));
    CHECK(index.nearest(10.0, 0.0) == 0);
    CHECK(index.nearest(0.0, 0.0) == 0);
    CHECK(index.nearest(0.03, 0.2) == 1);
  }
  // The same along y: pixel 1 lies off to the side along x.
  {
    const PixelIndex index(layout(PixelShape::circle, 0.01, 0.0, {{0.0, 0.0}, {0.2, 0.03}}));
    CHECK(index.nearest(0.0, 10.0) == 0);
    CHECK(index.nearest(0.2, 0.03) == 1);
  }
  // Far below and to the left: the clamped corner of the grid.
  {
    const PixelIndex index(layout(PixelShape::circle, 0.01, 0.0, {{0.0, 0.0}, {0.03, 0.2}}));
    CHECK(index.nearest(-10.0, -10.0) == 0);
    CHECK(index.nearest(-10.0, 0.1) == 0 || index.nearest(-10.0, 0.1) == 1);
  }
}

// locate(): the direction may have any length (the path is a length along the unit direction), a
// zero or non-finite direction reaches no pixel, and a photon parallel to the pixel plane none.
void locate_direction_rules() {
  const CameraModel m = camera_fixtures::hex7();
  const PixelIndex index(m);
  // Start 1 m below the camera plane, direction (0.6, 0, 0.8) times any factor: lands at x = 0.75
  // from the start x, after 1.25 m.
  for (const double scale : {1.0, 2.0, 0.25, 40.0}) {
    const PixelLanding landing = index.locate(-0.75, 0.0, -1.0, 0.6 * scale, 0.0, 0.8 * scale);
    CHECK(landing.pixel == 0);
    CHECK_NEAR(landing.path, 1.25, 1e-12);
  }
  // Lands on pixel 1 (30 degrees, 0.05 m from the centre) with a y component.
  {
    const double tx = m.pixels.x[1], ty = m.pixels.y[1];
    const PixelLanding landing = index.locate(tx - 0.12, ty + 0.16, -1.0, 0.6, -0.8, 5.0);
    const double length = std::sqrt(0.36 + 0.64 + 25.0);
    // The photon travels (1.0 / 5.0) * length to the plane.
    CHECK(landing.pixel == 1);
    CHECK_NEAR(landing.path, 1.0 / 5.0 * length, 1e-12);
  }
  CHECK(index.locate(0.0, 0.0, -1.0, 0.0, 0.0, 0.0).pixel == -1);
  CHECK(index.locate(0.0, 0.0, -1.0, 1.0, 0.0, 0.0).pixel == -1); // parallel to the plane
  CHECK(index.locate(0.0, 0.0, -1.0, std::numeric_limits<double>::quiet_NaN(), 0.0, 1.0).pixel ==
        -1);
  CHECK(index.locate(std::numeric_limits<double>::infinity(), 0.0, 0.0, 0.0, 0.0, 1.0).pixel == -1);
  CHECK(index.locate(0.0, 0.0, std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0, 1.0).pixel ==
        -1);
  // On the camera plane in a gap, or outside the camera.
  CHECK(index.locate(5.0, 5.0, 0.0, 0.0, 0.0, 1.0).pixel == -1);
  CHECK(index.locate(0.0, 0.0, 0.0, 0.0, 0.0, 1.0).pixel == 0);
}

} // namespace

int main() {
  return run_checks([] {
    shape_boundaries();
    boundary_tolerance();
    tips_of_touching_diamonds();
    find_matches_brute_force();
    nearest_matches_brute_force();
    nearest_in_distant_rings();
    nearest_ties();
    nearest_outside_the_grid();
    locate_direction_rules();
  });
}
