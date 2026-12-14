#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/geometry.hpp"
#include "obdeect/camera/model.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>

using namespace obdeect::camera;

namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kSqrt3 = 1.7320508075688772;

// Deterministic 64-bit LCG (Knuth MMIX constants), uniform in [0, 1).
class Lcg {
public:
  explicit Lcg(std::uint64_t seed) : state_(seed) {}
  [[nodiscard]] double next() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state_ >> 11) * 0x1.0p-53;
  }

private:
  std::uint64_t state_;
};

struct CrossCheck {
  std::size_t mismatches{}; // find() differs from the brute-force lowest index
  std::size_t hits{};       // points inside at least one pixel
  std::size_t shared{};     // points inside more than one pixel
};

// Compares PixelIndex::find with the lowest index from a brute-force loop over pixel_contains,
// for n deterministic random points in the bounding box of the pixels (padded by one pixel size).
CrossCheck cross_check(const CameraModel &m, std::size_t n, std::uint64_t seed) {
  double xmin = std::numeric_limits<double>::infinity();
  double xmax = -xmin;
  double ymin = xmin;
  double ymax = xmax;
  for (std::size_t i = 0; i < m.pixels.size(); ++i) {
    xmin = std::min(xmin, m.pixels.x[i]);
    xmax = std::max(xmax, m.pixels.x[i]);
    ymin = std::min(ymin, m.pixels.y[i]);
    ymax = std::max(ymax, m.pixels.y[i]);
  }
  xmin -= m.pixel_size;
  xmax += m.pixel_size;
  ymin -= m.pixel_size;
  ymax += m.pixel_size;

  const PixelIndex index(m);
  Lcg rng(seed);
  CrossCheck result;
  for (std::size_t k = 0; k < n; ++k) {
    const double x = xmin + (xmax - xmin) * rng.next();
    const double y = ymin + (ymax - ymin) * rng.next();
    std::int32_t expected = -1;
    std::size_t count = 0;
    for (std::size_t i = 0; i < m.pixels.size(); ++i) {
      if (pixel_contains(m, i, x, y)) {
        if (expected < 0) {
          expected = static_cast<std::int32_t>(i);
        }
        ++count;
      }
    }
    if (index.find(x, y) != expected) {
      ++result.mismatches;
    }
    if (expected >= 0) {
      ++result.hits;
    }
    if (count > 1) {
      ++result.shared;
    }
  }
  return result;
}

CameraModel with_rotation(CameraModel m, double rotation) {
  m.pixel_rotation = rotation;
  return m;
}

CameraModel with_shape(CameraModel m, PixelShape shape) {
  m.pixel_shape = shape;
  return m;
}

} // namespace

int main() {
  return run_checks([] {
    const CameraModel hex = camera_fixtures::hex7();
    const CameraModel sq = camera_fixtures::square4_curved();
    const PixelIndex hex_index(hex);
    const PixelIndex sq_index(sq);
    CHECK(hex_index.size() == 7);
    CHECK(sq_index.size() == 4);

    const double size = hex.pixel_size; // flat-to-flat, 0.05 m
    const double apothem = 0.5 * size;  // 0.025 m
    const double circumradius = size / kSqrt3;
    const double inset = 1e-6; // relative inset from an edge or vertex

    // Centre of each pixel maps to itself.
    for (std::size_t i = 0; i < hex.pixels.size(); ++i) {
      const double x = hex.pixels.x[i];
      const double y = hex.pixels.y[i];
      CHECK(pixel_contains(hex, i, x, y));
      CHECK(hex_index.find(x, y) == static_cast<std::int32_t>(i));
    }
    for (std::size_t i = 0; i < sq.pixels.size(); ++i) {
      CHECK(sq_index.find(sq.pixels.x[i], sq.pixels.y[i]) == static_cast<std::int32_t>(i));
    }

    // Hexagon: points just inside each vertex (on the x axis at 60 k degrees) and each flat side
    // (normals at 30 + 60 k degrees) map to pixel 0.
    for (int k = 0; k < 6; ++k) {
      const double vt = kPi / 3.0 * k;
      const double vx = (1.0 - inset) * circumradius * std::cos(vt);
      const double vy = (1.0 - inset) * circumradius * std::sin(vt);
      CHECK(pixel_contains(hex, 0, vx, vy));
      CHECK(hex_index.find(vx, vy) == 0);

      const double et = kPi / 6.0 + kPi / 3.0 * k;
      const double ex = (1.0 - inset) * apothem * std::cos(et);
      const double ey = (1.0 - inset) * apothem * std::sin(et);
      CHECK(pixel_contains(hex, 0, ex, ey));
      CHECK(hex_index.find(ex, ey) == 0);
    }
    // Just outside a flat side of pixel 0 (flat sides at y = +-apothem at rotation 0) is not pixel
    // 0.
    CHECK(!pixel_contains(hex, 0, 0.0, (1.0 + 1e-4) * apothem));

    // Shared hexagon edge between pixel 0 and pixel 1 (centre at 30 degrees): the midpoint lies on
    // the edge of both pixels and resolves to the lower index.
    const double c30 = std::cos(kPi / 6.0);
    const double s30 = 0.5;
    const double mx = apothem * c30; // edge midpoint = apothem * (cos30, sin30)
    const double my = apothem * s30;
    CHECK(pixel_contains(hex, 0, mx, my));
    CHECK(pixel_contains(hex, 1, mx, my));
    CHECK(hex_index.find(mx, my) == 0);

    // Midpoint between the centres of pixels 1 (30 degrees) and 2 (90 degrees): shared edge,
    // index 1.
    const double bx = 0.5 * (hex.pixels.x[1] + hex.pixels.x[2]);
    const double by = 0.5 * (hex.pixels.y[1] + hex.pixels.y[2]);
    CHECK(pixel_contains(hex, 1, bx, by));
    CHECK(pixel_contains(hex, 2, bx, by));
    CHECK(hex_index.find(bx, by) == 1);

    // Gaps: beyond the outer flat side of pixel 1, and far away.
    const double dir30x = c30;
    const double dir30y = s30;
    const double beyond_x = hex.pixels.x[1] + (apothem + 0.01) * dir30x;
    const double beyond_y = hex.pixels.y[1] + (apothem + 0.01) * dir30y;
    CHECK(hex_index.find(beyond_x, beyond_y) == -1);
    CHECK(hex_index.find(0.1, 0.0) == -1);

    // Square: the gap between four pixels (pitch 0.0064, side 0.006) at the origin is outside.
    CHECK(sq_index.find(0.0, 0.0) == -1);
    CHECK(sq_index.find(0.0063, 0.0032) == -1);
    // Square corners: just inside each corner of each pixel maps to that pixel.
    const double half = 0.5 * sq.pixel_size;
    for (std::size_t i = 0; i < sq.pixels.size(); ++i) {
      for (const double sx : {-1.0, 1.0}) {
        for (const double sy : {-1.0, 1.0}) {
          const double px = sq.pixels.x[i] + sx * half * (1.0 - inset);
          const double py = sq.pixels.y[i] + sy * half * (1.0 - inset);
          CHECK(pixel_contains(sq, i, px, py));
          CHECK(sq_index.find(px, py) == static_cast<std::int32_t>(i));
        }
      }
    }

    // Rotation: hexagon rotated by 30 degrees has flat sides parallel to y, so its apothem lies
    // along x. Rotation 0 has vertices on x at size/sqrt(3) = 0.02887 m and apothem 0.025 m
    // along y.
    const CameraModel hex_rot = with_rotation(hex, kPi / 6.0);
    CHECK(pixel_contains(hex, 0, 0.026, 0.0));      // |sqrt3/2 * 0.026| = 0.0225 <= 0.025
    CHECK(!pixel_contains(hex_rot, 0, 0.026, 0.0)); // flat side at x = 0.025
    CHECK(pixel_contains(hex_rot, 0, 0.0249, 0.0));
    CHECK(!pixel_contains(hex_rot, 0, 0.0251, 0.0));
    CHECK(!pixel_contains(hex, 0, 0.0, 0.028));    // beyond the apothem along y
    CHECK(pixel_contains(hex_rot, 0, 0.0, 0.028)); // vertex of the rotated hexagon at 90 degrees
    // (0, 0.028) is in pixel 0 and in pixel 2 (centre (0, 0.05)); the lower index wins.
    CHECK(pixel_contains(hex_rot, 2, 0.0, 0.028));
    CHECK(PixelIndex(hex_rot).find(0.0, 0.028) == 0);

    // Circle: diameter = size, so the radius is 0.025 m.
    const CameraModel circ = with_shape(hex, PixelShape::circle);
    const PixelIndex circ_index(circ);
    CHECK(pixel_contains(circ, 0, 0.0249, 0.0));
    CHECK(pixel_contains(circ, 0, 0.0249 * std::cos(kPi / 4), 0.0249 * std::sin(kPi / 4)));
    CHECK(!pixel_contains(circ, 0, 0.0251, 0.0));
    CHECK(!pixel_contains(circ, 0, 0.0, 0.028));
    CHECK(circ_index.find(0.026, 0.0) == -1); // gap between circles
    CHECK(circ_index.find(0.0, 0.0) == 0);
    CHECK(circ_index.find(0.025, 0.0) == 0); // on the circle edge of pixel 0 only

    // Non-finite input is outside.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    CHECK(hex_index.find(nan, 0.0) == -1);
    CHECK(hex_index.find(0.0, nan) == -1);
    CHECK(hex_index.find(inf, 0.0) == -1);
    CHECK(hex_index.find(0.0, -inf) == -1);
    CHECK(sq_index.find(nan, nan) == -1);
    CHECK(!pixel_contains(hex, 0, nan, 0.0));

    // Invalid pixel index.
    CHECK(throws_with<std::out_of_range>([&] { (void)pixel_contains(hex, 7, 0.0, 0.0); }));

    // Random cross-check against brute force (lowest index), 20000 points per model.
    constexpr std::size_t n = 20000;
    const CrossCheck hex_check = cross_check(hex, n, 1);
    CHECK(hex_check.mismatches == 0);
    CHECK(hex_check.hits > 0 && hex_check.hits < n);

    const CrossCheck sq_check = cross_check(sq, n, 2);
    CHECK(sq_check.mismatches == 0);
    CHECK(sq_check.hits > 0 && sq_check.hits < n);

    const CrossCheck hex_rot_check = cross_check(hex_rot, n, 3);
    CHECK(hex_rot_check.mismatches == 0);
    CHECK(hex_rot_check.shared > 0); // overlapping rotated pixels exercise the lowest-index rule

    // 45 degrees: the rotated squares overlap over a sizeable area (at 0.3 rad the overlap is a
    // sliver that uniform sampling rarely hits).
    const CameraModel sq_rot = with_rotation(sq, kPi / 4.0);
    const CrossCheck sq_rot_check = cross_check(sq_rot, n, 4);
    CHECK(sq_rot_check.mismatches == 0);
    CHECK(sq_rot_check.shared > 0);

    const CrossCheck circ_check = cross_check(circ, n, 5);
    CHECK(circ_check.mismatches == 0);
    CHECK(circ_check.hits > 0 && circ_check.hits < n);

    // nearest(): the pixel with the nearest centre (lowest index on ties). Brute force over the
    // centres is the reference; points are drawn in the bounding box of the centres, inside the
    // grid.
    std::size_t nearest_mismatch = 0;
    std::uint64_t state = 0xC0FFEE1234ULL;
    const auto uniform = [&state]() {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      return static_cast<double>(state >> 11) * (1.0 / 9007199254740992.0);
    };
    for (const CameraModel *m : {&hex, &sq_rot, &circ}) {
      const PixelIndex index(*m);
      const auto [xlo, xhi] = std::minmax_element(m->pixels.x.begin(), m->pixels.x.end());
      const auto [ylo, yhi] = std::minmax_element(m->pixels.y.begin(), m->pixels.y.end());
      for (std::size_t k = 0; k < 4000; ++k) {
        const double x = *xlo + (*xhi - *xlo) * uniform();
        const double y = *ylo + (*yhi - *ylo) * uniform();
        double best = std::numeric_limits<double>::infinity();
        std::int32_t expected = -1;
        for (std::size_t i = 0; i < m->pixels.size(); ++i) {
          const double d2 = (m->pixels.x[i] - x) * (m->pixels.x[i] - x) +
                            (m->pixels.y[i] - y) * (m->pixels.y[i] - y);
          if (d2 < best) {
            best = d2;
            expected = static_cast<std::int32_t>(i);
          }
        }
        nearest_mismatch += index.nearest(x, y) == expected ? 0 : 1;
      }
    }
    CHECK(nearest_mismatch == 0);
    CHECK(PixelIndex(hex).nearest(std::numeric_limits<double>::quiet_NaN(), 0.0) == -1);
    CHECK(PixelIndex(hex).nearest(0.0, 1.0e3) >=
          0); // outside the grid: nearest to the clamped point

    // locate() of a photon on the plane of a flat camera: a point that no pixel contains (inside
    // the grid or far outside it) is a gap, and a hex tiling gives the pixel of find().
    {
      std::uint64_t lstate = 0x5eed1234abcdULL;
      const auto luniform = [&lstate]() {
        lstate = lstate * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(lstate >> 11) * (1.0 / 9007199254740992.0);
      };
      std::size_t locate_mismatch = 0;
      std::size_t locate_hits = 0;
      for (const CameraModel *m : {&hex, &sq_rot, &circ}) {
        const PixelIndex index(*m);
        for (std::size_t k = 0; k < 20000; ++k) {
          const double x = 0.5 * (2.0 * luniform() - 1.0);
          const double y = 0.5 * (2.0 * luniform() - 1.0);
          const double cx = 0.1 * (2.0 * luniform() - 1.0);
          const double cy = 0.1 * (2.0 * luniform() - 1.0);
          const PixelLanding hit = index.locate(x, y, 0.0, cx, cy, 0.99);
          const std::int32_t found = index.find(x, y);
          locate_hits += hit.pixel >= 0 ? 1 : 0;
          if ((found < 0) != (hit.pixel < 0) || (found >= 0 && m == &hex && hit.pixel != found)) {
            ++locate_mismatch;
          }
          if (hit.pixel < 0) {
            CHECK(hit.path == 0.0);
          }
        }
      }
      CHECK(locate_mismatch == 0);
      CHECK(locate_hits > 0);
    }
    // The same flat cameras with every normal along -z (a dual-mirror camera with pixel_frame T)
    // and photons with cz < 0 land on the same pixels as with normals along +z and cz > 0, inside
    // and far outside the grid (the flat-camera shortcut applies to both).
    {
      std::uint64_t lstate = 0x7a11c0ffee11ULL;
      const auto luniform = [&lstate]() {
        lstate = lstate * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(lstate >> 11) * (1.0 / 9007199254740992.0);
      };
      std::size_t mismatch = 0;
      for (const CameraModel *m : {&hex, &circ}) {
        CameraModel facing_down = *m;
        std::fill(facing_down.pixels.nz.begin(), facing_down.pixels.nz.end(), -1.0);
        const PixelIndex up(*m);
        const PixelIndex down(facing_down);
        for (std::size_t k = 0; k < 20000; ++k) {
          const double x = 2.0 * (2.0 * luniform() - 1.0);
          const double y = 2.0 * (2.0 * luniform() - 1.0);
          const double cx = 0.1 * (2.0 * luniform() - 1.0);
          const double cy = 0.1 * (2.0 * luniform() - 1.0);
          const PixelLanding a = up.locate(x, y, 0.0, cx, cy, 0.99);
          const PixelLanding b = down.locate(x, y, 0.0, cx, cy, -0.99);
          if (a.pixel != b.pixel || a.path != b.path) {
            ++mismatch;
          }
        }
      }
      CHECK(mismatch == 0);
    }
  });
}
