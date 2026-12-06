// Pixel lookup on tilted pixels: a photon starts on the camera plane z = 0 and is followed along
// its direction to the sensitive plane of the pixel it reaches (PixelIndex::locate, the per-pixel
// plane through the pixel centre with the pixel normal, as sim_telarray does for module-tilted
// pixels).
//
// Sections: S1 hand-computed membership and path on a tilted module next to a flat module (module
// boundary, normal and oblique photons); S2 flat cameras reproduce the x/y lookup with zero path;
// S3 photons aimed at the centres of tilted pixels; S4 cone of photons, detect() against a brute
// force oracle over all pixels for a flat and a tilted (focal-sphere) camera.

#include "camera_fixtures.hpp"
#include "check.hpp"
#include "curved_fixtures.hpp"

#include "obdeect/camera/detection.hpp"
#include "obdeect/camera/geometry.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

using namespace obdeect::camera;
using namespace curved_fixtures;
using obdeect::stream::Column;
using obdeect::stream::Frame;
using obdeect::stream::PhotonChunk;

namespace {

constexpr double deg = std::numbers::pi / 180.0;

// One photon row on the camera plane (x, y at z = 0), unit weight.
struct Photon {
  double x, y, cx, cy, cz;
};

PhotonChunk chunk_of(const std::vector<Photon> &photons) {
  PhotonChunk chunk;
  chunk.frame = Frame::camera;
  chunk.first_index = 0;
  const std::uint32_t mask = obdeect::stream::required_columns |
                             obdeect::stream::column_bit(Column::wavelength) |
                             obdeect::stream::column_bit(Column::cz);
  chunk.resize(photons.size(), mask);
  for (std::size_t i = 0; i < photons.size(); ++i) {
    const Photon &p = photons[i];
    chunk[Column::x][i] = static_cast<float>(p.x);
    chunk[Column::y][i] = static_cast<float>(p.y);
    chunk[Column::cx][i] = static_cast<float>(p.cx);
    chunk[Column::cy][i] = static_cast<float>(p.cy);
    chunk[Column::cz][i] = static_cast<float>(p.cz);
    chunk[Column::t][i] = 0.0f;
    chunk[Column::w][i] = 1.0f;
    chunk[Column::wavelength][i] = 450.0f;
  }
  return chunk;
}

// Brute-force oracle: the pixel whose sensitive plane is crossed by the photon ahead of the camera
// plane (path >= 0) inside its square footprint. Ties: the smallest path. Returns -1 for none.
std::int32_t oracle_pixel(const CameraModel &m, const Photon &p) {
  const Vec3 d = normalize(Vec3{p.cx, p.cy, p.cz});
  const Vec3 s{p.x, p.y, 0.0};
  std::int32_t best = -1;
  double best_path = 0.0;
  for (std::size_t i = 0; i < m.pixels.size(); ++i) {
    const Vec3 n = pixel_normal(m, i);
    const Vec3 c{m.pixels.x[i], m.pixels.y[i], m.pixels.z[i]};
    const double facing = dot(d, n);
    if (facing == 0.0) {
      continue;
    }
    const double path = dot(c - s, n) / facing;
    if (path < 0.0) {
      continue;
    }
    const Vec3 hit = s + path * d;
    // Rotate the transverse camera axes using Rodrigues' formula. The flat fixture
    // has no tilt and the curved fixture normals all face the camera +z direction.
    const double sin_tilt = std::hypot(n.x, n.y);
    const Vec3 axis =
        sin_tilt > 0.0 ? Vec3{-n.y / sin_tilt, n.x / sin_tilt, 0.0} : Vec3{1.0, 0.0, 0.0};
    const Vec3 e1 = n.z * Vec3{1.0, 0.0, 0.0} + Vec3{0.0, 0.0, -sin_tilt * axis.y} +
                    ((1.0 - n.z) * axis.x) * axis;
    const Vec3 e2 = n.z * Vec3{0.0, 1.0, 0.0} + Vec3{0.0, 0.0, sin_tilt * axis.x} +
                    ((1.0 - n.z) * axis.y) * axis;
    const Vec3 u = hit - c;
    const double half = 0.5 * m.pixel_size + pixel_boundary_tolerance;
    if (std::abs(dot(u, e1)) <= half && std::abs(dot(u, e2)) <= half) {
      if (best < 0 || path < best_path) {
        best = static_cast<std::int32_t>(i);
        best_path = path;
      }
    }
  }
  return best;
}

// Two pixels: A (module 0) tilted with normal (0.6, 0, 0.8) through (-4.5, 0, 10) mm, B (module 1)
// flat with normal (0, 0, 1) through (4.5, 0, 10) mm. Square side 6 mm.
CameraModel boundary_camera() {
  CameraModel m;
  m.name = "test-module-boundary (hand-computed)";
  m.pixel_shape = PixelShape::square;
  m.pixel_size = 0.006;
  m.pixel_rotation = 0.0;
  camera_fixtures::add_pixel(m, -0.0045, 0.0, 0.010, 0.6, 0.0, 0.8);
  camera_fixtures::add_pixel(m, 0.0045, 0.0, 0.010, 0.0, 0.0, 1.0);
  m.pixels.module[1] = 1;
  camera_fixtures::set_common(m);
  return m;
}

} // namespace

int main() {
  return run_checks([] {
    // S1: hand-computed. For a photon along (0, 0, 1) from (x0, 0, 0), the crossing of pixel A's
    // plane is at path 0.75 (x_A - x0) + 0.010 with in-plane offset u = 1.25 (x0 - x_A), so A
    // contains the photon for |x0 + 4.5 mm| <= 2.4 mm. Pixel B (flat) gives path 0.010 and contains
    // the photon for |x0 - 4.5 mm| <= 3 mm.
    std::printf("\nS1 module boundary, hand-computed membership\n");
    const CameraModel bm = boundary_camera();
    const PixelIndex bindex(bm);
    struct Case {
      double x0;
      double cx;
      double cz;
      std::int32_t pixel;
      double path;
      const char *why;
    };
    const double c06 = 0.6;
    const double c08 = 0.8;
    const std::vector<Case> cases{
        {.x0 = -0.0045, .cx = 0.0, .cz = 1.0, .pixel = 0, .path = 0.010, .why = "A centre"},
        {.x0 = -0.0065, .cx = 0.0, .cz = 1.0, .pixel = 0, .path = 0.0115, .why = "A, 2.0 mm off"},
        {.x0 = -0.0070,
         .cx = 0.0,
         .cz = 1.0,
         .pixel = -1,
         .path = 0.0,
         .why = "A edge 2.5 mm, gap"},
        {.x0 = 0.0030, .cx = 0.0, .cz = 1.0, .pixel = 1, .path = 0.010, .why = "B, 1.5 mm off"},
        {.x0 = 0.0080, .cx = 0.0, .cz = 1.0, .pixel = -1, .path = 0.0, .why = "B edge 3.5 mm, gap"},
        {.x0 = -0.0005,
         .cx = c06,
         .cz = c08,
         .pixel = 1,
         .path = 0.0125,
         .why = "oblique: first A, then B (module boundary)"},
        {.x0 = 0.0030,
         .cx = c06,
         .cz = c08,
         .pixel = -1,
         .path = 0.0,
         .why = "oblique: B crossing 6.1 mm off, gap"},
    };
    for (const Case &c : cases) {
      const PixelLanding got = bindex.locate(c.x0, 0.0, 0.0, c.cx, 0.0, c.cz);
      std::printf("  x0 %+.4f m, d = (%.1f, 0, %.1f): pixel %d path %.5f m (%s)\n", c.x0, c.cx,
                  c.cz, got.pixel, got.path, c.why);
      CHECK(got.pixel == c.pixel);
      if (c.pixel >= 0) {
        CHECK_NEAR(got.path, c.path, 1e-12);
      }
      CHECK(oracle_pixel(bm, Photon{c.x0, 0.0, c.cx, 0.0, c.cz}) == c.pixel);
    }
    // A pixel whose normal is parallel to x has a valid in-plane basis (y, z): a photon along +x
    // lands on it inside the square footprint and misses it outside.
    CameraModel sideways;
    sideways.name = "test-normal-along-x (hand-computed)";
    sideways.pixel_shape = PixelShape::square;
    sideways.pixel_size = 0.006;
    sideways.pixel_rotation = 0.0;
    camera_fixtures::add_pixel(sideways, 0.0, 0.0, 0.010, 1.0, 0.0, 0.0);
    camera_fixtures::set_common(sideways);
    const PixelIndex sindex(sideways);
    const PixelLanding side_hit = sindex.locate(-0.005, 0.0, 0.012, 1.0, 0.0, 0.0);
    CHECK(side_hit.pixel == 0);
    CHECK_NEAR(side_hit.path, 0.005, 1e-12);
    CHECK(sindex.locate(-0.005, 0.0, 0.015, 1.0, 0.0, 0.0).pixel == -1);

    // SST pixel 1416 and LED 1454 from the South 7.0.0 camera comparison, in metres
    // and in the obdeect camera frame. The module rotation puts this ray 3.72 um
    // outside the x edge. Projecting camera x into the pixel plane accepts it.
    CameraModel sst_pixel;
    sst_pixel.name = "SSTS-01 pixel 1416, model 7.0.0";
    sst_pixel.pixel_shape = PixelShape::square;
    sst_pixel.pixel_size = 0.006;
    camera_fixtures::add_pixel(sst_pixel, -0.09610, -0.11041, 0.01157375442724856,
                               0.07620915682649618, 0.12646364951772862, 0.9890394884768007);
    camera_fixtures::set_common(sst_pixel);
    const PixelIndex sst_index(sst_pixel);
    CHECK(sst_index.locate(-0.09908217, -0.11301176, 0.0, 0.0, 0.0, 1.0).pixel == -1);
    // Move the ray 10 um inward along camera x to put it inside the aperture.
    CHECK(sst_index.locate(-0.09907217, -0.11301176, 0.0, 0.0, 0.0, 1.0).pixel == 0);

    // A photon that starts above the camera plane (hit height z = 4 mm on a curved surface) is
    // followed from there: to flat pixel B (plane at 10 mm) the path is 6 mm.
    const PixelLanding above = bindex.locate(0.0045, 0.0, 0.004, 0.0, 0.0, 1.0);
    CHECK(above.pixel == 1);
    CHECK_NEAR(above.path, 0.006, 1e-12);

    // The lookup must not depend on the length of the direction vector.
    CHECK(bindex.locate(-0.0065, 0.0, 0.0, 0.0, 0.0, 5.0).pixel == 0);
    CHECK_NEAR(bindex.locate(-0.0065, 0.0, 0.0, 0.0, 0.0, 5.0).path, 0.0115, 1e-12);

    // S2: flat cameras. locate() on the camera plane equals find() with zero path, for random
    // photons over the camera and beyond it.
    std::printf("\nS2 flat camera: locate() equals find() on the camera plane\n");
    const CameraModel flat = focal_camera(false);
    const PixelIndex findex(flat);
    std::size_t mismatched = 0;
    std::size_t hits = 0;
    std::uint64_t state = 0x9E3779B97F4A7C15ULL;
    const auto uniform = [&state]() {
      state = state * 6364136223846793005ULL + 1442695040888963407ULL;
      return static_cast<double>(state >> 11) * (1.0 / 9007199254740992.0);
    };
    for (int k = 0; k < 20000; ++k) {
      const double x = (2.0 * uniform() - 1.0) * 0.23;
      const double y = (2.0 * uniform() - 1.0) * 0.23;
      const double theta = 40.0 * deg * uniform();
      const double phi = 2.0 * std::numbers::pi * uniform();
      const double cx = std::sin(theta) * std::cos(phi);
      const double cy = std::sin(theta) * std::sin(phi);
      const double cz = std::cos(theta);
      const PixelLanding got = findex.locate(x, y, 0.0, cx, cy, cz);
      if (got.pixel != findex.find(x, y) || got.path != 0.0) {
        ++mismatched;
      }
      hits += got.pixel >= 0 ? 1 : 0;
    }
    std::printf("  20000 photons, %zu in pixels, %zu mismatches\n", hits, mismatched);
    CHECK(mismatched == 0);
    CHECK(hits > 1000);

    // S3: photons aimed at the centres of tilted pixels (sphere, theta up to 30 deg). The photon
    // through a centre is found at that centre; its path is the distance to the centre.
    std::printf("\nS3 tilted pixels: photons through the pixel centres\n");
    const CameraModel tilted = focal_camera(true);
    const PixelIndex tindex(tilted);
    std::size_t missed = 0;
    std::size_t total = 0;
    for (const double theta_deg : {0.0, 15.0, 30.0}) {
      for (std::size_t i = 0; i < tilted.pixels.size(); ++i) {
        const Vec3 d = direction(theta_deg * deg, 0.7 * static_cast<double>(i));
        const Vec3 c{tilted.pixels.x[i], tilted.pixels.y[i], tilted.pixels.z[i]};
        const double s = -c.z / d.z; // back to the camera plane along d
        const Vec3 start = c + s * d;
        const PixelLanding got = tindex.locate(start.x, start.y, start.z, d.x, d.y, d.z);
        ++total;
        if (got.pixel != static_cast<std::int32_t>(i) || std::abs(got.path + s) > 1e-9) {
          ++missed;
        }
      }
    }
    std::printf("  %zu photons, %zu not returned at their centre pixel\n", total, missed);
    CHECK(missed == 0);

    // S4: cone of photons: the photoelectron counts of detect() against a brute-force oracle over
    // every pixel. QE 1 and unit weights: one PE per detected photon.
    std::printf("\nS4 cone (half angle 25 deg) on flat and tilted cameras\n");
    std::vector<Photon> cone;
    cone.reserve(40000);
    for (int k = 0; k < 40000; ++k) {
      const double r = 0.2 * std::sqrt(uniform());
      const double a = 2.0 * std::numbers::pi * uniform();
      const double mu = std::cos(25.0 * deg) + (1.0 - std::cos(25.0 * deg)) * uniform();
      const double sn = std::sqrt(1.0 - mu * mu);
      const double phi = 2.0 * std::numbers::pi * uniform();
      cone.push_back(
          Photon{r * std::cos(a), r * std::sin(a), sn * std::cos(phi), sn * std::sin(phi), mu});
    }
    const PhotonChunk chunk = chunk_of(cone);
    const auto count_detected = [&chunk](const CameraModel &m, const PixelIndex &index) {
      PhotoElectrons out;
      DetectionCounts dc;
      const EventKey key{.seed = 0x5EED, .event = 3, .telescope = 0, .reuse = 0};
      detect(
          m,
          [&index](double x, double y, double z, double cx, double cy, double cz) {
            return index.locate(x, y, z, cx, cy, cz);
          },
          chunk, key, out, dc);
      return out.size();
    };
    const auto count_oracle = [&cone](const CameraModel &m) {
      std::size_t n = 0;
      for (const Photon &p : cone) {
        n += oracle_pixel(m, p) >= 0 ? 1 : 0;
      }
      return n;
    };
    const std::size_t flat_detect = count_detected(flat, findex);
    const std::size_t tilted_detect = count_detected(tilted, tindex);
    const std::size_t flat_oracle = count_oracle(flat);
    const std::size_t tilted_oracle = count_oracle(tilted);
    std::printf("  flat: detect %zu, oracle %zu; tilted: detect %zu, oracle %zu\n", flat_detect,
                flat_oracle, tilted_detect, tilted_oracle);
    std::printf("  p.e. ratio tilted/flat: detect %.5f, oracle %.5f\n",
                static_cast<double>(tilted_detect) / static_cast<double>(flat_detect),
                static_cast<double>(tilted_oracle) / static_cast<double>(flat_oracle));
    CHECK(flat_detect == flat_oracle);
    CHECK(tilted_detect == tilted_oracle);
    CHECK(flat_detect > 1000);
  });
}
