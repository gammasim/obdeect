// Curved focal surface: does the stream x/y of a photon recover the pixel it hits?
//
// Convention (docs/camera/model.md): the stream x/y is the photon's hit point on the focal surface
// of the optical model (a sphere here), z is implied by the surface. A pixel's sensitive surface
// is tangent to the focal surface at the pixel centre, offset along the axis by the pixel z (0 for
// pixels on the focal surface). The lookup (PixelIndex::find) uses x/y only: it does not apply the
// offset shift and it uses the axis-aligned square footprint in x/y.
//
// Truth: the ray crosses the tangent plane of a pixel at a point; the true pixel is the one whose
// square footprint on that tangent plane contains the crossing (footprint side 6 mm, tilt up to
// 13 deg at r = 0.2 m). Photons are generated from target points on the tangent planes: the target
// is the point of the ray on the sensitive surface, the stored photon is the ray's hit on the
// focal sphere.
//
// Sections: S1 centres, S2 interior points (must be assigned correctly, asserted), S3 border band
// (mismatch fractions vs incidence; assert for |offset| >= 0.6 mm), S4 pixel z offset 2 mm (lateral
// shift and lookup mismatches), S5 incidence angle to the tilted normal, S6 flight time.

#include "camera_fixtures.hpp"
#include "check.hpp"
#include "curved_fixtures.hpp"

#include "obdeect/camera/detection.hpp"
#include "obdeect/camera/geometry.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <utility>
#include <vector>

using namespace obdeect::camera;
using namespace curved_fixtures;

namespace {

constexpr double deg = std::numbers::pi / 180.0;
constexpr double speed_of_light_m_ns = 0.299792458;

// Brute-force truth over pixels: the pixel whose footprint contains the ray's crossing (-1 none).
std::int32_t plane_lookup(const CameraModel &m, const Ray &r) {
  for (std::size_t j = 0; j < m.pixels.size(); ++j) {
    if (std::hypot(m.pixels.x[j] - r.x, m.pixels.y[j] - r.y) > 0.03) {
      continue;
    }
    if (in_footprint(m, j, crossing(m, j, r))) {
      return static_cast<std::int32_t>(j);
    }
  }
  return -1;
}

// Interior sample points of pixel i on the sensitive surface: centre and a 3 x 3 grid at 2 mm.
std::vector<Vec3> interior_points(const CameraModel &m, std::size_t i) {
  std::vector<Vec3> pts;
  for (const double u : {-2e-3, 0.0, 2e-3}) {
    for (const double v : {-2e-3, 0.0, 2e-3}) {
      pts.push_back(tangent_point(m, i, u, v));
    }
  }
  return pts;
}

} // namespace

int main() {
  return run_checks([] {
    const CurvedCamera cam = curved_camera(1.0, 0.0);
    const CameraModel &m = cam.model;
    const PixelIndex index(m);
    const std::size_t n_pix = m.pixels.size();
    const double h = 0.5 * pixel_side;

    // S0: fixture. Unit normals towards the centre of curvature; pixel z offsets zero.
    std::printf("\nS0 fixture: %zu pixels, pitch %.4f m, side %.4f m, focal sphere R = %.2f m "
                "(synthetic)\n",
                n_pix, pixel_pitch, pixel_side, sphere_radius);
    double max_sag = 0.0;
    double max_tilt = 0.0;
    double max_normal_err = 0.0;
    double max_dz = 0.0;
    for (std::size_t i = 0; i < n_pix; ++i) {
      const Vec3 f = focal_point(m, i);
      const Vec3 n = pixel_normal(m, i);
      const Vec3 to_centre = normalize(Vec3{0.0, 0.0, sphere_radius} - f);
      max_normal_err = std::max(max_normal_err, std::sqrt(dot(n - to_centre, n - to_centre)));
      max_sag = std::max(max_sag, f.z);
      max_tilt = std::max(max_tilt, std::acos(std::clamp(n.z, -1.0, 1.0)));
      max_dz = std::max(max_dz, std::abs(m.pixels.z[i]));
    }
    std::printf(
        "  max sag of focal surface %.2f mm, max tilt of normal from z %.2f deg, max normal "
        "error %.2e, max pixel z offset %.2e m\n",
        max_sag * 1e3, max_tilt / deg, max_normal_err, max_dz);
    CHECK(max_normal_err < 1e-12);
    CHECK(max_dz == 0.0);
    for (const int k : {0, 8, 16, 24}) {
      int count = 0;
      for (const int r : cam.ring) {
        count += r == k ? 1 : 0;
      }
      std::printf("  ring %2d: %d pixels\n", k, count);
    }

    // S1: photons hitting a pixel centre on the focal surface, at any incidence: the stored x/y is
    // the centre, so the lookup must return the pixel.
    std::printf("\nS1 pixel centres (photon hits the centre on the focal surface)\n");
    for (const double theta_deg : {0.0, 20.0, 40.0}) {
      std::size_t mismatched = 0;
      for (std::size_t i = 0; i < n_pix; ++i) {
        const Ray r = ray_through(focal_point(m, i), direction(theta_deg * deg, 0.0));
        mismatched += index.find(r.x, r.y) != static_cast<std::int32_t>(i) ? 1 : 0;
      }
      std::printf("  theta %4.1f deg: %zu of %zu centres misassigned\n", theta_deg, mismatched,
                  n_pix);
      CHECK(mismatched == 0);
    }

    // S2: interior points (centre and 3 x 3 grid at 2 mm, inside the 3 mm half side). The stored
    // x/y is the focal-surface hit of the ray; truth is the footprint crossing (brute force on
    // every 8th pixel as a cross-check). Asserted: interior points must be assigned correctly.
    // Reference, if x/y were given at z = 0 instead of on the focal surface (earlier convention,
    // same geometry): misassigned 16.9 %, 34.4 %, 64.8 %, 77.8 %, 84.6 % at 5, 10, 20, 30, 40 deg;
    // max projection shift 2.1, 4.3, 8.8, 14.0, 20.3 mm.
    std::printf("\nS2 interior points, x/y lookup vs footprint crossing\n");
    std::printf("  %6s %9s %9s %9s %14s %14s\n", "theta", "points", "misassgn", "fraction",
                "max|dxy| mm", "brute_mis");
    for (const double theta_deg : {5.0, 10.0, 20.0, 30.0, 40.0}) {
      std::size_t n = 0;
      std::size_t mismatched = 0;
      std::size_t brute_mis = 0;
      double max_dxy = 0.0;
      for (std::size_t i = 0; i < n_pix; ++i) {
        for (const double phi_deg : {0.0, 90.0, 180.0, 270.0}) {
          for (const Vec3 &target : interior_points(m, i)) {
            const Ray r = ray_through(target, direction(theta_deg * deg, phi_deg * deg));
            ++n;
            mismatched += index.find(r.x, r.y) != static_cast<std::int32_t>(i) ? 1 : 0;
            max_dxy = std::max(max_dxy, std::hypot(target.x - r.x, target.y - r.y));
            if (i % 8 == 0) {
              brute_mis += plane_lookup(m, r) != static_cast<std::int32_t>(i) ? 1 : 0;
            }
          }
        }
      }
      std::printf("  %4.0f d %9zu %9zu %9.4f %14.4f %14zu\n", theta_deg, n, mismatched,
                  static_cast<double>(mismatched) / static_cast<double>(n), max_dxy * 1e3,
                  brute_mis);
      CHECK(mismatched == 0);
      CHECK(brute_mis == 0);
    }

    // S3: border band. Target points at signed offsets d from the footprint edge (negative inside),
    // over all pixels, four edges, four azimuths. A point is truly inside when the crossing of its
    // ray lies in the footprint. Counts: inside points missed, outside points claimed, per |d|.
    std::printf("\nS3 border band (edge offsets 0.02-1.0 mm), x/y lookup vs footprint crossing\n");
    std::printf("  %6s %14s %14s %14s %14s\n", "theta", "|d|<=0.1 frac", "|d|>=0.6 frac",
                "|d|<=0.1 n", "|d|>=0.6 n");
    for (const double theta_deg : {0.0, 5.0, 10.0, 20.0, 30.0, 40.0}) {
      std::size_t n_small = 0;
      std::size_t mis_small = 0;
      std::size_t n_large = 0;
      std::size_t mis_large = 0;
      for (std::size_t i = 0; i < n_pix; ++i) {
        for (const double phi_deg : {0.0, 90.0, 180.0, 270.0}) {
          for (const double delta : {-1.0e-3, -0.6e-3, -0.3e-3, -0.1e-3, -0.05e-3, -0.02e-3,
                                     0.02e-3, 0.05e-3, 0.1e-3, 0.3e-3, 0.6e-3, 1.0e-3}) {
            const double a = h + delta;
            for (int edge = 0; edge < 4; ++edge) {
              const double u = edge == 0 ? a : (edge == 1 ? -a : 0.0);
              const double v = edge == 2 ? a : (edge == 3 ? -a : 0.0);
              const Vec3 target = tangent_point(m, i, u, v);
              const Ray r = ray_through(target, direction(theta_deg * deg, phi_deg * deg));
              const bool truth = in_footprint(m, i, crossing(m, i, r));
              const bool claimed = index.find(r.x, r.y) == static_cast<std::int32_t>(i);
              const bool miss = truth != claimed;
              if (std::abs(delta) <= 0.1e-3) {
                ++n_small;
                mis_small += miss ? 1 : 0;
              } else if (std::abs(delta) >= 0.6e-3) {
                ++n_large;
                mis_large += miss ? 1 : 0;
              }
            }
          }
        }
      }
      std::printf("  %4.0f d %14.4f %14.6f %14zu %14zu\n", theta_deg,
                  static_cast<double>(mis_small) / static_cast<double>(n_small),
                  static_cast<double>(mis_large) / static_cast<double>(n_large), n_small, n_large);
      CHECK(mis_large == 0);
    }

    // S4: pixel z offset dz = 2 mm (sensitive surface 2 mm off the focal surface along the axis).
    // Geometry: the ray crosses the offset surface laterally shifted from its focal-surface hit by
    // about dz tan(theta). The lookup uses the focal-surface x/y and does not apply this shift.
    // Reported: measured centre shift vs the flat-surface nominal dz tan(theta), and interior
    // mismatches (not asserted: the lookup is expected to misassign).
    std::printf("\nS4 pixel z offset dz = 2 mm: lateral shift and interior mismatches\n");
    const CurvedCamera off_cam = curved_camera(1.0, 2e-3);
    const CameraModel &mo = off_cam.model;
    const PixelIndex off_index(mo);
    std::printf("  %6s %16s %16s %14s %16s\n", "theta", "nominal dz tan", "measured centre",
                "interior miss", "max|dxy| int mm");
    for (const double theta_deg : {5.0, 10.0, 20.0, 30.0, 40.0}) {
      const Vec3 d = direction(theta_deg * deg, 0.0);
      double max_identity_err = 0.0;
      double centre_shift = 0.0;
      std::size_t n = 0;
      std::size_t mismatched = 0;
      double max_dxy = 0.0;
      for (std::size_t i = 0; i < mo.pixels.size(); ++i) {
        const Vec3 target = sensitive_centre(mo, i);
        const Ray rc = ray_through(target, d);
        const Vec3 hit{rc.x, rc.y, sag(std::hypot(rc.x, rc.y))};
        const Vec3 dt = target - hit;
        const double dxy = std::hypot(dt.x, dt.y);
        // Exact identity for a straight ray: |dxy| = |dz| tan(theta).
        max_identity_err =
            std::max(max_identity_err, std::abs(dxy - std::abs(dt.z) * std::tan(theta_deg * deg)));
        if (i % 4 == 0) {
          centre_shift = std::max(centre_shift, dxy);
        }
        for (const Vec3 &p : interior_points(mo, i)) {
          const Ray r = ray_through(p, d);
          ++n;
          mismatched += off_index.find(r.x, r.y) != static_cast<std::int32_t>(i) ? 1 : 0;
          max_dxy = std::max(max_dxy, std::hypot(p.x - r.x, p.y - r.y));
        }
      }
      std::printf("  %4.0f d %13.3f mm %13.3f mm %9zu/%-4zu %16.3f\n", theta_deg,
                  2.0 * std::tan(theta_deg * deg), centre_shift * 1e3, mismatched, n,
                  max_dxy * 1e3);
      // Tolerance 1e-7 m: stored x/y are float32 (about 1.5e-8 m at 0.2 m).
      CHECK(max_identity_err < 1e-7);
    }

    // S5: incidence angle. Detection uses the angle to the tilted pixel normal. A pixel near
    // r = 0.12 m is tilted by about 8 degrees; a light guide accepting up to 5 degrees must accept
    // a photon along the normal and reject one along the camera axis.
    std::printf("\nS5 incidence angle to the tilted normal (light-guide cut at 5 deg)\n");
    CurvedCamera lg_cam = curved_camera(1.0, 0.0);
    CameraModel &lg = lg_cam.model;
    lg.detection.light_guide = Curve{{0.0, 5.0 * deg, 5.001 * deg, 1.6}, {1.0, 1.0, 0.0, 0.0}};
    std::size_t pix = 0;
    double best = 1e9;
    for (std::size_t i = 0; i < lg.pixels.size(); ++i) {
      const double d = std::hypot(lg.pixels.x[i] - 0.1216, lg.pixels.y[i]);
      if (d < best) {
        best = d;
        pix = i;
      }
    }
    const Vec3 nrm = pixel_normal(lg, pix);
    const PixelIndex lg_index(lg);
    const Vec3 target = sensitive_centre(lg, pix);
    const EventKey key{0x5EED, 1, 0, 0};
    const auto count_pe = [&](Vec3 d) {
      const std::vector<Ray> rays{ray_through(target, d, 2000.0)};
      PhotoElectrons out;
      DetectionCounts dc;
      detect(
          lg, [&lg_index](double x, double y) { return lg_index.find(x, y); }, chunk_of(rays), key,
          out, dc);
      return std::pair<std::size_t, std::int32_t>{out.size(), lg_index.find(rays[0].x, rays[0].y)};
    };
    const auto along_normal = count_pe(nrm);
    const auto along_axis = count_pe(Vec3{0.0, 0.0, 1.0});
    const double theta_n = std::acos(std::clamp(dot(nrm, Vec3{0.0, 0.0, 1.0}), -1.0, 1.0));
    std::printf("  pixel %zu (r = %.4f m, tilt %.2f deg)\n", pix,
                std::hypot(lg.pixels.x[pix], lg.pixels.y[pix]), theta_n / deg);
    std::printf(
        "  along normal: %zu of 2000 PEs (lookup %d); along axis: %zu of 2000 PEs (lookup %d)\n",
        along_normal.first, along_normal.second, along_axis.first, along_axis.second);
    std::printf("  detection_probability: along normal %.3f, along axis %.3f\n",
                detection_probability(lg, pix, 450.0, 0.0),
                detection_probability(lg, pix, 450.0, theta_n));
    CHECK(along_normal.second == static_cast<std::int32_t>(pix));
    CHECK(along_axis.second == static_cast<std::int32_t>(pix));
    CHECK(along_normal.first == 2000);
    CHECK(along_axis.first == 0);
    CHECK(detection_probability(lg, pix, 450.0, 0.0) == 1.0);
    CHECK(detection_probability(lg, pix, 450.0, theta_n) == 0.0);

    // S6: flight time. Arrival = t + (z / cz) / c + time_offset, with z the pixel's axial offset.
    // Checked at 2 deg (lookup correct) on the dz = 2 mm model. The true path from the focal hit to
    // the sensitive surface is compared with dz / cz for footprint points at 30 and 40 deg.
    std::printf("\nS6 flight time with dz = 2 mm\n");
    CameraModel tm = mo;
    tm.pixels.time_offset[pix] = 0.25;
    const PixelIndex tindex(tm);
    const std::size_t tpix = pix;
    const Vec3 t_target = sensitive_centre(tm, tpix);
    const Ray tr = ray_through(t_target, direction(2.0 * deg, 0.0), 5.0);
    Ray trt = tr;
    trt.t = 3.0;
    PhotoElectrons tout;
    DetectionCounts tdc;
    detect(
        tm, [&tindex](double x, double y) { return tindex.find(x, y); }, chunk_of({trt}),
        EventKey{0x5EED, 2, 0, 0}, tout, tdc);
    const double cz = trt.cz;
    const double expected = trt.t + (tm.pixels.z[tpix] / cz) / speed_of_light_m_ns + 0.25;
    double max_dt = 0.0;
    for (const double t : tout.time) {
      max_dt = std::max(max_dt, std::abs(t - expected));
    }
    std::printf("  %zu PEs at pixel %d, max |t - (t0 + dz/(cz c) + offset)| = %.3e ns\n",
                tout.size(), tindex.find(trt.x, trt.y), max_dt);
    CHECK(tout.size() == 5);
    CHECK(max_dt < 1e-9);

    // True path (focal hit to sensitive point, along the ray) minus dz / cz, for footprint points.
    for (const double theta_deg : {30.0, 40.0}) {
      double max_path_err = 0.0;
      for (std::size_t i = 0; i < mo.pixels.size(); i += 4) {
        for (const double u : {-h, 0.0, h}) {
          for (const double v : {-h, 0.0, h}) {
            const Vec3 p = tangent_point(mo, i, u, v);
            const Ray r = ray_through(p, direction(theta_deg * deg, 0.0));
            const Vec3 hit{r.x, r.y, sag(std::hypot(r.x, r.y))};
            const Vec3 d{r.cx, r.cy, r.cz};
            const double path = dot(p - hit, d);
            max_path_err = std::max(max_path_err, std::abs(path - mo.pixels.z[i] / r.cz));
          }
        }
      }
      std::printf("  theta %2.0f deg: max |true path - dz/cz| over footprint corners and edges = "
                  "%.4f mm (%.3f ps)\n",
                  theta_deg, max_path_err * 1e3, max_path_err / speed_of_light_m_ns * 1e3);
    }
  });
}
