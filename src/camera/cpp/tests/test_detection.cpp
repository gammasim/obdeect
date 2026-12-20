#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/detection.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

using namespace obdeect::camera;
using obdeect::stream::Column;
using obdeect::stream::Frame;
using obdeect::stream::PhotonChunk;

namespace {

// One photon row: position (m), direction, time (ns), weight, wavelength (nm).
struct TestPhoton {
  double x, y, cx, cy, cz, t, w, wavelength;
};

PhotonChunk make_chunk(std::uint64_t first_index, const std::vector<TestPhoton> &photons,
                       bool with_cz = true) {
  PhotonChunk chunk;
  chunk.frame = Frame::camera;
  chunk.first_index = first_index;
  std::uint32_t mask =
      obdeect::stream::required_columns | obdeect::stream::column_bit(Column::wavelength);
  if (with_cz) {
    mask |= obdeect::stream::column_bit(Column::cz);
  }
  chunk.resize(photons.size(), mask);
  for (std::size_t i = 0; i < photons.size(); ++i) {
    const TestPhoton &p = photons[i];
    chunk[Column::x][i] = static_cast<float>(p.x);
    chunk[Column::y][i] = static_cast<float>(p.y);
    chunk[Column::cx][i] = static_cast<float>(p.cx);
    chunk[Column::cy][i] = static_cast<float>(p.cy);
    chunk[Column::t][i] = static_cast<float>(p.t);
    chunk[Column::w][i] = static_cast<float>(p.w);
    chunk[Column::wavelength][i] = static_cast<float>(p.wavelength);
    if (with_cz) {
      chunk[Column::cz][i] = static_cast<float>(p.cz);
    }
  }
  return chunk;
}

// Test lookup on the camera plane (flat pixels, path 0): a point belongs to pixel i if it lies
// within `radius` of the centre. Otherwise -1 (gap).
auto disc_lookup(const CameraModel &m, double radius) {
  return [&m, radius](double x, double y, double, double, double, double) {
    for (std::size_t i = 0; i < m.pixels.size(); ++i) {
      if (std::hypot(x - m.pixels.x[i], y - m.pixels.y[i]) <= radius) {
        return PixelLanding{.pixel = static_cast<std::int32_t>(i), .path = 0.0};
      }
    }
    return PixelLanding{};
  };
}

// Lookup through the geometry index (plane-based, returns the path to the pixel surface).
auto locate_with(const PixelIndex &index) {
  return [&index](double x, double y, double z, double cx, double cy, double cz) {
    return index.locate(x, y, z, cx, cy, cz);
  };
}

// Quantum efficiency flat at v over 300-600 nm.
void set_flat_qe(CameraModel &m, double v) {
  m.detection.quantum_efficiency = Curve{.x = {300.0, 600.0}, .y = {v, v}};
}

const EventKey key{.seed = 1234, .event = 7, .telescope = 2, .reuse = 0};

} // namespace

int main() {
  return run_checks([] {
    // detection_probability: QE at 400 nm is 0.3 for hex7; qe_scale multiplies; outside the QE
    // range the probability is 0.
    CameraModel hex = camera_fixtures::hex7();
    CHECK_NEAR(detection_probability(hex, 0, 400.0, 0.0), 0.3, 1e-12);
    hex.pixels.qe_scale[0] = 0.5;
    CHECK_NEAR(detection_probability(hex, 0, 400.0, 0.0), 0.15, 1e-12);
    CHECK_NEAR(detection_probability(hex, 0, 700.0, 0.0), 0.0, 0.0);
    CHECK(
        throws_with<std::out_of_range>([&] { (void)detection_probability(hex, 99, 400.0, 0.0); }));

    // Filter (theta rows, wavelength columns) and light guide (theta) multiply the QE.
    // At theta = 0.5 rad, 400 nm: filter = mean of the rows at 400 nm = (1.7 - 0.4 / 3) / 2;
    // light guide = 1 - 0.5 * 0.5 = 0.75.
    CameraModel g = camera_fixtures::hex7();
    g.detection.filter =
        Table2D{.u = {0.0, 1.0}, .v = {300.0, 600.0}, .values = {0.9, 0.7, 0.8, 0.6}};
    g.detection.light_guide = Curve{.x = {0.0, 1.0}, .y = {1.0, 0.5}};
    g.validate();
    CHECK_NEAR(detection_probability(g, 0, 400.0, 0.5),
               0.3 * 0.75 * ((0.9 - 0.2 / 3.0) + (0.8 - 0.2 / 3.0)) / 2.0, 1e-12);

    // Photon in a gap: no PE, weight_gap. Photon in a disabled pixel: weight_masked.
    {
      CameraModel m = camera_fixtures::hex7();
      set_flat_qe(m, 1.0);
      const auto lookup = disc_lookup(m, 0.024);
      PhotoElectrons out;
      DetectionCounts counts;
      detect(m, lookup,
             make_chunk(0, {{0.1, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 400.0},
                            {0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 3.0, 400.0}}),
             key, out, counts);
      CHECK(counts.rows == 2);
      CHECK_NEAR(counts.weight_in, 5.0, 0.0);
      CHECK_NEAR(counts.weight_gap, 2.0, 0.0);
      CHECK_NEAR(counts.weight_masked, 0.0, 0.0);
      CHECK(out.size() == 3); // weight 3 at p = 1

      m.pixels.enabled[0] = 0;
      PhotoElectrons out2;
      DetectionCounts counts2;
      detect(m, lookup, make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 400.0}}), key, out2,
             counts2);
      CHECK_NEAR(counts2.weight_masked, 2.0, 0.0);
      CHECK(counts2.photoelectrons == 0);
      CHECK(out2.size() == 0);
    }

    // Photon arriving from behind the pixel surface (cos(incidence) <= 0): weight_back, no PE.
    {
      CameraModel m = camera_fixtures::hex7();
      set_flat_qe(m, 1.0);
      m.pixels.nx[0] = 0.0;
      m.pixels.ny[0] = 1.0;
      m.pixels.nz[0] = 0.0;
      const auto lookup = disc_lookup(m, 0.024);
      PhotoElectrons out;
      DetectionCounts counts;
      detect(m, lookup, make_chunk(0, {{0.0, 0.0, 0.0, -0.6, 0.8, 0.0, 4.0, 400.0}}), key, out,
             counts);
      CHECK_NEAR(counts.weight_back, 4.0, 0.0);
      CHECK_NEAR(counts.weight_gap + counts.weight_masked, 0.0, 0.0);
      CHECK(out.size() == 0);
    }

    // p = 1, weight 5: exactly 5 PEs in the right pixel, at t + time offset.
    {
      CameraModel m = camera_fixtures::hex7();
      set_flat_qe(m, 1.0);
      m.pixels.time_offset[1] = 2.5;
      PhotoElectrons out;
      DetectionCounts counts;
      const auto lookup = disc_lookup(m, 0.024);
      detect(m, lookup,
             make_chunk(100, {{m.pixels.x[1], m.pixels.y[1], 0.0, 0.0, 1.0, 10.0, 5.0, 400.0}}),
             key, out, counts);
      CHECK(out.size() == 5);
      CHECK(counts.photoelectrons == 5);
      for (std::size_t k = 0; k < out.size(); ++k) {
        CHECK(out.pixel[k] == 1);
        CHECK_NEAR(out.time[k], 12.5, 1e-12);
        CHECK(out.photon[k] == 100);
      }
    }

    // Statistics: 200000 unit-weight photons at p = 0.3 (Binomial(1, p) per row).
    {
      CameraModel m = camera_fixtures::hex7();
      const auto lookup = disc_lookup(m, 0.024);
      PhotoElectrons out;
      DetectionCounts counts;
      const std::uint64_t n_total = 200000;
      const std::uint64_t per_chunk = 50000;
      for (std::uint64_t first = 0; first < n_total; first += per_chunk) {
        const std::vector<TestPhoton> photons(per_chunk, TestPhoton{.x = 0.0,
                                                                    .y = 0.0,
                                                                    .cx = 0.0,
                                                                    .cy = 0.0,
                                                                    .cz = 1.0,
                                                                    .t = 0.0,
                                                                    .w = 1.0,
                                                                    .wavelength = 400.0});
        detect(m, lookup, make_chunk(first, photons), key, out, counts);
      }
      const double n = static_cast<double>(n_total);
      const double p = 0.3;
      const double sigma = std::sqrt(p * (1.0 - p) / n);
      CHECK(counts.rows == n_total);
      CHECK(counts.photoelectrons == out.size());
      CHECK(std::abs(static_cast<double>(out.size()) / n - p) <= 5.0 * sigma);
    }

    // Statistics: 20000 rows of weight 2.5 at p = 0.3 (Poisson(0.75) per row). Mean error
    // sqrt(mu / n); variance of the sample variance sqrt((mu + 2 mu^2) / n) (Poisson kurtosis).
    {
      CameraModel m = camera_fixtures::hex7();
      const auto lookup = disc_lookup(m, 0.024);
      const std::size_t n = 20000;
      const std::vector<TestPhoton> photons(n, TestPhoton{.x = 0.0,
                                                          .y = 0.0,
                                                          .cx = 0.0,
                                                          .cy = 0.0,
                                                          .cz = 1.0,
                                                          .t = 0.0,
                                                          .w = 2.5,
                                                          .wavelength = 400.0});
      PhotoElectrons out;
      DetectionCounts counts;
      detect(m, lookup, make_chunk(0, photons), key, out, counts);
      std::vector<double> per_row(n, 0.0);
      for (const std::uint64_t id : out.photon) {
        per_row[static_cast<std::size_t>(id)] += 1.0;
      }
      double sum = 0.0;
      for (const double c : per_row) {
        sum += c;
      }
      const double mean = sum / static_cast<double>(n);
      double ss = 0.0;
      for (const double c : per_row) {
        ss += (c - mean) * (c - mean);
      }
      const double var = ss / static_cast<double>(n - 1);
      const double mu = 2.5 * 0.3;
      const double nd = static_cast<double>(n);
      CHECK(std::abs(mean - mu) <= 5.0 * std::sqrt(mu / nd));
      CHECK(std::abs(var - mu) <= 5.0 * std::sqrt((mu + 2.0 * mu * mu) / nd));
      CHECK_NEAR(counts.weight_in, 2.5 * nd, 1e-9);
    }

    // Chunking invariance: one chunk and two chunks (second with first_index offset) give the same
    // PEs. Mixed integer and fractional weights exercise both sampling paths.
    {
      CameraModel m = camera_fixtures::hex7();
      const auto lookup = disc_lookup(m, 0.024);
      std::vector<TestPhoton> photons;
      for (int i = 0; i < 1000; ++i) {
        const double cx = 0.2 * std::sin(static_cast<double>(i));
        const double cy = 0.1 * std::cos(static_cast<double>(i));
        const double cz = std::sqrt(1.0 - cx * cx - cy * cy);
        const double w = (i % 3 == 0) ? 1.0 : (i % 3 == 1 ? 2.0 : 0.7);
        photons.push_back(TestPhoton{.x = 0.03 * std::sin(0.37 * i),
                                     .y = 0.03 * std::cos(0.91 * i),
                                     .cx = cx,
                                     .cy = cy,
                                     .cz = cz,
                                     .t = 0.1 * i,
                                     .w = w,
                                     .wavelength = 350.0 + 50.0 * (i % 5)});
      }
      PhotoElectrons whole;
      PhotoElectrons parts;
      DetectionCounts cw;
      DetectionCounts cp;
      detect(m, lookup, make_chunk(0, photons), key, whole, cw);
      const std::vector<TestPhoton> head(photons.begin(), photons.begin() + 400);
      const std::vector<TestPhoton> tail(photons.begin() + 400, photons.end());
      detect(m, lookup, make_chunk(0, head), key, parts, cp);
      detect(m, lookup, make_chunk(400, tail), key, parts, cp);
      CHECK(whole.size() > 0);
      CHECK(whole.pixel == parts.pixel);
      CHECK(whole.time == parts.time);
      CHECK(whole.photon == parts.photon);
      CHECK(cw.photoelectrons == cp.photoelectrons);
      CHECK(cw.rows == cp.rows);
    }

    // Curved square4: flight time z / (cz c) from the focal plane; oblique incidence uses the
    // pixel normal, not the optical axis.
    {
      CameraModel m = camera_fixtures::square4_curved();
      set_flat_qe(m, 1.0);
      const PixelIndex curved_index(m);
      const auto lookup = locate_with(curved_index);
      const double cx = 0.1;
      const double cy = 0.0;
      const double cz = std::sqrt(1.0 - cx * cx - cy * cy);
      PhotoElectrons out;
      DetectionCounts counts;
      detect(m, lookup,
             make_chunk(0, {{m.pixels.x[0], m.pixels.y[0], cx, cy, cz, 2.0, 1.0, 400.0}}), key, out,
             counts);
      CHECK(out.size() == 1);
      CHECK(out.pixel.size() == 1 && out.pixel[0] == 0);
      // The photon starts on the camera plane at the pixel's x/y and reaches the pixel plane after
      // the path z n_z / (d . n) (the centre lies at height z above the plane).
      const double facing = cx * m.pixels.nx[0] + cy * m.pixels.ny[0] + cz * m.pixels.nz[0];
      const double path = m.pixels.z[0] * m.pixels.nz[0] / facing;
      if (out.size() == 1) {
        CHECK_NEAR(out.time[0], 2.0 + path / speed_of_light, 1e-9);
      }
      CHECK(m.pixels.z[0] > 0.0);

      // Light guide accepts only theta <= 0.002 rad. Pixel 3 is at (h, h) with normal n tilted by
      // about 0.0045 rad from the optical axis.
      m.detection.light_guide = Curve{.x = {0.0, 0.002}, .y = {1.0, 0.0}};
      m.validate();
      CHECK_NEAR(detection_probability(m, 3, 400.0, 0.0), 1.0, 1e-12);
      CHECK_NEAR(detection_probability(m, 3, 400.0, std::acos(m.pixels.nz[3])), 0.0, 0.0);
      const auto x3 = m.pixels.x[3];
      const auto y3 = m.pixels.y[3];
      PhotoElectrons along_normal;
      DetectionCounts cn;
      detect(m, lookup,
             make_chunk(
                 0, {{x3, y3, m.pixels.nx[3], m.pixels.ny[3], m.pixels.nz[3], 0.0, 1.0, 400.0}}),
             key, along_normal, cn);
      CHECK(along_normal.size() == 1);
      CHECK(along_normal.pixel.size() == 1 && along_normal.pixel[0] == 3);
      PhotoElectrons along_axis;
      DetectionCounts ca;
      detect(m, lookup, make_chunk(0, {{x3, y3, 0.0, 0.0, 1.0, 0.0, 1.0, 400.0}}), key, along_axis,
             ca);
      CHECK(along_axis.size() == 0);
      CHECK_NEAR(ca.weight_in, 1.0, 0.0);
      CHECK_NEAR(ca.weight_gap, 0.0, 0.0);
    }

    // Input errors throw before any output is written.
    {
      CameraModel m = camera_fixtures::hex7();
      set_flat_qe(m, 1.0);
      const auto lookup = disc_lookup(m, 0.024);
      CHECK(throws_with(
          [&] {
            PhotonChunk c = make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 400.0}});
            c.frame = Frame::ground;
            PhotoElectrons o;
            DetectionCounts k;
            detect(m, lookup, c, key, o, k);
          },
          "camera frame"));
      CHECK(throws_with(
          [&] {
            PhotonChunk c;
            c.frame = Frame::camera;
            c.resize(1, obdeect::stream::required_columns);
            PhotoElectrons o;
            DetectionCounts k;
            detect(m, lookup, c, key, o, k);
          },
          "wavelength"));
      CHECK(throws_with(
          [&] {
            PhotoElectrons o;
            DetectionCounts k;
            detect(m, lookup, make_chunk(0, {{0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 1.0, 400.0}}), key, o,
                   k);
          },
          "cz"));
      CHECK(throws_with(
          [&] {
            PhotoElectrons o;
            DetectionCounts k;
            detect(m, lookup, make_chunk(0, {{0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 400.0}}, false),
                   key, o, k);
          },
          "cz"));
      CHECK(throws_with(
          [&] {
            CameraModel bad = camera_fixtures::hex7();
            set_flat_qe(bad, 1.5);
            PhotoElectrons o;
            DetectionCounts k;
            detect(bad, disc_lookup(bad, 0.024),
                   make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 400.0}}), key, o, k);
          },
          "probability"));
    }

    // Empty chunk and counts merging.
    {
      CameraModel m = camera_fixtures::hex7();
      const auto lookup = disc_lookup(m, 0.024);
      PhotoElectrons out;
      DetectionCounts counts;
      detect(m, lookup, make_chunk(0, {}), key, out, counts);
      CHECK(counts.rows == 0 && out.size() == 0);
      DetectionCounts a{.rows = 1,
                        .weight_in = 2.0,
                        .weight_gap = 0.5,
                        .weight_masked = 0.25,
                        .weight_back = 0.125,
                        .photoelectrons = 3,
                        .weight_qe = 0.5};
      a.add(DetectionCounts{.rows = 2,
                            .weight_in = 1.0,
                            .weight_gap = 0.5,
                            .weight_masked = 0.0,
                            .weight_back = 0.25,
                            .photoelectrons = 4,
                            .weight_qe = 1.5});
      CHECK(a.rows == 3 && a.photoelectrons == 7);
      CHECK_NEAR(a.weight_in, 3.0, 0.0);
      CHECK_NEAR(a.weight_gap, 1.0, 0.0);
      CHECK_NEAR(a.weight_masked, 0.25, 0.0);
      CHECK_NEAR(a.weight_back, 0.375, 0.0);
      CHECK_NEAR(a.weight_qe, 2.0, 0.0);
      out.reserve(8);
      CHECK(out.size() == 0);
      out.pixel.push_back(0);
      out.time.push_back(0.0);
      out.photon.push_back(0);
      out.clear();
      CHECK(out.size() == 0);
    }

    // Filter angle reference (camera filter, angle to the camera axis). The pixel
    // normal is tilted 0.2 rad in x, the photon 0.3 rad in x: the angle to the pixel normal is
    // 0.1 rad, to the camera axis 0.3 rad. Filter 1 - theta (wavelength-independent), QE 1.
    {
      CameraModel m = camera_fixtures::hex7();
      set_flat_qe(m, 1.0);
      m.detection.filter =
          Table2D{.u = {0.0, 1.0}, .v = {300.0, 600.0}, .values = {1.0, 1.0, 0.0, 0.0}};
      for (std::size_t i = 0; i < m.pixels.size(); ++i) {
        m.pixels.nx[i] = std::sin(0.2);
        m.pixels.ny[i] = 0.0;
        m.pixels.nz[i] = std::cos(0.2);
      }
      m.validate();
      CHECK(m.detection.filter_angle == FilterAngle::pixel_normal);
      CHECK_NEAR(detection_probability(m, 0, 400.0, 0.1, 0.3), 0.9, 1e-12);
      m.detection.filter_angle = FilterAngle::camera_axis;
      CHECK_NEAR(detection_probability(m, 0, 400.0, 0.1, 0.3), 0.7, 1e-12);
      // The pixel-normal form cannot give the camera-axis filter its angle.
      CHECK(throws_with([&] { (void)detection_probability(m, 0, 400.0, 0.1); }, "camera-axis"));

      CHECK_NEAR(camera_filter_angle_axis(std::sin(0.3), 0.0, std::cos(0.3)), 0.3, 1e-12);
      CHECK_NEAR(camera_filter_angle_axis(0.0, 0.0, 1.0), 0.0, 0.0);
      CHECK_NEAR(camera_filter_angle_axis(0.6, 0.8, 0.0), std::numbers::pi / 2.0, 1e-12);

      // Photon path: detected with probability 1 for the pixel-normal angle (0.1 rad, filter 1)
      // and not at all for the camera-axis angle (0.3 rad, filter 0 beyond 0.2001 rad).
      m.detection.filter = Table2D{
          .u = {0.0, 0.2, 0.2001}, .v = {300.0, 600.0}, .values = {1.0, 1.0, 1.0, 1.0, 0.0, 0.0}};
      const auto lookup = disc_lookup(m, 0.024);
      const std::vector<TestPhoton> photon = {
          {0.0, 0.0, std::sin(0.3), 0.0, std::cos(0.3), 0.0, 1.0, 400.0}};
      m.detection.filter_angle = FilterAngle::pixel_normal;
      PhotoElectrons out;
      DetectionCounts counts;
      detect(m, lookup, make_chunk(0, photon), key, out, counts);
      CHECK(out.size() == 1);
      m.detection.filter_angle = FilterAngle::camera_axis;
      PhotoElectrons out2;
      DetectionCounts counts2;
      detect(m, lookup, make_chunk(0, photon), key, out2, counts2);
      CHECK(out2.size() == 0);
      CHECK_NEAR(counts2.weight_in, 1.0, 0.0);
      CHECK_NEAR(counts2.weight_back, 0.0, 0.0);
    }
    // Cover projection: max over the angle at each wavelength, linear in wavelength.
    // Rows (angle 0, 0.5, 1 rad) at 300 and 600 nm: 0.2 0.9 / 0.6 0.3 / 0.1 0.4.
    {
      const Table2D f{
          .u = {0.0, 0.5, 1.0}, .v = {300.0, 600.0}, .values = {0.2, 0.9, 0.6, 0.3, 0.1, 0.4}};
      const Curve cover = filter_cover(f);
      CHECK_NEAR(cover.at(300.0), 0.6, 1e-12);
      CHECK_NEAR(cover.at(600.0), 0.9, 1e-12);
      CHECK_NEAR(cover.at(450.0), 0.75, 1e-12);
      // QE * cover (table QE), then q / cover per photon: the product is QE * q.
      const double qe = 0.3;
      const double q = f.at(0.25, 450.0); // bilinear: (0.55 + 0.45) / 2 = 0.5
      CHECK_NEAR(q, 0.5, 1e-12);
      const double cov = cover.at(450.0);
      CHECK_NEAR(qe * cov * (q / cov), qe * q, 1e-15);
      CHECK_NEAR(qe * q, 0.15, 1e-12);
    }

    // The filter table is extended by its edge values.
    {
      CameraModel m = camera_fixtures::hex7();
      m.detection.filter =
          Table2D{.u = {0.0, 0.2}, .v = {300.0, 600.0}, .values = {0.9, 0.8, 0.5, 0.4}};
      m.validate();
      const double inside = detection_probability(m, 0, 400.0, 0.2);
      CHECK_NEAR(detection_probability(m, 0, 400.0, 0.5), inside, 1e-12);
      CHECK_NEAR(detection_probability(m, 0, 400.0, 0.0), 0.3 * (0.9 + (0.8 - 0.9) / 3.0), 1e-12);
    }

    // Constant camera transmission: multiplies the probability (applied by the camera only when
    // the efficiency status says pending or absent; the runner sets it to 1 when applied upstream).
    {
      CameraModel m = camera_fixtures::hex7();
      const double plain = detection_probability(m, 0, 400.0, 0.0);
      m.detection.camera_transmission = 0.5;
      CHECK_NEAR(detection_probability(m, 0, 400.0, 0.0), 0.5 * plain, 1e-12);
    }

    // Photon-sum weight (weight_qe, sim_telarray photons_atm_qe): QE x filter cover x collection
    // efficiency x camera transmission. It is angle-independent; the filter is clamped to its
    // range.
    {
      CameraModel m = camera_fixtures::hex7();
      set_flat_qe(m, 0.3);
      CHECK_NEAR(qe_weight(m, camera_filter_envelope(m), 400.0), 0.3, 1e-12);
      // Cover of rows (0.2 0.9 / 0.6 0.3 / 0.1 0.4) at 300 and 600 nm: 0.6 and 0.9; 0.75 at 450 nm.
      m.detection.filter = Table2D{
          .u = {0.0, 0.5, 1.0}, .v = {300.0, 600.0}, .values = {0.2, 0.9, 0.6, 0.3, 0.1, 0.4}};
      m.validate();
      const Curve env = camera_filter_envelope(m);
      CHECK_NEAR(qe_weight(m, env, 450.0), 0.3 * 0.75, 1e-12);
      // The QE is zero outside its range, whatever the cover.
      CHECK_NEAR(qe_weight(m, env, 700.0), 0.0, 0.0);
      // Filter table on 350 to 550 nm: cover 0.5 and 0.8 at its edges; outside it the edge value.
      m.detection.filter =
          Table2D{.u = {0.0, 1.0}, .v = {350.0, 550.0}, .values = {0.5, 0.8, 0.5, 0.8}};
      m.validate();
      const Curve edge = camera_filter_envelope(m);
      CHECK_NEAR(qe_weight(m, edge, 320.0), 0.3 * 0.5, 1e-12);
      CHECK_NEAR(qe_weight(m, edge, 580.0), 0.3 * 0.8, 1e-12);
      m.detection.collection_efficiency = 0.5;
      m.detection.camera_transmission = 0.8;
      CHECK_NEAR(qe_weight(m, edge, 580.0), 0.3 * 0.8 * 0.5 * 0.8, 1e-12);
      // detect sums w * qe_weight over all rows, whether or not the photon reaches a pixel.
      const auto lookup = disc_lookup(m, 0.024);
      PhotoElectrons out;
      DetectionCounts counts;
      detect(m, lookup,
             make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 400.0},
                            {0.1, 0.0, 0.0, 0.0, 1.0, 0.0, 3.0, 400.0}}),
             key, out, counts);
      CHECK_NEAR(counts.weight_qe, 5.0 * qe_weight(m, edge, 400.0), 1e-12);
    }

    // Efficiency bounds (stream envelope): QE and filter are applied divided by their bound at
    // the wavelength. A wavelength outside the bound throws; a probability above 1 is an error.
    {
      CameraModel m = camera_fixtures::hex7();
      m.detection.quantum_efficiency_bound = Curve{.x = {300.0, 600.0}, .y = {0.6, 0.6}};
      CHECK_NEAR(detection_probability(m, 0, 400.0, 0.0), 0.3 / 0.6, 1e-12);
      m.detection.quantum_efficiency_bound = Curve{.x = {300.0, 350.0}, .y = {0.6, 0.6}};
      CHECK(throws_with<std::out_of_range>([&] { (void)detection_probability(m, 0, 400.0, 0.0); }));

      CameraModel f = camera_fixtures::hex7();
      f.detection.filter =
          Table2D{.u = {0.0, 1.0}, .v = {300.0, 600.0}, .values = {0.9, 0.7, 0.8, 0.6}};
      f.validate();
      const double plain = detection_probability(f, 0, 400.0, 0.5);
      f.detection.filter_bound = Curve{.x = {300.0, 600.0}, .y = {0.5, 0.5}};
      CHECK_NEAR(detection_probability(f, 0, 400.0, 0.5), plain / 0.5, 1e-12);

      CameraModel above = camera_fixtures::hex7();
      set_flat_qe(above, 0.3);
      above.detection.quantum_efficiency_bound = Curve{.x = {300.0, 600.0}, .y = {0.2, 0.2}};
      const auto lookup = disc_lookup(above, 0.024);
      PhotoElectrons out;
      DetectionCounts counts;
      CHECK(throws_with<std::invalid_argument>([&] {
        detect(above, lookup, make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 400.0}}), key, out,
               counts);
      }));
    }

    // Integer bunch above 2048 photons: Binomial(w, p), not Poisson(w p). w = 5000, p = 0.4 has
    // mean 2000 and variance 1200 (Poisson: 2000).
    {
      CameraModel m = camera_fixtures::hex7();
      set_flat_qe(m, 0.4);
      const auto lookup = disc_lookup(m, 0.024);
      constexpr int events = 2000;
      double sum = 0.0;
      double square = 0.0;
      for (int e = 0; e < events; ++e) {
        PhotoElectrons out;
        DetectionCounts counts;
        const EventKey bunch_key{
            .seed = 21, .event = static_cast<std::uint32_t>(e), .telescope = 1, .reuse = 0};
        detect(m, lookup, make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 5000.0, 400.0}}), bunch_key,
               out, counts);
        const auto n = static_cast<double>(out.size());
        sum += n;
        square += n * n;
      }
      const double mean = sum / events;
      const double variance = (square - events * mean * mean) / (events - 1);
      CHECK_NEAR(mean, 2000.0, 4.0 * std::sqrt(1200.0 / events) + 1.0);
      CHECK(variance > 1000.0 && variance < 1400.0);
      // Direct checks of the sampler: p = 0 and p = 1, and the inversion at the median.
      CHECK(detail::binomial_inversion(5000, 0.0, 0.5) == 0);
      CHECK(detail::binomial_inversion(5000, 1.0, 0.5) == 5000);
      CHECK(std::abs(static_cast<double>(detail::binomial_inversion(5000, 0.4, 0.5)) - 2000.0) <=
            1.0);
    }

    // weight_qe is corrected for the efficiency-bound thinning: a stream thinned by the bound
    // gives the same photon sum as the unthinned stream.
    {
      CameraModel m = camera_fixtures::hex7();
      const auto lookup = disc_lookup(m, 0.024);
      const auto weight_qe = [&](const CameraModel &model, double w) {
        PhotoElectrons out;
        DetectionCounts counts;
        detect(model, lookup, make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, w, 400.0}}), key, out,
               counts);
        return counts.weight_qe;
      };
      const double plain = weight_qe(m, 4.0);
      CHECK_NEAR(plain, 4.0 * 0.3, 1e-12);
      CameraModel bounded = m;
      bounded.detection.quantum_efficiency_bound = Curve{.x = {300.0, 600.0}, .y = {0.5, 0.5}};
      CHECK_NEAR(weight_qe(bounded, 4.0), plain / 0.5, 1e-12);
      bounded.detection.filter =
          Table2D{.u = {0.0, 1.0}, .v = {300.0, 600.0}, .values = {1.0, 1.0, 1.0, 1.0}};
      bounded.detection.filter_bound = Curve{.x = {300.0, 600.0}, .y = {0.9, 0.9}};
      CHECK_NEAR(weight_qe(bounded, 4.0), plain / 0.5 / 0.9, 1e-12);
    }

    // Camera-axis filter angle: atan2(sqrt(cx^2 + cy^2), |cz|), the same for cz < 0 (dual mirror in
    // the T frame).
    CHECK_NEAR(camera_filter_angle_axis(std::sin(0.3), 0.0, -std::cos(0.3)), 0.3, 1e-12);
    CHECK_NEAR(camera_filter_angle_axis(0.0, 0.0, -1.0), 0.0, 0.0);
    CHECK_NEAR(camera_filter_angle_axis(0.6, 0.8, -0.0), std::numbers::pi / 2.0, 1e-12);

    // Sign rule: a dual mirror in the T frame needs cz < 0, the sim_telarray orientation and the
    // single mirror need cz > 0. The wrong sign is an error before any output is written.
    {
      CameraModel dual_t = camera_fixtures::hex7();
      set_flat_qe(dual_t, 1.0);
      dual_t.pixel_frame = PixelFrame::T;
      dual_t.mirror_class = 2;
      std::fill(dual_t.pixels.nz.begin(), dual_t.pixels.nz.end(), -1.0);
      dual_t.validate();
      const auto lookup = disc_lookup(dual_t, 0.024);
      PhotoElectrons out;
      DetectionCounts counts;
      CHECK(throws_with<std::invalid_argument>([&] {
        detect(dual_t, lookup, make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 400.0}}), key,
               out, counts);
      }));
      CHECK(out.size() == 0);
      CHECK(counts.rows == 0);
      CHECK(throws_with<std::invalid_argument>([&] {
        check_photons(make_chunk(0, {{0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 2.0, 400.0}}), true);
      }));
      CHECK(!throws_with<std::invalid_argument>([&] {
        check_photons(make_chunk(0, {{0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 2.0, 400.0}}), true);
      }));
      CHECK(throws_with<std::invalid_argument>([&] {
        check_photons(make_chunk(0, {{0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 2.0, 400.0}}), false);
      }));
    }

    // Dual mirror in the T frame with natural photons (cz < 0) detects the same photons as the
    // sim_telarray orientation with the photons flipped (cz > 0): same pixels, photoelectrons,
    // times and counts. The camera has a non-zero pixel rotation, tilted and raised pixels and a
    // camera-axis filter (which uses |cz|).
    {
      CameraModel sim = camera_fixtures::hex7();
      sim.pixel_rotation = 0.3;
      for (std::size_t i = 0; i < sim.pixels.size(); ++i) {
        const double a = 0.15 * std::sin(1.0 + 2.0 * static_cast<double>(i));
        const double b = 0.1 * std::cos(0.5 + 3.0 * static_cast<double>(i));
        sim.pixels.nx[i] = a;
        sim.pixels.ny[i] = b;
        sim.pixels.nz[i] = std::sqrt(1.0 - a * a - b * b);
        sim.pixels.z[i] = 0.002 * static_cast<double>(i);
      }
      set_flat_qe(sim, 0.8);
      sim.detection.filter_angle = FilterAngle::camera_axis;
      sim.detection.filter =
          Table2D{.u = {0.0, 1.6}, .v = {300.0, 600.0}, .values = {0.9, 0.7, 0.8, 0.6}};
      sim.validate();

      // The T-frame model: the 180 deg rotation about x of the sim_telarray model (y, z, ny, nz and
      // the pixel rotation change sign; nx and the pixel x are kept).
      CameraModel dual = sim;
      dual.pixel_frame = PixelFrame::T;
      dual.mirror_class = 2;
      dual.pixel_rotation = -sim.pixel_rotation;
      for (std::size_t i = 0; i < sim.pixels.size(); ++i) {
        dual.pixels.y[i] = -sim.pixels.y[i];
        dual.pixels.z[i] = -sim.pixels.z[i];
        dual.pixels.ny[i] = -sim.pixels.ny[i];
        dual.pixels.nz[i] = -sim.pixels.nz[i];
      }
      dual.validate();

      // Photons: (x, y, z) start point and direction in the sim_telarray orientation, cz > 0. The
      // T-frame photons are the same photons rotated by 180 deg about x.
      std::uint64_t state = 987654321ULL;
      const auto uniform = [&state]() {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) * (1.0 / 9007199254740992.0);
      };
      const std::size_t n_photons = 600;
      PhotonChunk sim_chunk;
      PhotonChunk dual_chunk;
      sim_chunk.frame = dual_chunk.frame = Frame::camera;
      const std::uint32_t mask =
          obdeect::stream::required_columns | obdeect::stream::column_bit(Column::wavelength) |
          obdeect::stream::column_bit(Column::cz) | obdeect::stream::column_bit(Column::z);
      sim_chunk.resize(n_photons, mask);
      dual_chunk.resize(n_photons, mask);
      for (std::size_t i = 0; i < n_photons; ++i) {
        const double x = 0.12 * (uniform() - 0.5);
        const double y = 0.12 * (uniform() - 0.5);
        const double z = 0.03 * uniform();
        const double cx = 0.5 * (uniform() - 0.5);
        const double cy = 0.5 * (uniform() - 0.5);
        const double cz = std::sqrt(1.0 - cx * cx - cy * cy);
        const double t = 2.0 * uniform();
        const double w = 0.5 + uniform();
        const double wavelength = 300.0 + 300.0 * uniform();
        sim_chunk[Column::x][i] = static_cast<float>(x);
        sim_chunk[Column::y][i] = static_cast<float>(y);
        sim_chunk[Column::z][i] = static_cast<float>(z);
        sim_chunk[Column::cx][i] = static_cast<float>(cx);
        sim_chunk[Column::cy][i] = static_cast<float>(cy);
        sim_chunk[Column::cz][i] = static_cast<float>(cz);
        sim_chunk[Column::t][i] = static_cast<float>(t);
        sim_chunk[Column::w][i] = static_cast<float>(w);
        sim_chunk[Column::wavelength][i] = static_cast<float>(wavelength);
        dual_chunk[Column::x][i] = sim_chunk[Column::x][i];
        dual_chunk[Column::y][i] = static_cast<float>(-y);
        dual_chunk[Column::z][i] = static_cast<float>(-z);
        dual_chunk[Column::cx][i] = sim_chunk[Column::cx][i];
        dual_chunk[Column::cy][i] = static_cast<float>(-cy);
        dual_chunk[Column::cz][i] = static_cast<float>(-cz);
        dual_chunk[Column::t][i] = sim_chunk[Column::t][i];
        dual_chunk[Column::w][i] = sim_chunk[Column::w][i];
        dual_chunk[Column::wavelength][i] = sim_chunk[Column::wavelength][i];
      }
      sim_chunk.first_index = dual_chunk.first_index = 0;

      const PixelIndex sim_index(sim);
      const PixelIndex dual_index(dual);
      PhotoElectrons sim_out;
      PhotoElectrons dual_out;
      DetectionCounts sim_counts;
      DetectionCounts dual_counts;
      detect(sim, camera_filter_envelope(sim), locate_with(sim_index), sim_chunk, key, sim_out,
             sim_counts);
      detect(dual, camera_filter_envelope(dual), locate_with(dual_index), dual_chunk, key, dual_out,
             dual_counts);
      CHECK(sim_out.size() > 0);
      CHECK(sim_out.size() == dual_out.size());
      if (sim_out.size() == dual_out.size()) {
        for (std::size_t i = 0; i < sim_out.size(); ++i) {
          CHECK(sim_out.pixel[i] == dual_out.pixel[i]);
          CHECK(sim_out.photon[i] == dual_out.photon[i]);
          CHECK(sim_out.time[i] == dual_out.time[i]);
        }
      }
      CHECK(sim_counts.rows == dual_counts.rows);
      CHECK(sim_counts.weight_in == dual_counts.weight_in);
      CHECK(sim_counts.weight_gap == dual_counts.weight_gap);
      CHECK(sim_counts.weight_back == dual_counts.weight_back);
      CHECK(sim_counts.weight_qe == dual_counts.weight_qe);
      CHECK(sim_counts.photoelectrons == dual_counts.photoelectrons);

      // The same photons with the wrong sign for the T frame are rejected, not lost silently.
      PhotoElectrons wrong_out;
      DetectionCounts wrong_counts;
      CHECK(throws_with<std::invalid_argument>([&] {
        detect(dual, camera_filter_envelope(dual), locate_with(dual_index), sim_chunk, key,
               wrong_out, wrong_counts);
      }));
    }
  });
}
