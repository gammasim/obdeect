#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/electronics.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/camera/realize.hpp"
#include "obdeect/camera/telescope.hpp"
#include "obdeect/camera/variations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

using namespace obdeect::camera;

namespace {

// Synthetic camera with n pixels on a grid (labelled test fixture).
CameraModel grid_camera(std::size_t n) {
  CameraModel m = camera_fixtures::hex7();
  m.pixels = Pixels{};
  for (std::size_t i = 0; i < n; ++i) {
    camera_fixtures::add_pixel(m, 0.001 * static_cast<double>(i % 50),
                               0.001 * static_cast<double>(i / 50));
  }
  TriggerGroup all;
  for (std::uint32_t i = 0; i < n; ++i) {
    all.pixels.push_back(i);
    all.required.push_back(0);
  }
  all.multiplicity = 2;
  m.trigger.groups = {all};
  m.trigger.time_over_threshold = 1.5;
  m.trigger.gate_length = 2.0;
  return m;
}

// Every run-level and event-level setting active at a modest size.
Variations all_active() {
  Variations v;
  v.qe_relative_sigma = 0.03;
  v.gain_relative_sigma = 0.02;
  v.voltage_relative_sigma = 0.03;
  v.sensitivity_relative_sigma = {0.02, 0.02};
  v.pedestal_sigma = {0.75, 0.75};
  v.pedestal_calibration_sigma = {0.8, 1.1};
  v.discriminator_threshold_sigma = 0.5;
  v.discriminator_gate_length_sigma = 0.1;
  v.discriminator_time_over_threshold_sigma = 0.1;
  v.transit_time_sigma = 0.2;
  v.pedestal_event_sigma = {1.0, 1.0};
  v.voltage = VoltageRelation{.transit_time = 20.0,
                              .transit_time_first_dynode = 9.7,
                              .first_dynode_fraction = 0.27,
                              .gain_index = 4.0};
  return v;
}

std::vector<double> column(const CameraModel &m, const char *name) {
  if (std::string(name) == "qe") {
    return m.pixels.qe_scale;
  }
  if (std::string(name) == "gain") {
    return m.pixels.gain_scale;
  }
  if (std::string(name) == "time") {
    return m.pixels.time_offset;
  }
  if (std::string(name) == "nsb") {
    return m.pixels.nsb_rate;
  }
  throw std::invalid_argument("unknown column");
}

struct Moments {
  double mean;
  double sd;
  double n;
};

Moments moments(const std::vector<double> &x) {
  double s = 0.0;
  for (const double v : x) {
    s += v;
  }
  const double mean = s / static_cast<double>(x.size());
  double ss = 0.0;
  for (const double v : x) {
    ss += (v - mean) * (v - mean);
  }
  return {mean, std::sqrt(ss / static_cast<double>(x.size() - 1)), static_cast<double>(x.size())};
}

double std_normal_cdf(double x) { return 0.5 * std::erfc(-x / std::sqrt(2.0)); }
double std_normal_pdf(double x) {
  return std::exp(-0.5 * x * x) / std::sqrt(2.0 * 3.14159265358979323846);
}

// Standard deviation of the sample mean / sample sd of n Gaussian values, 5-sigma tolerance.
bool within5(double value, double expected, double sigma_of_value, double n) {
  return std::abs(value - expected) <= 5.0 * sigma_of_value / std::sqrt(n);
}

} // namespace

int main() {
  return run_checks([] {
    const std::uint64_t seed = 20261129;

    // Calibration uncertainty changes the run-fixed estimate and digital pedestal, but
    // leaves raw ADC samples untouched.
    {
      CameraModel nominal = grid_camera(1);
      nominal.electronics.gains[0].pedestal = 12.0;
      nominal.variations.pedestal_calibration_sigma = {2.0, 0.0};
      const auto realized = realize_run(nominal, seed, 4, 2);
      CHECK(realized.pixels.pedestal_calibration_offset.size() == 2);
      CHECK(realized.pixels.pedestal_calibration_offset[0][0] != 0.0);
      CHECK(realize_run(nominal, seed, 4, 2).pixels.pedestal_calibration_offset ==
            realized.pixels.pedestal_calibration_offset);
      PixelPulses pulses;
      pulses.offsets = {0, 0};
      pulses.signal_spe_mean = 1.0;
      std::vector<double> p0, p1;
      digital_pedestal(nominal, pulses, p0);
      digital_pedestal(realized, pulses, p1);
      CHECK(p1[0] == 12.0 + realized.pixels.pedestal_calibration_offset[0][0]);
      std::vector<std::uint16_t> raw0, raw1;
      const EventKey key{seed, 9, 2, 0};
      digitize_samples(nominal, pulses, 0, 0, nominal.electronics.n_samples, key, raw0);
      digitize_samples(realized, pulses, 0, 0, realized.electronics.n_samples, key, raw1);
      CHECK(raw0 == raw1);
    }

    // Layout QE (camera config relative QE) is divided out of the gain when
    // flatfielded: a pixel with QE 0.956 gets gain 1/0.956 with no variations,
    // and the NSB rate and photon detection keep the layout factor once.
    {
      CameraModel nominal = grid_camera(4);
      nominal.pixels.qe_scale[1] = 0.956;
      nominal.pixels.nsb_rate[1] = 0.5;
      const CameraModel r = realize_run(nominal, seed, 3, 2);
      CHECK_NEAR(r.pixels.gain_scale[0], 1.0, 1e-12);
      CHECK_NEAR(r.pixels.gain_scale[1], 1.0 / 0.956, 1e-12);
      CHECK_NEAR(r.pixels.qe_scale[1], 0.956, 1e-12);
      CHECK_NEAR(pixel_nsb_rate(r, 1), pixel_nsb_rate(nominal, 1), 1e-12);
      // Flatfielding off: the layout factor is not divided out.
      CameraModel off = nominal;
      off.variations.flatfielding = false;
      CHECK_NEAR(realize_run(off, seed, 3, 2).pixels.gain_scale[1], 1.0, 1e-12);
    }

    // Zero variations: the realized model equals the nominal one, column by column.
    {
      const CameraModel nominal = grid_camera(50);
      const CameraModel r = realize_run(nominal, seed, 3, 2);
      CHECK(column(r, "qe") == column(nominal, "qe"));
      CHECK(column(r, "gain") == column(nominal, "gain"));
      CHECK(column(r, "time") == column(nominal, "time"));
      CHECK(column(r, "nsb") == column(nominal, "nsb"));
      CHECK(r.pixels.pedestal_offset.empty());
      CHECK(r.pixels.pedestal_calibration_offset.empty());
      CHECK(r.pixels.sensitivity.empty());
      CHECK(r.trigger.pixel_threshold_offset.empty());
      CHECK(r.trigger.pixel_gate_length.empty());
      CHECK(r.trigger.pixel_time_over_threshold.empty());
      CHECK(!r.variations.run_level_active());
    }

    // Deterministic: the same key gives the same realization.
    {
      CameraModel nominal = grid_camera(200);
      nominal.variations = all_active();
      const CameraModel a = realize_run(nominal, seed, 7, 1);
      const CameraModel b = realize_run(nominal, seed, 7, 1);
      CHECK(column(a, "qe") == column(b, "qe"));
      CHECK(column(a, "gain") == column(b, "gain"));
      CHECK(column(a, "time") == column(b, "time"));
      CHECK(a.pixels.pedestal_offset[0] == b.pixels.pedestal_offset[0]);
      CHECK(a.pixels.pedestal_calibration_offset[0] == b.pixels.pedestal_calibration_offset[0]);
      CHECK(a.trigger.pixel_gate_length == b.trigger.pixel_gate_length);
    }

    // Different run or telescope: different draws; the seed too.
    {
      CameraModel nominal = grid_camera(200);
      nominal.variations = all_active();
      const CameraModel base = realize_run(nominal, seed, 7, 1);
      CHECK(column(realize_run(nominal, seed, 8, 1), "qe") != column(base, "qe"));
      CHECK(column(realize_run(nominal, seed, 7, 2), "qe") != column(base, "qe"));
      CHECK(column(realize_run(nominal, seed + 1, 7, 1), "qe") != column(base, "qe"));
      CHECK(realize_run(nominal, seed, 7, 1).pixels.pedestal_offset[0] !=
            realize_run(nominal, seed, 8, 1).pixels.pedestal_offset[0]);
    }

    // Statistics over 2000 pixels, 5 standard errors. Truncation is negligible for these sigmas.
    {
      const std::size_t n = 2000;
      CameraModel nominal = grid_camera(n);

      nominal.variations = Variations{};
      nominal.variations.qe_relative_sigma = 0.03;
      const Moments qe = moments(realize_run(nominal, seed, 1, 0).pixels.qe_scale);
      CHECK(within5(qe.mean, 1.0, 0.03, qe.n));
      // Standard error of the sample sd of a Gaussian is sigma / sqrt(2 (n - 1)).
      CHECK(std::abs(qe.sd - 0.03) <= 5.0 * 0.03 / std::sqrt(2.0 * qe.n));

      nominal.variations = Variations{};
      nominal.variations.gain_relative_sigma = 0.02;
      const Moments g = moments(realize_run(nominal, seed, 1, 0).pixels.gain_scale);
      CHECK(within5(g.mean, 1.0, 0.02, g.n));
      CHECK(std::abs(g.sd - 0.02) <= 5.0 * 0.02 / std::sqrt(2.0 * g.n));

      nominal.variations = Variations{};
      nominal.variations.pedestal_sigma = {0.75, 0.75};
      const Moments p = moments(realize_run(nominal, seed, 1, 0).pixels.pedestal_offset[0]);
      CHECK(within5(p.mean, 0.0, 0.75, p.n));
      CHECK(std::abs(p.sd - 0.75) <= 5.0 * 0.75 / std::sqrt(2.0 * p.n));
    }

    // Truncation: values are redrawn until positive (rejection), not clipped.
    // For X ~ N(1, 1.5) restricted to X > 0 the mean is 1 + sigma lambda and the variance
    // sigma^2 (1 + alpha lambda - lambda^2), alpha = -mu/sigma, lambda = phi(alpha)/(1 -
    // Phi(alpha)). Clipping at zero would give E[max(X, 0)] = 1.227 instead, far outside the
    // tolerance.
    {
      const double mu = 1.0;
      const double sigma = 1.5;
      const double alpha = (0.0 - mu) / sigma;
      const double lambda = std_normal_pdf(alpha) / (1.0 - std_normal_cdf(alpha));
      const double mean_expected = mu + sigma * lambda;
      const double sd_expected = sigma * std::sqrt(1.0 + alpha * lambda - lambda * lambda);

      CameraModel nominal = grid_camera(2000);
      nominal.variations = Variations{};
      nominal.variations.qe_relative_sigma = sigma;
      const std::vector<double> q = realize_run(nominal, seed, 4, 0).pixels.qe_scale;
      CHECK(*std::min_element(q.begin(), q.end()) > 0.0);
      const Moments mq = moments(q);
      CHECK(within5(mq.mean, mean_expected, sd_expected, mq.n));
      CHECK(std::abs(mq.mean - 1.227) > 5.0 * sd_expected / std::sqrt(mq.n));
    }

    // Idempotence: realizing a realized model changes nothing; event-level settings are kept.
    {
      CameraModel nominal = grid_camera(300);
      nominal.variations = all_active();
      const CameraModel once = realize_run(nominal, seed, 9, 5);
      const CameraModel twice = realize_run(once, seed, 9, 5);
      CHECK(column(twice, "qe") == column(once, "qe"));
      CHECK(column(twice, "gain") == column(once, "gain"));
      CHECK(column(twice, "time") == column(once, "time"));
      CHECK(column(twice, "nsb") == column(once, "nsb"));
      CHECK(twice.pixels.pedestal_offset[1] == once.pixels.pedestal_offset[1]);
      CHECK(twice.trigger.pixel_gate_length == once.trigger.pixel_gate_length);
      CHECK(!once.variations.run_level_active());
      CHECK(once.variations.transit_time_sigma == 0.2);
      CHECK(once.variations.pedestal_event_sigma == std::vector<double>({1.0, 1.0}));
    }

    // Gain follows the QE when flatfielded: gain_scale * qe_scale is
    // then the gain draw alone, while the QE still changes the photon detection probability.
    {
      CameraModel nominal = grid_camera(100);
      nominal.variations = Variations{};
      nominal.variations.qe_relative_sigma = 0.05;
      nominal.variations.gain_relative_sigma = 0.02;
      nominal.variations.flatfielding = true;
      CameraModel r = realize_run(nominal, seed, 2, 0);
      nominal.variations.flatfielding = false;
      const CameraModel u = realize_run(nominal, seed, 2, 0);
      // Both realizations share the draws; the nominal QE is 1, so qe_scale is the QE draw.
      for (std::size_t p = 0; p < 100; ++p) {
        CHECK_NEAR(r.pixels.gain_scale[p] * r.pixels.qe_scale[p], u.pixels.gain_scale[p], 1e-12);
      }
    }

    // Shared low-gain sensitivity: both gains use the draw of
    // gain 0, which is the same draw the separate model makes for gain 0.
    {
      const std::size_t n = 500;
      CameraModel nominal = grid_camera(n);
      nominal.variations = Variations{};
      nominal.variations.sensitivity_relative_sigma = {0.02, 0.02};
      nominal.variations.sensitivity_shared_between_gains = true;
      const CameraModel shared = realize_run(nominal, seed, 12, 0);
      nominal.variations.sensitivity_shared_between_gains = false;
      const CameraModel separate = realize_run(nominal, seed, 12, 0);
      CHECK(shared.pixels.sensitivity.size() == 2);
      CHECK(separate.pixels.sensitivity.size() == 2);
      for (std::size_t p = 0; p < n; ++p) {
        CHECK(shared.pixels.sensitivity[1][p] == shared.pixels.sensitivity[0][p]);
        CHECK(shared.pixels.sensitivity[0][p] == separate.pixels.sensitivity[0][p]);
      }
      CHECK(separate.pixels.sensitivity[1] != separate.pixels.sensitivity[0]);
      for (std::size_t p = 0; p < n; ++p) {
        for (std::size_t k = 0; k < 2; ++k) {
          CHECK_NEAR(separate.pixels.gain_scale[p] * separate.pixels.sensitivity[k][p] *
                         separate.pixels.readout_gain_correction[k][p],
                     1.0, 1e-12);
        }
      }
      const Moments sh = moments(shared.pixels.sensitivity[0]);
      CHECK(within5(sh.mean, 1.0, 0.02, sh.n));
      CHECK(std::abs(sh.sd - 0.02) <= 5.0 * 0.02 / std::sqrt(2.0 * sh.n));
      CHECK(!shared.variations.sensitivity_shared_between_gains);
    }

    // Transit-time error and electronic compensation. The draws are the
    // run-level Philox draws of parameters 6 (error) and 7 (compensation error) of the pixel.
    {
      const std::size_t n = 2000;
      const realize_detail::Draws d(
          EventKey{.seed = seed, .event = 13, .telescope = 2, .reuse = 0});
      CameraModel nominal = grid_camera(n);
      nominal.variations = Variations{};
      nominal.variations.transit_time_error = 0.5;
      const CameraModel err = realize_run(nominal, seed, 13, 2);
      for (std::size_t p = 0; p < n; ++p) {
        CHECK_NEAR(err.pixels.time_offset[p], 0.5 * d.normal(static_cast<std::uint32_t>(p), 6),
                   1e-12);
      }
      const Moments t = moments(err.pixels.time_offset);
      CHECK(within5(t.mean, 0.0, 0.5, t.n));
      CHECK(std::abs(t.sd - 0.5) <= 5.0 * 0.5 / std::sqrt(2.0 * t.n));
      CHECK(err.variations.transit_time_error == 0.0);

      // Compensation in 1 ns steps: the rounded delay is removed, the residual remains.
      nominal.variations.transit_time_compensate_step = 1.0;
      const CameraModel comp = realize_run(nominal, seed, 13, 2);
      for (std::size_t p = 0; p < n; ++p) {
        const double e = 0.5 * d.normal(static_cast<std::uint32_t>(p), 6);
        CHECK_NEAR(comp.pixels.time_offset[p], e - std::floor(e + 0.5), 1e-12);
        CHECK(std::abs(comp.pixels.time_offset[p]) <= 0.5 + 1e-12);
      }

      // Compensation with an evaluation error: the rounding uses delay + error (parameter 7).
      nominal.variations.transit_time_compensate_error = 0.2;
      const CameraModel comp_err = realize_run(nominal, seed, 13, 2);
      for (std::size_t p = 0; p < n; ++p) {
        const auto pixel = static_cast<std::uint32_t>(p);
        const double e = 0.5 * d.normal(pixel, 6);
        const double c = 0.2 * d.normal(pixel, 7);
        CHECK_NEAR(comp_err.pixels.time_offset[p], e - std::floor(e + c + 0.5), 1e-12);
      }
      // Without any delay the compensation leaves zero offsets.
      CameraModel no_error = grid_camera(4);
      no_error.variations.transit_time_compensate_step = 1.0;
      no_error.variations.transit_time_error = 0.0;
      CHECK(realize_run(no_error, seed, 13, 2).pixels.time_offset == std::vector<double>(4, 0.0));
    }

    // Discriminator output amplitude: integer percent per pixel, realized as
    // output_amplitude x percent / 100 for majority triggers only.
    {
      const std::size_t n = 2000;
      const realize_detail::Draws d(
          EventKey{.seed = seed, .event = 14, .telescope = 1, .reuse = 0});
      CameraModel nominal = grid_camera(n);
      nominal.trigger.kind = TriggerKind::majority;
      nominal.trigger.output_amplitude = 42.0;
      nominal.variations = Variations{};
      nominal.variations.discriminator_output_var_percent = 10.0;
      const CameraModel r = realize_run(nominal, seed, 14, 1);
      CHECK(r.trigger.pixel_output_amplitude.size() == n);
      std::vector<double> percent;
      for (std::size_t p = 0; p < n; ++p) {
        const double value = r.trigger.pixel_output_amplitude[p] * 100.0 / 42.0;
        percent.push_back(value);
        CHECK(std::abs(value - std::round(value)) < 1e-9);
        CHECK_NEAR(value,
                   std::trunc(100.0 + 10.0 * d.normal(static_cast<std::uint32_t>(p), 24) + 0.5),
                   1e-9);
      }
      const Moments pc = moments(percent);
      CHECK(within5(pc.mean, 100.0, 10.0, pc.n));
      CHECK(std::abs(pc.sd - 10.0) <= 5.0 * 10.0 / std::sqrt(2.0 * pc.n) + 0.05);
      CHECK(!r.variations.discriminator_output_var_percent);

      // Analog sums have no discriminator output: nothing is realized.
      CameraModel analog = grid_camera(8);
      analog.variations.discriminator_output_var_percent = 10.0;
      CHECK(realize_run(analog, seed, 14, 1).trigger.pixel_output_amplitude.empty());
    }

    // DC current limit: current = rate x gain x pm_gain x e x spe_norm.
    // With rate 0.5 GHz, pm_gain 1e4 and e = 1.609e-19 C, a unit gain pixel carries
    // 0.5e9 x 1e4 x 1.609e-19 x 1e6 uA x spe_norm = 0.8045 uA x spe_norm x (rate / 0.5 GHz).
    {
      CameraModel m = grid_camera(4);
      m.pixels.nsb_rate = {0.5, 0.1, 0.1, 0.1};
      m.pixels.gain_scale = {1.0, 1.0, 6.0, 1.0};
      m.pixels.enabled = {1, 1, 1, 0};
      m.electronics.pixel_current = PixelCurrentLimit{.active = true,
                                                      .limit_ua = 0.8,
                                                      .pm_gain = 1.0e4,
                                                      .spe_norm = 1.0,
                                                      .elementary_charge_c = 1.609e-19};
      const CameraModel r = realize_run(m, seed, 15, 0);
      // Pixel 0: 0.8045 uA >= 0.8 (off). Pixel 1: 0.161 uA. Pixel 2: 0.9654 uA >= 0.8 (off).
      // Pixel 3 is off.
      CHECK(r.trigger.pixel_trigger_disabled == std::vector<std::uint8_t>({1, 0, 1, 1}));
      m.trigger.pixel_trigger_disabled = {0, 1, 0, 0};
      CHECK(realize_run(m, seed, 15, 0).trigger.pixel_trigger_disabled ==
            std::vector<std::uint8_t>({1, 1, 1, 1}));
      m.trigger.pixel_trigger_disabled.clear();
      // Above the pixel-0 current, pixel 0 stays enabled.
      m.electronics.pixel_current.limit_ua = 0.81;
      CHECK(realize_run(m, seed, 15, 0).trigger.pixel_trigger_disabled ==
            std::vector<std::uint8_t>({0, 0, 1, 1}));
      // spe_norm = 0.5 halves the currents to 0.4023 uA (pixel 0) and 0.4827 uA (pixel 2), both
      // below the limit; pixel 3 is off.
      m.electronics.pixel_current.limit_ua = 0.8;
      m.electronics.pixel_current.spe_norm = 0.5;
      CHECK(realize_run(m, seed, 15, 0).trigger.pixel_trigger_disabled ==
            std::vector<std::uint8_t>({0, 0, 0, 1}));
      // Inactive: no flags.
      m.electronics.pixel_current.active = false;
      CHECK(realize_run(m, seed, 15, 0).trigger.pixel_trigger_disabled.empty());
      // Idempotence keeps the flags of the realized model.
      m.electronics.pixel_current.active = true;
      m.electronics.pixel_current.spe_norm = 1.0;
      const CameraModel once = realize_run(m, seed, 15, 0);
      CHECK(realize_run(once, seed, 15, 0).trigger.pixel_trigger_disabled ==
            once.trigger.pixel_trigger_disabled);
    }

    // Run-level settings and the realized model: no further change on a second realization.
    {
      CameraModel nominal = grid_camera(300);
      nominal.variations = all_active();
      nominal.variations.transit_time_error = 0.5;
      nominal.variations.transit_time_compensate_step = 1.0;
      nominal.variations.transit_time_compensate_error = 0.1;
      nominal.variations.discriminator_output_var_percent = 5.0;
      nominal.variations.sensitivity_shared_between_gains = true;
      nominal.variations.sensitivity_relative_sigma = {0.02, 0.02};
      nominal.trigger.kind = TriggerKind::majority;
      nominal.trigger.output_amplitude = 42.0;
      const CameraModel once = realize_run(nominal, seed, 16, 3);
      const CameraModel twice = realize_run(once, seed, 16, 3);
      CHECK(twice.pixels.time_offset == once.pixels.time_offset);
      CHECK(twice.trigger.pixel_output_amplitude == once.trigger.pixel_output_amplitude);
      CHECK(!once.variations.run_level_active());
    }

    // Validation of the new settings.
    CHECK(throws_with(
        [] {
          CameraModel m = grid_camera(4);
          m.variations.sensitivity_relative_sigma = {0.02, 0.03};
          m.variations.sensitivity_shared_between_gains = true;
          m.validate();
        },
        "sensitivity_shared_between_gains"));
    CHECK(throws_with(
        [] {
          CameraModel m = grid_camera(4);
          m.variations.transit_time_error = -1.0;
          m.validate();
        },
        "transit_time_error"));
    CHECK(throws_with(
        [] {
          CameraModel m = grid_camera(4);
          m.electronics.pixel_current = PixelCurrentLimit{.active = true,
                                                          .limit_ua = 0.0,
                                                          .pm_gain = 1.0e4,
                                                          .spe_norm = 1.0,
                                                          .elementary_charge_c = 1.609e-19};
          m.validate();
        },
        "pixel_current"));
    CHECK(throws_with(
        [] {
          CameraModel m = grid_camera(4);
          m.electronics.trigger_path_offset = -3.0;
          m.trigger.kind = TriggerKind::digital_sum;
          m.trigger.time_step = 1.0;
          m.validate();
        },
        "digital sums"));

    // Validation of the section.
    CHECK(throws_with(
        [] {
          CameraModel m = grid_camera(4);
          m.variations.qe_relative_sigma = -0.1;
          m.validate();
        },
        "qe_relative_sigma"));
    CHECK(throws_with(
        [] {
          CameraModel m = grid_camera(4);
          m.variations.sensitivity_relative_sigma = {0.1};
          m.validate();
        },
        "one value per gain"));
    CHECK(throws_with(
        [] {
          CameraModel m = grid_camera(4);
          m.variations.voltage.first_dynode_fraction = 1.0;
          m.validate();
        },
        "first_dynode_fraction"));
    CHECK(throws_with(
        [] {
          CameraModel m = grid_camera(4);
          m.pixels.sensitivity = {std::vector<double>(2, 1.0), std::vector<double>(4, 1.0)};
          m.validate();
        },
        "pixels.sensitivity needs one value per pixel"));

    // AC coupling: subtracting the expected NSB baseline. The difference between DC and AC
    // digitization equals rate x integral(readout pulse) x amplitude per sample.
    {
      CameraModel m = grid_camera(2000);
      camera_fixtures::set_common(m); // fresh electronics and pulses
      m.pixels = Pixels{};
      // The NSB rate is chosen so that the expected shift is exactly 5 counts per sample. Then
      // round(x) - round(x - 5) is exactly 5 for every sample, with no rounding bias.
      const double area = pulse_area(m.electronics.gains[0].pulse_shape);
      const double rate = 5.0 / (100.0 * area);
      for (std::size_t i = 0; i < 2000; ++i) {
        camera_fixtures::add_pixel(m, 0.001 * static_cast<double>(i % 50),
                                   0.001 * static_cast<double>(i / 50));
        m.pixels.nsb_rate.back() = rate;
      }
      m.electronics.gains[0].amplitude = 100.0;
      m.electronics.gains[0].pedestal = 400.0;
      m.electronics.gains[0].max_signal = 65535.0;
      const SpeSampler spe(m.spe.amplitude_pdf);
      PixelPulses pulses;
      build_pulses(m, spe, nullptr, nullptr, 0,
                   EventKey{.seed = seed, .event = 1, .telescope = 0, .reuse = 0}, true, 0.0,
                   pulses);
      CHECK(pulses.nsb_included);

      std::vector<std::uint16_t> dc;
      std::vector<std::uint16_t> ac;
      digitize_samples(m, pulses, 0, 0, m.electronics.n_samples,
                       EventKey{.seed = seed, .event = 1, .telescope = 0, .reuse = 0}, dc);
      m.electronics.fadc_ac_coupled = true;
      digitize_samples(m, pulses, 0, 0, m.electronics.n_samples,
                       EventKey{.seed = seed, .event = 1, .telescope = 0, .reuse = 0}, ac);
      double diff = 0.0;
      for (std::size_t i = 0; i < dc.size(); ++i) {
        diff += static_cast<double>(dc[i]) - static_cast<double>(ac[i]);
      }
      diff /= static_cast<double>(dc.size());
      CHECK_NEAR(diff, 5.0, 1e-9);

      // Without NSB in the pulses there is nothing to subtract.
      PixelPulses none;
      build_pulses(m, spe, nullptr, nullptr, 0,
                   EventKey{.seed = seed, .event = 1, .telescope = 0, .reuse = 0}, false, 0.0,
                   none);
      std::vector<std::uint16_t> ac_none;
      digitize_samples(m, none, 0, 0, m.electronics.n_samples,
                       EventKey{.seed = seed, .event = 1, .telescope = 0, .reuse = 0}, ac_none);
      for (const std::uint16_t v : ac_none) {
        CHECK(v == 400);
      }
    }

    // Event-level transit-time spread: one draw per pixel, applied to all of its primary PEs.
    {
      CameraModel m = grid_camera(4);
      camera_fixtures::set_common(m);
      m.pixels = Pixels{};
      for (std::size_t i = 0; i < 4; ++i) {
        camera_fixtures::add_pixel(m, 0.001 * static_cast<double>(i), 0.0);
      }
      const SpeSampler spe(m.spe.amplitude_pdf);
      const std::uint32_t pix[] = {0, 0, 0, 1};
      const double tm[] = {5.0, 6.0, 7.0, 5.0};
      PixelPulses nominal_pulses;
      build_pulses(m, spe, pix, tm, 4,
                   EventKey{.seed = seed, .event = 3, .telescope = 1, .reuse = 0}, false, 0.0,
                   nominal_pulses);
      m.variations.transit_time_sigma = 0.5;
      PixelPulses shifted;
      build_pulses(m, spe, pix, tm, 4,
                   EventKey{.seed = seed, .event = 3, .telescope = 1, .reuse = 0}, false, 0.0,
                   shifted);
      const double d0 = shifted.time[0] - nominal_pulses.time[0];
      CHECK(std::abs(d0) > 0.0);
      CHECK_NEAR(shifted.time[1] - nominal_pulses.time[1], d0, 1e-12);
      CHECK_NEAR(shifted.time[2] - nominal_pulses.time[2], d0, 1e-12);
    }

    // Event-level pedestal offset: the same for all pixels of one event and gain.
    {
      CameraModel m = grid_camera(50);
      camera_fixtures::set_common(m);
      m.pixels = Pixels{};
      for (std::size_t i = 0; i < 50; ++i) {
        camera_fixtures::add_pixel(m, 0.001 * static_cast<double>(i), 0.0);
      }
      m.electronics.gains[0].noise = 0.0;
      m.electronics.gains[0].pedestal = 400.0;
      m.variations.pedestal_event_sigma = {30.0, 30.0};
      PixelPulses none;
      const SpeSampler spe(m.spe.amplitude_pdf);
      build_pulses(m, spe, nullptr, nullptr, 0,
                   EventKey{.seed = seed, .event = 2, .telescope = 0, .reuse = 0}, false, 0.0,
                   none);
      std::vector<std::uint16_t> s;
      digitize_samples(m, none, 0, 0, m.electronics.n_samples,
                       EventKey{.seed = seed, .event = 2, .telescope = 0, .reuse = 0}, s);
      const std::uint16_t first = s[0];
      CHECK(first != 400);
      for (const std::uint16_t v : s) {
        CHECK(v == first);
      }
    }

    return 0;
  });
}
