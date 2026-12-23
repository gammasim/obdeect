#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/curve.hpp"
#include "obdeect/camera/electronics.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/camera/realize.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

using namespace obdeect::camera;

namespace {

// Slice of a per-pulse column belonging to one pixel.
template <class T>
std::vector<T> pixel_slice(const std::vector<T> &column, const PixelPulses &p, std::size_t pixel) {
  return std::vector<T>(column.begin() + p.offsets[pixel], column.begin() + p.offsets[pixel + 1]);
}

} // namespace

int main() {
  return run_checks([] {
    // FADC phase grid: the centre of the 1/40-sample phase bin.
    CHECK_NEAR(fadc_phase_time(0.31, 0.0, 1.0), 0.3125, 1e-12); // floor(12.4) = 12
    CHECK_NEAR(fadc_phase_time(0.33, 0.0, 1.0), 0.3375, 1e-12); // floor(13.2) = 13
    // Origin -1, sample 2 ns: (-0.5 + 1) / 2 * 40 = 10 -> phase bin 10 -> -1 + 10.5 * 2 / 40.
    CHECK_NEAR(fadc_phase_time(-0.5, -1.0, 2.0), -0.475, 1e-12);
    // Discriminator onset (discriminator_shape_onset) on the clamped cubic spline through the
    // nodes: peak 1 at 4 ns; walking down in 0.25 ns steps the lowest point with |S| >= 1e-3 is
    // 0.25 ns (S = 0.001125, scipy CubicSpline with zero end slopes gives the same), so the onset
    // is 0.5 ns. The linear curve would give 1.5 ns (linear S(1.25) = 0.01 and S(1.0) = 0).
    const Curve bump{.x = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0},
                     .y = {0.0, 0.0, 0.04, 0.5, 1.0, 0.5, 0.0}};
    const SplineCurve bump_spline(bump);
    CHECK_NEAR(bump_spline.at(0.25), 0.001125, 1e-12);
    CHECK_NEAR(bump_spline.at(1.0), 0.0, 1e-12);
    CHECK_NEAR(bump_spline.at(2.0), 0.04, 1e-12);
    CHECK_NEAR(bump_spline.at(5.0), 0.5, 1e-12);
    CHECK_NEAR(bump_spline.at(6.0), 0.0, 1e-12);
    CHECK_NEAR(bump_spline.at(6.5), 0.0, 1e-12);
    CHECK_NEAR(discriminator_shape_onset(bump_spline, 0.25), 0.5, 1e-12);
    // Fewer than four nodes: linear. Triangle peak 1 at 1 ns; S(0.25) = 0.25 is the lowest
    // qualifying point, so the onset is 0.5 ns.
    CHECK_NEAR(discriminator_shape_onset(
                   SplineCurve(Curve{.x = {0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.0}}), 0.25),
               0.5, 1e-12);
    CHECK(throws_with([&] { (void)discriminator_shape_onset(bump_spline, 0.0); }, "sub_step"));
    CHECK(throws_with(
        [&] {
          (void)discriminator_shape_onset(bump_spline, std::numeric_limits<double>::infinity());
        },
        "sub_step"));
    CHECK(throws_with(
        [&] { (void)discriminator_shape_onset(bump_spline, std::numeric_limits<double>::min()); },
        "cannot advance"));
    // Support-limited FADC accumulation must preserve every sample exactly, including samples on
    // the curve boundaries and the event's sub-sample phase quantisation.
    {
      PixelPulses phased;
      phased.offsets = {0, 4};
      phased.time = {-2.0, -0.31, 0.0, 3.25};
      phased.amplitude = {0.5, 1.25, 2.0, 0.75};
      const Curve pulse_shape{.x = {-1.0, 0.0, 1.0, 2.0}, .y = {0.25, 1.0, 0.5, 0.125}};
      constexpr double origin = -1.0;
      constexpr double interval = 0.5;
      const double t0 = fadc_phase_time(0.0, origin, interval) - 2.0;
      constexpr std::size_t n_samples = 256;
      std::vector<double> expected(n_samples, 0.0);
      std::vector<double> actual(n_samples, 0.0);
      for (std::size_t j = phased.offsets[0]; j < phased.offsets[1]; ++j) {
        const double a = phased.amplitude[j] * 1.75;
        const double tq = fadc_phase_time(phased.time[j], origin, interval);
        for (std::size_t k = 0; k < n_samples; ++k) {
          const double bin_end = t0 + static_cast<double>(k + 1) * interval;
          expected[k] += a * pulse_shape.at(bin_end - tq);
        }
      }
      accumulate_fadc_pulses(phased, 0, pulse_shape, 1.75, origin, interval, t0, n_samples,
                             actual.data());
      CHECK(actual == expected);
    }
    // Tabulated pulse shapes (FadcKernel, DiscriminatorKernel) give the direct values up to the
    // rounding of the shape argument, for pulses before, inside and after the window.
    {
      PixelPulses many;
      constexpr std::size_t n_pulses = 400;
      many.offsets = {0, n_pulses};
      std::uint64_t state = 12345;
      const auto uniform = [&state] {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) / 9007199254740992.0;
      };
      for (std::size_t j = 0; j < n_pulses; ++j) {
        many.time.push_back(-30.0 + 160.0 * uniform());
        many.amplitude.push_back(0.2 + 3.0 * uniform());
      }
      many.is_nsb.assign(n_pulses, 0);
      const Curve shape{.x = {-1.0, 0.0, 1.0, 2.0, 5.0}, .y = {0.0, 0.25, 1.0, 0.5, 0.0}};
      constexpr double origin = -7.0;
      constexpr double interval = 0.5;
      const double t0 = origin + 12.0 * interval;
      constexpr std::size_t n = 200;
      FadcKernel fadc_kernel(shape, shape.x.front(), shape.x.back(), interval, origin, t0, 40);
      CHECK(fadc_kernel.valid);
      std::vector<double> direct(n), tabulated(n);
      detail::accumulate_fadc_pulses<false>(many, 0, shape, 1.3, origin, interval, t0, n,
                                            direct.data());
      detail::accumulate_fadc_pulses<false>(many, 0, shape, 1.3, origin, interval, t0, n,
                                            tabulated.data(), &fadc_kernel);
      for (std::size_t k = 0; k < n; ++k) {
        CHECK_NEAR(tabulated[k], direct[k], 1e-12 * (1.0 + std::fabs(direct[k])));
      }
      const SplineCurve spline(shape);
      constexpr double step = interval / 4.0;
      const double t0_disc = origin + 3.3; // not a multiple of the step
      DiscriminatorKernel disc_kernel(spline, spline.nodes.x.front(), spline.nodes.x.back(), 0.4,
                                      origin, interval, t0_disc, step);
      CHECK(disc_kernel.valid);
      constexpr std::size_t n_steps = 4 * n;
      std::vector<double> disc_direct(n_steps), disc_table(n_steps);
      accumulate_discriminator_pulses(many, 0, spline, 0.4, 1.3, origin, interval, t0_disc, step,
                                      n_steps, disc_direct.data());
      accumulate_discriminator_pulses(many, 0, spline, 0.4, 1.3, origin, interval, t0_disc, step,
                                      n_steps, disc_table.data(), &disc_kernel);
      for (std::size_t k = 0; k < n_steps; ++k) {
        CHECK_NEAR(disc_table[k], disc_direct[k], 1e-12 * (1.0 + std::fabs(disc_direct[k])));
      }
      // A non-finite amplitude keeps the direct evaluation (and its NaN).
      many.amplitude[7] = std::numeric_limits<double>::quiet_NaN();
      std::fill(tabulated.begin(), tabulated.end(), 0.0);
      detail::accumulate_fadc_pulses<false>(many, 0, shape, 1.3, origin, interval, t0, n,
                                            tabulated.data(), &fadc_kernel);
      CHECK(std::isnan(tabulated[n / 2]));
    }
    // Discriminator input: a PE at 1.6 ns sits in bin [1, 2), so the pulse starts at 1 ns and is
    // identical to one at 1.0 ns. Triangle shape (peak 1 at 1 ns), amplitude 2 x scale 1.5 = 3.
    PixelPulses one_pe;
    one_pe.offsets = {0, 1};
    one_pe.time = {1.6};
    one_pe.amplitude = {2.0};
    one_pe.is_nsb = {0};
    const Curve tri_step{.x = {0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.0}};
    std::vector<double> disc(12, 0.0);
    accumulate_discriminator_pulses(one_pe, 0, SplineCurve(tri_step), 0.0, 1.5, 0.0, 1.0, 0.0, 0.25,
                                    12, disc.data());
    CHECK_NEAR(disc[4], 0.0, 1e-12);  // 1.00 ns: shape(0)
    CHECK_NEAR(disc[5], 0.75, 1e-12); // 1.25 ns: shape(0.25) = 0.25 -> 3 x 0.25
    CHECK_NEAR(disc[6], 1.5, 1e-12);  // 1.50 ns: shape(0.5) = 0.5
    CHECK_NEAR(disc[8], 3.0, 1e-12);  // 2.00 ns: shape(1) = 1
    CHECK_NEAR(disc[10], 1.5, 1e-12); // 2.50 ns: shape(1.5) = 0.5
    one_pe.time[0] = 1.0;
    std::vector<double> disc_shifted(12, 0.0);
    accumulate_discriminator_pulses(one_pe, 0, SplineCurve(tri_step), 0.0, 1.5, 0.0, 1.0, 0.0, 0.25,
                                    12, disc_shifted.data());
    CHECK(disc == disc_shifted);

    // SpeSampler: triangle pdf on [0, 2] has mean 1 and median 1.
    const Curve triangle{.x = {0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.0}};
    const SpeSampler tri(triangle);
    CHECK_NEAR(tri.mean(), 1.0, 1e-3);
    constexpr int n_draws = 100000;
    double sum = 0.0;
    for (int i = 0; i < n_draws; ++i) {
      sum += tri.sample((i + 0.5) / n_draws);
    }
    CHECK_NEAR(sum / n_draws, 1.0, 1e-3);
    CHECK_NEAR(tri.sample(0.5), 1.0, 1e-3);
    CHECK(tri.sample(0.0) <= tri.sample(0.5));
    // The last amplitude bin has its full weight: a uniform pdf on nodes 0..4 gives five bins of
    // width 1 (edges -0.5 ... 4.5), each with probability 1/5, so the mean is 2 and 20 % of the
    // draws lie above 3.5.
    {
      const SpeSampler flat(Curve{.x = {0.0, 1.0, 2.0, 3.0, 4.0}, .y = {1.0, 1.0, 1.0, 1.0, 1.0}});
      CHECK_NEAR(flat.mean(), 2.0, 1e-3);
      int above = 0;
      for (int i = 0; i < n_draws; ++i) {
        if (flat.sample((i + 0.5) / n_draws) > 3.5) {
          ++above;
        }
      }
      CHECK_NEAR(static_cast<double>(above) / n_draws, 0.2, 1e-4);
    }
    // The values are not rescaled to mean 1: the mean is the mean of the table as the sampler
    // builds it. Reference
    // values from the same algorithm in simtools (simtools/camera/native_model_spe.py).
    const SpeSampler unnormalised(
        Curve{.x = {0.0, 1.0, 2.0, 3.0, 4.0}, .y = {0.0, 2.0, 1.0, 0.5, 0.0}});
    CHECK_NEAR(unnormalised.mean(), 1.5714285675, 1e-9);
    const SpeSampler stepped(
        Curve{.x = {0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0}, .y = {0.1, 0.9, 1.0, 0.6, 0.3, 0.1, 0.0}});
    CHECK_NEAR(stepped.mean(), 1.0666666666666669, 1e-9);
    double unnormalised_sum = 0.0;
    for (int i = 0; i < n_draws; ++i) {
      unnormalised_sum += unnormalised.sample((i + 0.5) / n_draws);
    }
    CHECK_NEAR(unnormalised_sum / n_draws, unnormalised.mean(), 2e-3);
    CHECK(throws_with([] { (void)SpeSampler(Curve{.x = {0.0, 1.0}, .y = {0.0, 0.0}}); },
                      "positive integral"));
    CHECK(throws_with([] { (void)SpeSampler(Curve{.x = {0.0, 1.0}, .y = {-1.0, 1.0}}); },
                      "negative"));

    // One primary PE, delta-like SPE pdf, no noise, no NSB: pedestal + round(amplitude * shape).
    CameraModel m = camera_fixtures::hex7();
    const Curve delta{.x = {0.999, 1.0, 1.001}, .y = {0.0, 1.0, 0.0}};
    m.spe.amplitude_pdf = delta;
    const SpeSampler delta_sampler(delta);
    const EventKey key{.seed = 42, .event = 1, .telescope = 3, .reuse = 0};
    // Time origin 0: the FADC grid starts at trace_start. The PE sits on the grid origin, and the
    // hand values below are relative to it.
    const double grid0 = m.electronics.trace_start;
    const std::uint32_t pe_pixel[] = {0};
    const double pe_time[] = {grid0};
    PixelPulses pulses;
    build_pulses(m, delta_sampler, pe_pixel, pe_time, 1, key, false, 0.0, pulses);
    CHECK(pulses.time.size() == 1);
    CHECK(pulses.offsets.size() == m.pixels.size() + 1);
    CHECK(pulses.offsets[1] == 1 && pulses.offsets[2] == 1);
    CHECK(pulses.is_nsb.size() == 1 && pulses.is_nsb[0] == 0);
    const double amp = pulses.amplitude[0];
    CHECK(amp > 0.99 && amp < 1.01);

    // Pixel time offset: primary PE times already carry it (detect()), so build_pulses must keep
    // them unchanged; the NSB pulses get it here (no double count of the transit time).
    {
      CameraModel shifted = m;
      shifted.pixels.time_offset[0] = 24.74;
      PixelPulses shifted_pulses;
      build_pulses(shifted, delta_sampler, pe_pixel, pe_time, 1, key, false, 0.0, shifted_pulses);
      CHECK(shifted_pulses.time.size() == 1);
      CHECK_NEAR(shifted_pulses.time[0], grid0, 1e-12);
    }

    std::vector<std::uint16_t> samples;
    digitize(m, pulses, 0, pulses.grid_origin, key, samples);
    const GainChannel &high = m.electronics.gains[0];
    const std::size_t n = m.electronics.n_samples;
    CHECK(samples.size() == m.pixels.size() * n);
    // Sample k is the pulse at the end of its bin (k + 1 ns), minus the PE phase (0.5/40 ns for a
    // PE at 0 with a 1 ns grid).
    for (std::size_t k = 0; k < n; ++k) {
      const double t = static_cast<double>(k + 1) - fadc_phase_time(0.0, 0.0, 1.0);
      const double expected =
          std::round(high.pedestal + amp * high.amplitude * high.pulse_shape.at(t));
      CHECK(samples[k] == expected);
    }
    // Hand values: pulse peak at 2 ns is read at the end of bin 1 (2 ns - 0.0125 ns): 410. Bin 2
    // reads the pulse at 2.9875 ns: exp(-0.5 * 0.9875^2) = 0.614, so 400 + 10 * 0.614 = 406.1.
    CHECK(samples[1] == 410);
    CHECK(samples[2] == 406);
    for (std::size_t k = 0; k < n; ++k) {
      CHECK(samples[n + k] == 400); // pixel 1 has no pulse
    }
    // Scaled by the gain of the pixel.
    CameraModel scaled = m;
    scaled.pixels.gain_scale[0] = 2.0;
    PixelPulses scaled_pulses;
    build_pulses(scaled, delta_sampler, pe_pixel, pe_time, 1, key, false, 0.0, scaled_pulses);
    CHECK_NEAR(scaled_pulses.amplitude[0], 2.0 * amp, 1e-12);

    // Independent readout sensitivities cancel for PE signals in each gain channel.
    {
      CameraModel varying = m;
      varying.variations.sensitivity_relative_sigma = {0.2, 0.3};
      varying = realize_run(varying, 42, 1, 3);
      std::vector<std::uint32_t> pixels(50, 0);
      std::vector<double> times(50, grid0);
      PixelPulses nominal_pulses;
      PixelPulses varying_pulses;
      build_pulses(m, delta_sampler, pixels.data(), times.data(), pixels.size(), key, false, 0.0,
                   nominal_pulses);
      build_pulses(varying, delta_sampler, pixels.data(), times.data(), pixels.size(), key, false,
                   0.0, varying_pulses);
      for (std::size_t gain = 0; gain < 2; ++gain) {
        std::vector<std::uint16_t> expected;
        std::vector<std::uint16_t> actual;
        digitize(m, nominal_pulses, gain, grid0, key, expected);
        digitize(varying, varying_pulses, gain, grid0, key, actual);
        CHECK(actual == expected);
      }
    }

    // The SPE amplitudes and jitter of a pixel do not depend on the PEs of other pixels: pixel 0
    // has the same pulses with and without two earlier PEs in pixel 1.
    {
      const CameraModel base = camera_fixtures::hex7();
      const SpeSampler base_spe(base.spe.amplitude_pdf);
      const EventKey rank_key{.seed = 5, .event = 2, .telescope = 4, .reuse = 0};
      const std::vector<std::uint32_t> alone = {0, 0, 0};
      const std::vector<double> alone_time = {1.0, 2.0, 3.0};
      const std::vector<std::uint32_t> mixed = {1, 1, 0, 0, 0};
      const std::vector<double> mixed_time = {0.5, 0.7, 1.0, 2.0, 3.0};
      PixelPulses a;
      PixelPulses b;
      build_pulses(base, base_spe, alone.data(), alone_time.data(), alone.size(), rank_key, false,
                   0.0, a);
      build_pulses(base, base_spe, mixed.data(), mixed_time.data(), mixed.size(), rank_key, false,
                   0.0, b);
      CHECK(pixel_slice(a.amplitude, a, 0) == pixel_slice(b.amplitude, b, 0));
      CHECK(pixel_slice(a.time, a, 0) == pixel_slice(b.time, b, 0));
    }

    // Saturation: 1000 PEs at the same time in one pixel.
    std::vector<std::uint32_t> many_pixel(1000, 0);
    std::vector<double> many_time(1000, grid0);
    const SpeSampler sampler(m.spe.amplitude_pdf);
    PixelPulses heavy;
    build_pulses(m, sampler, many_pixel.data(), many_time.data(), many_pixel.size(), key, false,
                 0.0, heavy);
    std::vector<std::uint16_t> high_samples;
    std::vector<std::uint16_t> low_samples;
    digitize(m, heavy, 0, heavy.grid_origin, key, high_samples);
    digitize(m, heavy, 1, heavy.grid_origin, key, low_samples);
    // Bin 1 reads the pulse at 1.9875 ns (peak 1), so it carries the full signal.
    CHECK(high_samples[1] == 4095);
    CHECK(low_samples[1] < 4095);
    CHECK(low_samples[1] > 800 && low_samples[1] < 1000); // 400 + 0.5 * ~1000
    CHECK(throws_with([&] { digitize(m, heavy, 2, heavy.grid_origin, key, high_samples); },
                      "gain index"));
    CameraModel too_high = m;
    too_high.electronics.gains[0].max_signal = 70000.0;
    CHECK(throws_with([&] { digitize(too_high, heavy, 0, heavy.grid_origin, key, high_samples); },
                      "65535"));

    // Zero light: pedestal only without noise; with noise the mean and RMS match.
    m.electronics.gains[0].noise = 0.0;
    PixelPulses none;
    build_pulses(m, sampler, nullptr, nullptr, 0, key, false, 0.0, none);
    digitize(m, none, 0, none.grid_origin, key, samples);
    bool all_pedestal = true;
    for (const std::uint16_t s : samples) {
      all_pedestal = all_pedestal && s == 400;
    }
    CHECK(all_pedestal);

    m.electronics.gains[0].noise = 2.0;
    double mean = 0.0;
    double square = 0.0;
    std::size_t count = 0;
    for (std::uint32_t e = 0; e < 200; ++e) {
      digitize(m, none, 0, none.grid_origin,
               EventKey{.seed = 7, .event = e, .telescope = 3, .reuse = 0}, samples);
      for (const std::uint16_t s : samples) {
        const double d = static_cast<double>(s) - 400.0;
        mean += d;
        square += d * d;
        ++count;
      }
    }
    mean /= static_cast<double>(count);
    const double rms = std::sqrt(square / static_cast<double>(count));
    CHECK_NEAR(mean, 0.0, 0.05);
    CHECK_NEAR(rms, 2.0, 0.1); // 5 % of sigma = 2

    // NSB window: the trace and trigger windows [-20, 100) ns, extended before the start by the
    // longest pulse end (8 ns for the test pulse) and one sample (1 ns), .
    CameraModel nsb = camera_fixtures::hex7();
    nsb.spe.amplitude_pdf = triangle;
    for (double &r : nsb.pixels.nsb_rate) {
      r = 0.1;
    }
    nsb.pixels.enabled[3] = 0;
    const SpeSampler nsb_sampler(nsb.spe.amplitude_pdf);
    const NsbWindow window = nsb_window(nsb, nsb.electronics.trace_start);
    CHECK_NEAR(nsb_prehistory(nsb), 9.0, 1e-12);
    CHECK_NEAR(window.begin, -29.0, 1e-12);
    // The end is one sample longer than the trace: the event grid may be shifted by half a sample.
    CHECK_NEAR(window.end, 101.0, 1e-12);
    constexpr std::uint32_t n_events = 2000;
    double nsb_count_pixel0 = 0.0;
    double nsb_count_before_trace = 0.0;
    std::size_t nsb_count_disabled = 0;
    std::size_t nsb_count_off = 0;
    bool times_in_window = true;
    PixelPulses nsb_pulses;
    for (std::uint32_t e = 0; e < n_events; ++e) {
      build_pulses(nsb, nsb_sampler, nullptr, nullptr, 0,
                   EventKey{.seed = 42, .event = e, .telescope = 3, .reuse = 0}, true, 0.0,
                   nsb_pulses);
      nsb_count_pixel0 += static_cast<double>(nsb_pulses.offsets[1] - nsb_pulses.offsets[0]);
      nsb_count_disabled += nsb_pulses.offsets[4] - nsb_pulses.offsets[3];
      for (const double t : nsb_pulses.time) {
        times_in_window = times_in_window && t >= window.begin && t < window.end;
        nsb_count_before_trace += t < nsb.electronics.trace_start ? 1.0 : 0.0;
      }
      build_pulses(nsb, nsb_sampler, nullptr, nullptr, 0,
                   EventKey{.seed = 42, .event = e, .telescope = 3, .reuse = 0}, false, 0.0,
                   nsb_pulses);
      nsb_count_off += nsb_pulses.time.size();
    }
    // Mean NSB pulses per pixel: rate x window length = 0.1 x 129 ns.
    const double mean_nsb = nsb_count_pixel0 / n_events;
    CHECK(std::abs(mean_nsb - 12.9) <= 5.0 * std::sqrt(12.9 / n_events));
    // Pulses before the trace start (rate x pre-history = 0.9 per enabled pixel, 6 of them).
    const double mean_before = nsb_count_before_trace / n_events / 6.0;
    CHECK(mean_before > 0.6 && mean_before < 1.0);
    CHECK(nsb_count_disabled == 0);
    CHECK(nsb_count_off == 0);
    CHECK(times_in_window);

    // Stationary NSB baseline (NSB pulses start before the trace): with AC coupling every sample
    // of a pixel averages to the pedestal, including the first samples, whose pulses start before
    // the trace. Without AC coupling the mean is pedestal + the expected NSB baseline. Rate 0.5
    // GHz gives a baseline of 10 x 0.5 x area (about 12.5 ADC); the noise is zero, the rounding is
    // dithered by the NSB draws. Tolerance: 5 standard errors (per-sample sd about 10 ADC).
    {
      CameraModel base = camera_fixtures::hex7();
      base.spe.amplitude_pdf = triangle;
      for (double &r : base.pixels.nsb_rate) {
        r = 0.5;
      }
      base.electronics.gains[0].noise = 0.0;
      const SpeSampler base_sampler(base.spe.amplitude_pdf);
      const GainChannel &high = base.electronics.gains[0];
      const double baseline =
          nsb_baseline_per_sample(high, pulse_area(high.pulse_shape), 1.0, 0.5, 1.0);
      CHECK_NEAR(baseline, 10.0 * 0.5 * pulse_area(high.pulse_shape), 1e-9);
      constexpr std::uint32_t n_stat = 4000;
      const std::size_t n = base.electronics.n_samples;
      for (const bool ac : {true, false}) {
        base.electronics.fadc_ac_coupled = ac;
        std::vector<double> mean(n, 0.0);
        PixelPulses pulses;
        std::vector<std::uint16_t> samples;
        for (std::uint32_t e = 0; e < n_stat; ++e) {
          const EventKey k{.seed = 43, .event = e, .telescope = 3, .reuse = 0};
          build_pulses(base, base_sampler, nullptr, nullptr, 0, k, true, 0.0, pulses);
          digitize(base, pulses, 0, pulses.grid_origin, k, samples);
          for (std::size_t i = 0; i < n; ++i) {
            mean[i] += static_cast<double>(samples[i]) / n_stat; // pixel 0
          }
        }
        const double expected = ac ? high.pedestal : high.pedestal + baseline;
        for (std::size_t i = 0; i < n; ++i) {
          CHECK(std::abs(mean[i] - expected) < 1.0);
        }
      }
    }

    // NSB spectrum (spe.amplitude_pdf_nsb): NSB photoelectrons draw their amplitudes from it,
    // signal photoelectrons keep spe.amplitude_pdf. Signal: delta at 1. NSB: triangle on [0, 1],
    // mean 0.5.
    {
      CameraModel plain = camera_fixtures::hex7();
      plain.spe.amplitude_pdf = delta;
      for (double &r : plain.pixels.nsb_rate) {
        r = 0.5;
      }
      const Curve nsb_pdf{.x = {0.0, 0.5, 1.0}, .y = {0.0, 1.0, 0.0}};
      CameraModel split = plain;
      split.spe.amplitude_pdf_nsb = nsb_pdf;
      const SpeSampler signal(plain.spe.amplitude_pdf);
      const SpeSampler nsb_sampler(nsb_pdf, "spe.amplitude_pdf_nsb");
      CHECK_NEAR(nsb_sampler.mean(), 0.5, 1e-3);
      // A model with an NSB spectrum needs the NSB sampler: the signal-only overload refuses it.
      const std::uint32_t none_pixel[] = {0};
      const double none_time[] = {0.0};
      PixelPulses refused;
      CHECK(throws_with(
          [&] {
            build_pulses(split, signal, none_pixel, none_time, 1,
                         EventKey{.seed = 61, .event = 0, .telescope = 3, .reuse = 0}, true, 0.0,
                         refused);
          },
          "amplitude_pdf_nsb"));
      CHECK(throws_with(
          [&] {
            (void)SpeSampler(Curve{.x = {0.0, 1.0}, .y = {-1.0, 1.0}}, "spe.amplitude_pdf_nsb");
          },
          "spe.amplitude_pdf_nsb must not be negative"));

      const std::uint32_t pe_pixel[] = {0, 0};
      const double pe_time[] = {0.0, 0.5};
      PixelPulses a;
      PixelPulses b;
      double nsb_sum = 0.0;
      double nsb_square = 0.0;
      std::size_t nsb_n = 0;
      bool signal_same = true;
      for (std::uint32_t e = 0; e < 400; ++e) {
        const EventKey k{.seed = 61, .event = e, .telescope = 3, .reuse = 0};
        build_pulses(plain, signal, pe_pixel, pe_time, 2, k, true, 0.0, a);
        build_pulses(split, signal, nsb_sampler, pe_pixel, pe_time, 2, k, true, 0.0, b);
        // Same arrival times and the same primary draws; only the NSB amplitudes change.
        CHECK(a.time == b.time);
        for (std::size_t j = 0; j < a.time.size(); ++j) {
          if (a.is_nsb[j] == 0) {
            signal_same = signal_same && a.amplitude[j] == b.amplitude[j];
          } else {
            nsb_sum += b.amplitude[j];
            nsb_square += b.amplitude[j] * b.amplitude[j];
            ++nsb_n;
          }
        }
      }
      CHECK(signal_same);
      CHECK(nsb_n > 10000);
      const double nsb_mean = nsb_sum / static_cast<double>(nsb_n);
      const double nsb_var = nsb_square / static_cast<double>(nsb_n) - nsb_mean * nsb_mean;
      // Moments of the NSB sampler itself (quadrature over the uniform deviate): the NSB amplitudes
      // follow it, and a delta spectrum would give zero variance.
      double quad_mean = 0.0;
      double quad_square = 0.0;
      constexpr int quad_steps = 100000;
      for (int q = 0; q < quad_steps; ++q) {
        const double v = nsb_sampler.sample((q + 0.5) / quad_steps);
        quad_mean += v / quad_steps;
        quad_square += v * v / quad_steps;
      }
      CHECK_NEAR(nsb_mean, quad_mean, 0.01);
      CHECK_NEAR(nsb_mean, 0.5, 0.01);
      CHECK_NEAR(nsb_var, quad_square - quad_mean * quad_mean, 0.003);
      CHECK(nsb_var > 0.01);
      // Without the spectrum the NSB amplitudes are the signal amplitudes (delta at 1).
      bool nsb_plain_is_one = true;
      for (std::uint32_t e = 0; e < 20; ++e) {
        build_pulses(plain, signal, pe_pixel, pe_time, 2,
                     EventKey{.seed = 61, .event = e, .telescope = 3, .reuse = 0}, true, 0.0, a);
        for (std::size_t j = 0; j < a.time.size(); ++j) {
          if (a.is_nsb[j] != 0) {
            nsb_plain_is_one = nsb_plain_is_one && std::abs(a.amplitude[j] - 1.0) < 1e-3;
          }
        }
      }
      CHECK(nsb_plain_is_one);
    }

    // Baseline with an NSB spectrum: the FADC AC baseline uses the signal mean (1.0), so AC-coupled
    // samples keep (NSB mean - signal mean) x amplitude x rate x area; DC-coupled samples carry the
    // NSB pulses with the NSB mean (0.5). Rate 0.5 GHz.
    {
      CameraModel base = camera_fixtures::hex7();
      base.spe.amplitude_pdf = delta;
      base.spe.amplitude_pdf_nsb = Curve{.x = {0.0, 0.5, 1.0}, .y = {0.0, 1.0, 0.0}};
      for (double &r : base.pixels.nsb_rate) {
        r = 0.5;
      }
      base.electronics.gains[0].noise = 0.0;
      const SpeSampler base_signal(base.spe.amplitude_pdf);
      const SpeSampler base_nsb(base.spe.amplitude_pdf_nsb, "spe.amplitude_pdf_nsb");
      const GainChannel &high = base.electronics.gains[0];
      const double area = pulse_area(high.pulse_shape);
      const double baseline = nsb_baseline_per_sample(high, area, 1.0, 0.5, base_signal.mean());
      const double nsb_part = nsb_baseline_per_sample(high, area, 1.0, 0.5, base_nsb.mean());
      CHECK_NEAR(baseline, high.amplitude * base_signal.mean() * 0.5 * area, 1e-9);
      CHECK_NEAR(nsb_part, high.amplitude * base_nsb.mean() * 0.5 * area, 1e-9);
      constexpr std::uint32_t n_stat = 4000;
      const std::size_t n = base.electronics.n_samples;
      for (const bool ac : {true, false}) {
        base.electronics.fadc_ac_coupled = ac;
        std::vector<double> mean(n, 0.0);
        PixelPulses pulses;
        std::vector<std::uint16_t> samples;
        for (std::uint32_t e = 0; e < n_stat; ++e) {
          const EventKey k{.seed = 44, .event = e, .telescope = 3, .reuse = 0};
          build_pulses(base, base_signal, base_nsb, nullptr, nullptr, 0, k, true, 0.0, pulses);
          digitize(base, pulses, 0, pulses.grid_origin, k, samples);
          for (std::size_t i = 0; i < n; ++i) {
            mean[i] += static_cast<double>(samples[i]) / n_stat; // pixel 0
          }
        }
        const double expected = ac ? high.pedestal + nsb_part - baseline : high.pedestal + nsb_part;
        for (std::size_t i = 0; i < n; ++i) {
          CHECK(std::abs(mean[i] - expected) < 1.0);
        }
      }
    }

    // Determinism: same key repeats; a different event gives different noise.
    CameraModel noisy = camera_fixtures::hex7();
    noisy.electronics.gains[0].noise = 2.0;
    std::vector<std::uint16_t> first;
    std::vector<std::uint16_t> repeat;
    std::vector<std::uint16_t> other;
    digitize(noisy, pulses, 0, pulses.grid_origin,
             EventKey{.seed = 42, .event = 5, .telescope = 3, .reuse = 0}, first);
    digitize(noisy, pulses, 0, pulses.grid_origin,
             EventKey{.seed = 42, .event = 5, .telescope = 3, .reuse = 0}, repeat);
    digitize(noisy, pulses, 0, pulses.grid_origin,
             EventKey{.seed = 42, .event = 6, .telescope = 3, .reuse = 0}, other);
    CHECK(first == repeat);
    CHECK(first != other);

    // adc_sum: sum over [first, first + width) minus width * pedestal.
    const std::uint16_t row[] = {1, 2, 3, 4, 5, 6};
    CHECK_NEAR(adc_sum(row, 1, 3, 2.0), 3.0, 1e-12);
    CHECK_NEAR(adc_sum(row, 0, 6, 0.0), 21.0, 1e-12);

    // Order independence: appending PEs in pixel 3 leaves the pulses of pixel 0 unchanged.
    CameraModel ordered = camera_fixtures::hex7();
    ordered.spe.time_jitter = 0.5;
    for (double &r : ordered.pixels.nsb_rate) {
      r = 0.1;
    }
    const std::uint32_t pix_a[] = {0, 1, 0, 3, 2};
    const double time_a[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    const std::uint32_t pix_b[] = {0, 1, 0, 3, 2, 3, 3, 3};
    const double time_b[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    PixelPulses a;
    PixelPulses b;
    build_pulses(ordered, sampler, pix_a, time_a, 5,
                 EventKey{.seed = 9, .event = 4, .telescope = 1, .reuse = 0}, true, 0.0, a);
    build_pulses(ordered, sampler, pix_b, time_b, 8,
                 EventKey{.seed = 9, .event = 4, .telescope = 1, .reuse = 0}, true, 0.0, b);
    CHECK(pixel_slice(a.time, a, 0) == pixel_slice(b.time, b, 0));
    CHECK(pixel_slice(a.amplitude, a, 0) == pixel_slice(b.amplitude, b, 0));
    CHECK(pixel_slice(a.is_nsb, a, 0) == pixel_slice(b.is_nsb, b, 0));
    CHECK(!pixel_slice(a.time, a, 0).empty());

    // Invalid input is rejected.
    const std::uint32_t bad_pixel[] = {99};
    CHECK(throws_with(
        [&] { build_pulses(ordered, sampler, bad_pixel, time_a, 1, key, false, 0.0, a); },
        "out of range"));
    double scratch[4] = {};
    CHECK(throws_with(
        [&] {
          digitize(ordered, a, 0, a.grid_origin, key, samples);
          accumulate_pulses(a, 99, ordered.electronics.gains[0].pulse_shape, 1.0, 0.0, 1.0, 4,
                            scratch);
        },
        "outside the pulses"));

    // Trigger path and readout share one noise realization: a readout window equals the same
    // samples of the full event grid (trace_start -20 ns, 1 GHz: window start 0 ns = index 20).
    {
      CameraModel noisy_grid = camera_fixtures::hex7();
      noisy_grid.electronics.gains[0].noise = 3.0;
      const std::uint32_t one_pixel[] = {2};
      const double one_time[] = {5.0};
      PixelPulses grid_pulses;
      build_pulses(noisy_grid, sampler, one_pixel, one_time, 1, key, false, 0.0, grid_pulses);
      std::vector<std::uint16_t> full;
      std::vector<std::uint16_t> window;
      digitize_samples(noisy_grid, grid_pulses, 0, 0, 120, key, full);
      digitize(noisy_grid, grid_pulses, 0, grid_pulses.grid_origin + 20.0, key, window);
      const std::size_t n = noisy_grid.electronics.n_samples;
      bool same = true;
      for (std::size_t p = 0; p < noisy_grid.pixels.size(); ++p) {
        for (std::size_t k = 0; k < n; ++k) {
          same = same && window[p * n + k] == full[p * 120 + 20 + k];
        }
      }
      CHECK(same);
      CHECK(throws_with(
          [&] { digitize(noisy_grid, grid_pulses, 0, grid_pulses.grid_origin + 0.5, key, window); },
          "FADC grid"));
      CHECK(throws_with(
          [&] { digitize(noisy_grid, grid_pulses, 0, grid_pulses.grid_origin - 1.0, key, window); },
          "FADC grid"));
    }

    // Trigger-path window before the readout trace (trigger_path_offset < 0): the background covers
    // the window as well, and the pre-history (9 ns) comes before the earlier of the two
    // With 20 GHz per pixel over the 12 ns before trace_start (-32 to
    // -20 ns: 3 ns of trigger offset and 9 ns of pre-history) and 7 pixels, about 1680 background
    // pulses fall before the trace.
    {
      CameraModel m = camera_fixtures::hex7();
      m.pixels.nsb_rate.assign(m.pixels.size(), 20.0);
      m.electronics.trigger_path_offset = -3.0;
      const SpeSampler window_sampler(m.spe.amplitude_pdf);
      const NsbWindow window = nsb_window(m, m.electronics.trace_start);
      CHECK_NEAR(window.begin, -32.0, 1e-12);
      PixelPulses background;
      build_pulses(m, window_sampler, nullptr, nullptr, 0,
                   EventKey{.seed = 5, .event = 1, .telescope = 0, .reuse = 0}, true, 0.0,
                   background);
      double early = 0.0;
      double earliest = 0.0;
      for (const double t : background.time) {
        early += t < m.electronics.trace_start ? 1.0 : 0.0;
        earliest = std::min(earliest, t);
      }
      CHECK(std::abs(early - 1680.0) <= 5.0 * std::sqrt(1680.0));
      CHECK(earliest >= window.begin);
      CHECK(earliest < -20.0);
      // Without the offset the window starts 9 ns before the trace (-29 ns).
      m.electronics.trigger_path_offset = 0.0;
      CHECK_NEAR(nsb_window(m, m.electronics.trace_start).begin, -29.0, 1e-12);
      PixelPulses none_early;
      build_pulses(m, window_sampler, nullptr, nullptr, 0,
                   EventKey{.seed = 5, .event = 1, .telescope = 0, .reuse = 0}, true, 0.0,
                   none_early);
      double earliest_no_offset = 0.0;
      for (const double t : none_early.time) {
        earliest_no_offset = std::min(earliest_no_offset, t);
      }
      CHECK(earliest_no_offset >= -29.0);
      CHECK(earliest_no_offset < -20.0);
    }

    // Effective NSB rate (docs/camera/model.md): nightsky rate x collection efficiency x QE scale.
    {
      CameraModel m = camera_fixtures::hex7();
      m.pixels.nsb_rate[0] = 0.1;
      m.pixels.qe_scale[0] = 2.0;
      m.detection.collection_efficiency = 0.5;
      CHECK_NEAR(pixel_nsb_rate(m, 0), 0.1, 1e-12);
      CHECK_NEAR(pixel_nsb_rate(m, 1), 0.0, 1e-12);
    }

    // Zenith auto-scale: LSTN-01 coefficients [0.84, 0.29] at 20 deg give
    // 1.033; inactive (a = 0) and the zenith 0 give 1.
    {
      CameraModel m = camera_fixtures::hex7();
      CHECK_NEAR(nsb_autoscale(m, 0.3490658503988659), 1.0, 1e-12); // inactive by default
      m.electronics.nsb_autoscale_airmass = {0.84, 0.29};
      CHECK(std::abs(nsb_autoscale(m, 20.0 * std::numbers::pi / 180.0) - 1.033) < 5e-4);
      CHECK_NEAR(nsb_autoscale(m, 0.0), 1.0, 1e-12);
      CHECK(nsb_autoscale(m, 60.0 * std::numbers::pi / 180.0) >
            nsb_autoscale(m, 20.0 * std::numbers::pi / 180.0));
      CHECK(throws_with([&] { (void)nsb_autoscale(m, 2.0); }, "zenith"));
    }

    // Run realization: the NSB rate stays the model's; the realized QE scale carries the QE draw,
    // so the effective rate follows it once (no second QE factor in nsb_rate).
    {
      CameraModel nominal = camera_fixtures::hex7();
      for (double &r : nominal.pixels.nsb_rate) {
        r = 0.2;
      }
      nominal.variations.qe_relative_sigma = 0.1;
      const CameraModel r = realize_run(nominal, 5, 2, 1);
      for (std::size_t p = 0; p < r.pixels.size(); ++p) {
        CHECK_NEAR(r.pixels.nsb_rate[p], 0.2, 1e-12);
        CHECK_NEAR(pixel_nsb_rate(r, p), 0.2 * r.pixels.qe_scale[p], 1e-12);
      }
      CHECK(r.pixels.qe_scale[0] != nominal.pixels.qe_scale[0]);
    }

    // Long FADC shape (about 150 ns, 4 ns samples, as the FlashCam shape): the NSB baseline is
    // flat from the first sample, with and without AC coupling. The pre-history must cover the
    // whole shape; a shorter one leaves the first samples below the baseline.
    {
      CameraModel long_shape = camera_fixtures::hex7();
      Curve decay;
      for (int i = 0; i <= 150; ++i) {
        decay.x.push_back(static_cast<double>(i));
        decay.y.push_back(std::exp(-static_cast<double>(i) / 40.0));
      }
      long_shape.electronics.sampling_rate = 0.25;
      long_shape.electronics.n_samples = 24;
      long_shape.electronics.trace_start = -10.0;
      long_shape.electronics.trace_length = 96.0;
      long_shape.electronics.readout_offset = -4.0;
      long_shape.electronics.gains[0].pulse_shape = decay;
      long_shape.electronics.gains[0].noise = 0.0;
      long_shape.trigger.kind = TriggerKind::analog_sum;
      long_shape.spe.amplitude_pdf = triangle;
      for (double &r : long_shape.pixels.nsb_rate) {
        r = 0.1;
      }
      const SpeSampler sampler(long_shape.spe.amplitude_pdf);
      const GainChannel &high = long_shape.electronics.gains[0];
      const double baseline = nsb_baseline_per_sample(high, pulse_area(decay), 1.0, 0.1, 1.0);
      constexpr std::uint32_t n_stat = 4000;
      const std::size_t n = long_shape.electronics.n_samples;
      for (const bool ac : {true, false}) {
        long_shape.electronics.fadc_ac_coupled = ac;
        std::vector<double> mean(n, 0.0);
        PixelPulses pulses;
        std::vector<std::uint16_t> samples;
        for (std::uint32_t e = 0; e < n_stat; ++e) {
          const EventKey k{.seed = 44, .event = e, .telescope = 3, .reuse = 0};
          build_pulses(long_shape, sampler, nullptr, nullptr, 0, k, true, 0.0, pulses);
          digitize(long_shape, pulses, 0, pulses.grid_origin, k, samples);
          for (std::size_t i = 0; i < n; ++i) {
            mean[i] += static_cast<double>(samples[i]) / n_stat;
          }
        }
        const double expected = ac ? high.pedestal : high.pedestal + baseline;
        for (std::size_t i = 0; i < n; ++i) {
          CHECK(std::abs(mean[i] - expected) < 1.5); // about 6 standard errors
        }
      }
    }

    // SPE tables: negligible negative tails (measured tables, e.g. -1e-64) are read as 0 and do
    // not change the distribution; clearly negative values are rejected.
    {
      const Curve tail{.x = {0.0, 1.0, 2.0, 3.0}, .y = {0.0, 1.0, -1e-64, 0.0}};
      const SpeSampler clipped(tail);
      const SpeSampler reference(Curve{.x = {0.0, 1.0, 2.0, 3.0}, .y = {0.0, 1.0, 0.0, 0.0}});
      CHECK_NEAR(clipped.mean(), reference.mean(), 1e-12);
      CHECK_NEAR(clipped.sample(0.7), reference.sample(0.7), 1e-12);
      CHECK(
          throws_with([] { (void)SpeSampler(Curve{.x = {0.0, 1.0, 2.0}, .y = {0.0, -0.1, 1.0}}); },
                      "negative"));
    }

    // The readout window must lie in the trace: n_samples may not exceed trace_length x rate.
    {
      CameraModel big = camera_fixtures::hex7();
      big.electronics.n_samples = 121; // trace of 120 samples at 1 GHz
      CHECK(throws_with([&] { big.validate(); }, "n_samples"));
    }

    // Per-event FADC clock phase: u uniform in (0, 1) from Philox, phase
    // (u - 1/2) x sample, entering fadc_delay. Over many events the phase
    // is uniform over one sample (5 sigma tests on the mean, the variance and the bin counts),
    // deterministic per key, and different for other telescope and reuse keys.
    {
      const CameraModel m = camera_fixtures::hex7();
      const double dt = 1.0 / m.electronics.sampling_rate;
      constexpr int n_events = 40000;
      constexpr int n_bins = 10;
      std::array<double, n_bins> bins{};
      double sum = 0.0;
      double sum2 = 0.0;
      for (int i = 0; i < n_events; ++i) {
        const EventKey key{
            .seed = 123, .event = static_cast<std::uint32_t>(i), .telescope = 2, .reuse = 0};
        const double phase = fadc_sampling_phase(key, dt);
        const double u = phase / dt + 0.5;
        CHECK(u > 0.0 && u < 1.0);
        sum += phase;
        sum2 += phase * phase;
        bins[std::min<std::size_t>(n_bins - 1, static_cast<std::size_t>(u * n_bins))] += 1.0;
      }
      const double n = n_events;
      const double mean = sum / n;
      CHECK(std::abs(mean) < 5.0 * dt / std::sqrt(12.0) / std::sqrt(n));
      // Var(s^2) of a uniform sample of width w is w^4 / (180 N).
      const double var = sum2 / n - mean * mean;
      CHECK(std::abs(var - dt * dt / 12.0) < 5.0 * dt * dt / std::sqrt(180.0 * n));
      for (const double count : bins) {
        CHECK(std::abs(count - n / n_bins) < 5.0 * std::sqrt(n * 0.1 * 0.9));
      }
      // Deterministic per key; a different telescope or reuse draws a different phase.
      const EventKey k{.seed = 9, .event = 4, .telescope = 1, .reuse = 0};
      CHECK(fadc_sampling_phase(k, dt) == fadc_sampling_phase(k, dt));
      // fadc_delay = (0.2 fadc_bins + 1.5) I + phase + photon_delay (fadc_bins = 120 here).
      CHECK_NEAR(fadc_delay(m, k), (0.2 * 120.0 + 1.5) * dt + fadc_sampling_phase(k, dt), 1e-12);
      CHECK(fadc_sampling_phase(EventKey{.seed = 9, .event = 4, .telescope = 2, .reuse = 0}, dt) !=
            fadc_sampling_phase(k, dt));
      CHECK(fadc_sampling_phase(EventKey{.seed = 9, .event = 4, .telescope = 1, .reuse = 1}, dt) !=
            fadc_sampling_phase(k, dt));
    }

    // Summed-pulse peak in the photon frame is unbiased over the clock phase. One PE at 5 ns, a
    // symmetric triangle pulse (peak at 0 ns, half width 2 ns) at 1 GHz, no noise or pedestal:
    // the centroid of the samples, each at its bin end (the shape is evaluated there),
    // estimates the photon-frame peak at 5 ns. The event's time origin is the PE time
    // minus fadc_delay (one PE is its own median), so the grid origin carries the phase. The mean
    // error over events is zero within 5 standard errors, and the grid origin averages to
    // 5 - fadc_delay (mean phase 0) + trace_start.
    {
      CameraModel m = camera_fixtures::hex7();
      m.spe.amplitude_pdf = Curve{.x = {0.999, 1.0, 1.001}, .y = {0.0, 1.0, 0.0}};
      m.electronics.sampling_rate = 1.0;
      m.electronics.trace_start = -10.0;
      m.electronics.trace_length = 40.0;
      m.electronics.n_samples = 30;
      m.electronics.gains.resize(1);
      GainChannel &g = m.electronics.gains[0];
      g.pulse_shape = Curve{.x = {-2.0, 0.0, 2.0}, .y = {0.0, 1.0, 0.0}};
      g.amplitude = 1000.0;
      g.pedestal = 0.0;
      g.noise = 0.0;
      g.max_signal = 65535.0;
      const SpeSampler sampler(m.spe.amplitude_pdf);
      const std::uint32_t pixel[] = {0};
      const double t_pe = 5.0;
      const double pe_time[] = {t_pe};
      constexpr int n_events = 4000;
      double sum_err = 0.0;
      double sum_err2 = 0.0;
      double sum_origin = 0.0;
      for (int i = 0; i < n_events; ++i) {
        const EventKey key{
            .seed = 77, .event = static_cast<std::uint32_t>(i), .telescope = 1, .reuse = 0};
        PixelPulses p;
        const double origin = t_pe - fadc_delay(m, key);
        build_pulses(m, sampler, pixel, pe_time, 1, key, false, origin, p);
        std::vector<std::uint16_t> s;
        digitize_samples(m, p, 0, 0, m.electronics.n_samples, key, s);
        double w = 0.0;
        double wt = 0.0;
        for (std::size_t k = 0; k < s.size(); ++k) {
          const double t_end = p.grid_origin + static_cast<double>(k + 1);
          w += static_cast<double>(s[k]);
          wt += static_cast<double>(s[k]) * t_end;
        }
        const double err = wt / w - t_pe;
        sum_err += err;
        sum_err2 += err * err;
        sum_origin += p.grid_origin;
      }
      const double n = n_events;
      const double mean_err = sum_err / n;
      const double sd_err = std::sqrt(std::max(0.0, sum_err2 / n - mean_err * mean_err));
      CHECK(sd_err > 0.0);
      CHECK(std::abs(mean_err) < 5.0 * sd_err / std::sqrt(n));
      CHECK(std::abs(mean_err) < 0.02); // quantisation of the PE phase is 1/80 ns at most
      const double mean_origin = t_pe - (0.2 * 40.0 + 1.5) + m.electronics.trace_start;
      CHECK(std::abs(sum_origin / n - mean_origin) < 5.0 / std::sqrt(12.0 * n));
    }
  });
}
