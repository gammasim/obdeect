// Contract tests of the electronics against independent references: the time-window helpers with
// exact expectations, pulse accumulation against a direct sum over the pulses, the SPE sampler
// against its inverse-CDF definition, the construction of the pulses of an event from the keyed
// random draws, and the digitization from the documented formula.

#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/curve.hpp"
#include "obdeect/camera/electronics.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace obdeect::camera;

namespace {

constexpr double nan = std::numeric_limits<double>::quiet_NaN();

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

// Time and gain helpers with exact expectations.
void window_helpers() {
  // Trapezoid rule on non-uniform nodes: 1 + 3 + 0.5.
  CHECK_NEAR(pulse_area(Curve{.x = {0.0, 1.0, 3.0, 4.0}, .y = {0.0, 2.0, 1.0, 0.0}}), 4.5, 1e-15);
  CHECK(pulse_area(Curve{}) == 0.0);
  CHECK(pulse_area(Curve{.x = {1.0}, .y = {5.0}}) == 0.0);
  // The NSB baseline is the product of its five factors.
  CHECK_NEAR(nsb_baseline(2.0, 3.0, 5.0, 7.0, 11.0), 2310.0, 1e-9);
  GainChannel g;
  g.amplitude = 2.0;
  CHECK_NEAR(nsb_baseline_per_sample(g, 3.0, 5.0, 7.0, 11.0), 2310.0, 1e-9);
  // The trigger window starts trigger_path_offset after the grid origin.
  Electronics e;
  e.trigger_path_offset = 7.0;
  CHECK_NEAR(trigger_window_start(e, 100.0), 107.0, 0.0);
  e.trigger_path_offset = -7.0;
  CHECK_NEAR(trigger_window_start(e, 100.0), 93.0, 0.0);
  // FADC delay: (0.2 trace bins + 1.5 + phase) intervals + photon delay; the phase is
  // (u - 1/2) intervals from the keyed draw.
  CameraModel m = camera_fixtures::hex7();
  m.electronics.sampling_rate = 2.0;
  m.electronics.trace_length = 120.0;
  m.electronics.photon_delay = 3.0;
  const EventKey key{.seed = 5, .event = 6, .telescope = 7, .reuse = 0};
  const double u = photon_uniforms(key, Stream::fadc_phase, 0)[0];
  CHECK_NEAR(fadc_sampling_phase(key, 0.5), (u - 0.5) * 0.5, 1e-15);
  CHECK_NEAR(fadc_delay(m, key), (0.2 * 240.0 + 1.5) * 0.5 + (u - 0.5) * 0.5 + 3.0, 1e-12);
  // NSB history: the longest pulse end (trigger path or any gain) plus one FADC interval.
  CameraModel w = camera_fixtures::hex7();
  w.trigger.pulse_shape = Curve{.x = {0.0, 12.0}, .y = {0.0, 1.0}};
  CHECK_NEAR(nsb_prehistory(w), 12.0 + 1.0, 1e-12);
  w.electronics.gains[1].pulse_shape = Curve{.x = {0.0, 20.0}, .y = {0.0, 1.0}};
  CHECK_NEAR(nsb_prehistory(w), 20.0 + 1.0, 1e-12);
  w.electronics.sampling_rate = 2.0;
  CHECK_NEAR(nsb_prehistory(w), 20.0 + 0.5, 1e-12);
  CHECK(pulse_end(Curve{}) == 0.0);
  // NSB window: from the earlier of the two windows less the history to the later end plus one
  // interval.
  CameraModel q = camera_fixtures::hex7();
  q.trigger.pulse_shape = Curve{.x = {0.0, 12.0}, .y = {0.0, 1.0}};
  q.electronics.trace_length = 120.0;
  q.electronics.trigger_path_offset = 5.0;
  NsbWindow window = nsb_window(q, 100.0);
  CHECK_NEAR(window.begin, 100.0 - 13.0, 1e-12);
  CHECK_NEAR(window.end, 105.0 + 120.0 + 1.0, 1e-12);
  q.electronics.trigger_path_offset = -5.0;
  window = nsb_window(q, 100.0);
  CHECK_NEAR(window.begin, 95.0 - 13.0, 1e-12);
  CHECK_NEAR(window.end, 100.0 + 120.0 + 1.0, 1e-12);
  q.electronics.sampling_rate = 2.0; // one interval is 0.5 ns
  window = nsb_window(q, 100.0);
  CHECK_NEAR(window.begin, 95.0 - 12.5, 1e-12);
  CHECK_NEAR(window.end, 100.0 + 120.0 + 0.5, 1e-12);
}

// The index of a readout window start on the FADC grid: it must lie on the grid to 1e-6 ns.
void grid_index() {
  for (const double rate : {0.5, 1.0, 2.0}) {
    Electronics e;
    e.sampling_rate = rate;
    const double interval = 1.0 / rate;
    CHECK(fadc_grid_index(e, 10.0, 10.0) == 0);
    CHECK(fadc_grid_index(e, 10.0, 10.0 + 7.0 * interval) == 7);
    CHECK(fadc_grid_index(e, 10.0, 10.0 + 7.0 * interval + 5e-7) == 7);
    CHECK(fadc_grid_index(e, 10.0, 10.0 + 7.0 * interval - 5e-7) == 7);
    CHECK(throws_with([&] { (void)fadc_grid_index(e, 10.0, 10.0 + 7.0 * interval + 2e-6); },
                      "not on the FADC grid"));
    CHECK(throws_with([&] { (void)fadc_grid_index(e, 10.0, 10.0 + 7.0 * interval - 2e-6); },
                      "not on the FADC grid"));
    CHECK(throws_with([&] { (void)fadc_grid_index(e, 10.0, 10.0 - interval); }, "not on the"));
    CHECK(throws_with([&] { (void)fadc_grid_index(e, 10.0, nan); }, "not on the"));
  }
}

// SPE sampler against the inverse CDF written out directly: the node i owns the bin between the
// midpoints to its neighbours (the outer bins extend by half a spacing), the mass of a bin is the
// pdf value times its width, and the amplitude is linear in the cumulative probability.
struct Reference {
  std::vector<double> edges, cdf;
  explicit Reference(const Curve &pdf) {
    std::size_t n = pdf.x.size();
    while (n > 2 && pdf.y[n - 1] == 0.0 && pdf.y[n - 2] == 0.0)
      --n;
    edges.push_back(pdf.x[0] - 0.5 * (pdf.x[1] - pdf.x[0]));
    for (std::size_t i = 1; i < n; ++i)
      edges.push_back(0.5 * (pdf.x[i - 1] + pdf.x[i]));
    edges.push_back(pdf.x[n - 1] + 0.5 * (pdf.x[n - 1] - pdf.x[n - 2]));
    std::vector<double> mass;
    double total = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      mass.push_back(std::max(0.0, pdf.y[i]) * (edges[i + 1] - edges[i]));
      total += mass.back();
    }
    double running = 0.0;
    cdf.push_back(0.0);
    for (std::size_t i = 0; i < n; ++i) {
      running += mass[i];
      cdf.push_back(running / total);
    }
    cdf.back() = 1.0;
  }
  double sample(double u) const {
    u = std::min(std::max(u, 0.0), 1.0);
    std::size_t hi = 1;
    while (hi + 1 < cdf.size() && cdf[hi] <= u)
      ++hi;
    const double lo_c = cdf[hi - 1], hi_c = cdf[hi];
    const double f = hi_c > lo_c ? (u - lo_c) / (hi_c - lo_c) : 0.0;
    return edges[hi - 1] + f * (edges[hi] - edges[hi - 1]);
  }
};

void spe_sampler() {
  const std::vector<Curve> pdfs{
      Curve{.x = {0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.0}},
      Curve{.x = {0.0, 0.5, 1.0, 1.5, 2.0, 2.5}, .y = {0.2, 1.0, 0.0, 0.7, 0.3, 0.0}},
      Curve{.x = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0}, .y = {0.0, 3.0, 1.0, 0.0, 0.0, 0.0}}, // zero tail
      Curve{.x = {0.0, 1.0}, .y = {1.0, 1.0}},
      Curve{.x = {0.0, 1.0, 2.0, 3.0}, .y = {-1e-12, 1.0, 0.5, -1e-12}}, // negligible negatives
      Curve{.x = {0.0, 0.5, 1.0}, .y = {0.2, 1.0, 0.6}},                 // non-zero last bin
      Curve{.x = {-3.0, -2.0, -1.0}, .y = {0.0, 1.0, 0.0}},              // negative amplitudes
      Curve{.x = {2.0, 4.0, 6.0, 8.0}, .y = {0.5, 1.0, 3.0, 1.0}},       // wide spacing
      Curve{.x = {0.0, 1.0, 2.0}, .y = {-3e-9, 4.0, 0.0}},               // tolerance 4e-9
  };
  for (const Curve &pdf : pdfs) {
    const SpeSampler sampler(pdf);
    const Reference reference(pdf);
    std::vector<double> us{0.0, 1.0, 1e-12, 1.0 - 1e-12, 0.5, -0.5, 1.5};
    for (const double c : reference.cdf) {
      us.push_back(c);
      us.push_back(std::nextafter(c, 0.0));
      us.push_back(std::nextafter(c, 1.0));
    }
    Lcg rng(3);
    for (int i = 0; i < 4000; ++i)
      us.push_back(rng.next());
    for (const double u : us)
      CHECK_NEAR(sampler.sample(u), reference.sample(u), 1e-12);
    double mean = 0.0;
    for (int k = 0; k < 10000; ++k)
      mean += reference.sample((k + 0.5) / 10000.0);
    CHECK_NEAR(sampler.mean(), mean / 10000.0, 1e-12);
  }
  // Clearly negative values (beyond 1e-9 of the peak) are rejected, tiny ones are read as zero.
  CHECK(throws_with([] { (void)SpeSampler(Curve{.x = {0.0, 1.0, 2.0}, .y = {-1e-8, 1.0, 0.0}}); },
                    "must not be negative"));
  CHECK(throws_with([] { (void)SpeSampler(Curve{.x = {0.0, 1.0, 2.0}, .y = {-2e-9, 1.0, 0.0}}); },
                    "must not be negative"));
  (void)SpeSampler(Curve{.x = {0.0, 1.0, 2.0}, .y = {-5e-10, 1.0, 0.0}});
  // The negligible bound is relative to the peak.
  CHECK(throws_with([] { (void)SpeSampler(Curve{.x = {0.0, 1.0, 2.0}, .y = {-5e-9, 4.0, 0.0}}); },
                    "must not be negative"));
  // Pulses that are zero beyond the second node leave a table of two nodes.
  (void)SpeSampler(Curve{.x = {0.0, 1.0, 2.0, 3.0}, .y = {0.0, 1.0, 0.0, 0.0}});
  CHECK(throws_with([] { (void)SpeSampler(Curve{.x = {0.0, 1.0, 2.0}, .y = {0.0, 0.0, 0.0}}); },
                    "positive integral"));
  CHECK(throws_with([] { (void)SpeSampler(Curve{.x = {0.0, 1.0}, .y = {0.0, 0.0}}); },
                    "positive integral"));
}

// The onset of the discriminator shape does not depend on the scale of the shape.
void onset_scale_invariance() {
  const Curve bump{.x = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0},
                   .y = {0.0, 0.0, 0.04, 0.5, 1.0, 0.5, 0.0}};
  const double reference = discriminator_shape_onset(SplineCurve(bump), 0.25);
  CHECK_NEAR(reference, 0.5, 1e-12);
  for (const double scale : {1e-2, 4.0, 250.0}) {
    Curve scaled = bump;
    for (double &y : scaled.y)
      y *= scale;
    CHECK_NEAR(discriminator_shape_onset(SplineCurve(scaled), 0.25), reference, 1e-12);
  }
  // A shape without a positive peak has no onset.
  CHECK(throws_with(
      [] {
        (void)discriminator_shape_onset(
            SplineCurve(Curve{.x = {2.0, 3.0, 4.0, 5.0}, .y = {0.0, 0.0, 0.0, 0.0}}), 0.25);
      },
      "positive peak"));
}

PixelPulses random_pulses(Lcg &rng, const std::vector<std::size_t> &counts, double t_low,
                          double t_high) {
  PixelPulses p;
  p.offsets.push_back(0);
  for (const std::size_t n : counts) {
    for (std::size_t i = 0; i < n; ++i) {
      p.time.push_back(t_low + (t_high - t_low) * rng.next());
      p.amplitude.push_back(0.1 + 2.0 * rng.next());
      p.is_nsb.push_back(0);
    }
    p.offsets.push_back(static_cast<std::uint32_t>(p.time.size()));
  }
  return p;
}

// Pulse accumulation against a direct sum, with and without the tabulated kernels and the support
// search, for pixels with no, a few and many pulses, and for non-finite amplitudes.
void accumulation(const Curve &shape, double interval) {
  Lcg rng(11);
  const SplineCurve spline(shape);
  constexpr double origin = -20.0, scale = 1.3;
  constexpr std::size_t n = 100;
  const double t0 = origin + 10.0 * interval;
  PixelPulses pulses = random_pulses(rng, {40, 0, 3, 200}, -30.0, 130.0);
  // Pixel 2 holds three pulses at known places: one inside the window, one before it and one after.
  pulses.time[40] = 3.3;
  pulses.time[41] = -60.0;
  pulses.time[42] = 400.0;
  const FadcKernel fadc_kernel(shape, shape.x.front(), shape.x.back(), interval, origin, t0, 40);
  CHECK(fadc_kernel.valid);
  const double onset = discriminator_shape_onset(spline, interval / 4.0);
  const double dt = interval / 4.0;
  constexpr std::size_t n_disc = 400;
  const double t0_disc = origin + 10.0 * interval;
  const double plain_dt = 0.7 * interval;
  const DiscriminatorKernel disc_kernel(spline, spline.nodes.x.front(), spline.nodes.x.back(),
                                        onset, origin, interval, t0_disc, dt);
  CHECK(disc_kernel.valid);
  for (std::uint32_t pixel = 0; pixel < 4; ++pixel) {
    // FADC: sample k takes the shape at the end of its bin, relative to the PE time on the phase
    // grid.
    std::vector<double> want(n, 0.0);
    for (std::uint32_t j = pulses.offsets[pixel]; j < pulses.offsets[pixel + 1]; ++j) {
      const double tq = fadc_phase_time(pulses.time[j], origin, interval);
      for (std::size_t k = 0; k < n; ++k)
        want[k] += pulses.amplitude[j] * scale *
                   shape.at((t0 + static_cast<double>(k + 1) * interval) - tq);
    }
    const auto check = [&](const std::vector<double> &got, const std::vector<double> &ref,
                           double tolerance) {
      for (std::size_t k = 0; k < ref.size(); ++k)
        CHECK_NEAR(got[k], ref[k], tolerance);
    };
    std::vector<double> got(n, -1.0);
    accumulate_fadc_pulses(pulses, pixel, shape, scale, origin, interval, t0, n, got.data());
    check(got, want, 1e-12);
    detail::accumulate_fadc_pulses<true>(pulses, pixel, shape, scale, origin, interval, t0, n,
                                         got.data());
    check(got, want, 1e-12);
    detail::accumulate_fadc_pulses<false>(pulses, pixel, shape, scale, origin, interval, t0, n,
                                          got.data(), &fadc_kernel);
    check(got, want, 1e-9);
    detail::accumulate_fadc_pulses<true>(pulses, pixel, shape, scale, origin, interval, t0, n,
                                         got.data(), &fadc_kernel);
    check(got, want, 1e-9);
    // Discriminator: the pulse starts at the FADC bin that holds the PE.
    std::vector<double> want_disc(n_disc, 0.0);
    for (std::uint32_t j = pulses.offsets[pixel]; j < pulses.offsets[pixel + 1]; ++j) {
      const double bin_start = origin + std::floor((pulses.time[j] - origin) / interval) * interval;
      for (std::size_t k = 0; k < n_disc; ++k)
        want_disc[k] += pulses.amplitude[j] * scale *
                        spline.at((t0_disc + static_cast<double>(k) * dt) - bin_start + onset);
    }
    std::vector<double> got_disc(n_disc, -1.0);
    accumulate_discriminator_pulses(pulses, pixel, spline, onset, scale, origin, interval, t0_disc,
                                    dt, n_disc, got_disc.data());
    check(got_disc, want_disc, 1e-12);
    accumulate_discriminator_pulses(pulses, pixel, spline, onset, scale, origin, interval, t0_disc,
                                    dt, n_disc, got_disc.data(), &disc_kernel);
    check(got_disc, want_disc, 1e-9);
    // The generic accumulation: point sampling at t0 + k dt.
    std::vector<double> want_plain(n, 0.0);
    for (std::uint32_t j = pulses.offsets[pixel]; j < pulses.offsets[pixel + 1]; ++j)
      for (std::size_t k = 0; k < n; ++k)
        want_plain[k] += pulses.amplitude[j] * scale *
                         shape.at(t0 + static_cast<double>(k) * plain_dt - pulses.time[j]);
    std::vector<double> got_plain(n, -1.0);
    accumulate_pulses(pulses, pixel, shape, scale, t0, plain_dt, n, got_plain.data());
    check(got_plain, want_plain, 1e-12);
  }
  // A kernel built for another interval is not used: the result is the direct one.
  {
    const double other = 2.0 * interval;
    std::vector<double> want(n, 0.0), got(n, 0.0);
    const double other_t0 = origin + 5.0 * other;
    for (std::uint32_t j = pulses.offsets[3]; j < pulses.offsets[4]; ++j) {
      const double tq = fadc_phase_time(pulses.time[j], origin, other);
      for (std::size_t k = 0; k < n; ++k)
        want[k] += pulses.amplitude[j] * scale *
                   shape.at((other_t0 + static_cast<double>(k + 1) * other) - tq);
    }
    detail::accumulate_fadc_pulses<false>(pulses, 3, shape, scale, origin, other, other_t0, n,
                                          got.data(), &fadc_kernel);
    for (std::size_t k = 0; k < n; ++k)
      CHECK_NEAR(got[k], want[k], 1e-12);
    std::vector<double> want_disc(n_disc, 0.0), got_disc(n_disc, 0.0);
    const double dt_other = other / 4.0;
    for (std::uint32_t j = pulses.offsets[3]; j < pulses.offsets[4]; ++j) {
      const double bin_start = origin + std::floor((pulses.time[j] - origin) / other) * other;
      for (std::size_t k = 0; k < n_disc; ++k)
        want_disc[k] +=
            pulses.amplitude[j] * scale *
            spline.at((other_t0 + static_cast<double>(k) * dt_other) - bin_start + onset);
    }
    accumulate_discriminator_pulses(pulses, 3, spline, onset, scale, origin, other, other_t0,
                                    dt_other, n_disc, got_disc.data(), &disc_kernel);
    for (std::size_t k = 0; k < n_disc; ++k)
      CHECK_NEAR(got_disc[k], want_disc[k], 1e-12);
  }
  // A pulse with a non-finite amplitude makes the whole window NaN, also outside its support.
  PixelPulses bad = random_pulses(rng, {1}, 50.0, 51.0);
  bad.amplitude[0] = nan;
  std::vector<double> out(n, 0.0);
  detail::accumulate_fadc_pulses<true>(bad, 0, shape, 1.0, origin, interval, t0, n, out.data());
  for (const double v : out)
    CHECK(std::isnan(v));
  detail::accumulate_fadc_pulses<true>(bad, 0, shape, 1.0, origin, interval, t0, n, out.data(),
                                       &fadc_kernel);
  for (const double v : out)
    CHECK(std::isnan(v));
  std::vector<double> disc(n_disc, 0.0);
  accumulate_discriminator_pulses(bad, 0, spline, onset, 1.0, origin, interval, t0_disc, dt, n_disc,
                                  disc.data());
  for (const double v : disc)
    CHECK(std::isnan(v));
  accumulate_discriminator_pulses(bad, 0, spline, onset, 1.0, origin, interval, t0_disc, dt, n_disc,
                                  disc.data(), &disc_kernel);
  for (const double v : disc)
    CHECK(std::isnan(v));
  // Invalid arguments.
  CHECK(throws_with([&] { accumulate_pulses(pulses, 0, shape, 1.0, t0, 0.0, n, out.data()); },
                    "dt must be > 0"));
  CHECK(throws_with([&] { accumulate_pulses(pulses, 4, shape, 1.0, t0, 1.0, n, out.data()); },
                    "pixel outside"));
  CHECK(throws_with(
      [&] { accumulate_fadc_pulses(pulses, 0, shape, 1.0, origin, 0.0, t0, n, out.data()); },
      "interval must be > 0"));
  CHECK(throws_with(
      [&] { accumulate_fadc_pulses(pulses, 4, shape, 1.0, origin, interval, t0, n, out.data()); },
      "pixel outside"));
  CHECK(throws_with(
      [&] {
        accumulate_discriminator_pulses(pulses, 0, spline, onset, 1.0, origin, interval, t0_disc,
                                        0.0, n_disc, disc.data());
      },
      "must be > 0"));
  CHECK(throws_with(
      [&] {
        accumulate_discriminator_pulses(pulses, 0, spline, onset, 1.0, origin, 0.0, t0_disc, dt,
                                        n_disc, disc.data());
      },
      "must be > 0"));
  CHECK(throws_with(
      [&] {
        accumulate_discriminator_pulses(pulses, 4, spline, onset, 1.0, origin, interval, t0_disc,
                                        dt, n_disc, disc.data());
      },
      "pixel outside"));
}

// Pulses of an event from the keyed random draws: the amplitude of a primary photoelectron is
// the sampler at the keyed draw of its rank within the pixel times gain and saturation, its time
// is the input time plus a per-pixel transit offset plus a keyed jitter; NSB arrives as a Poisson
// process in the NSB window with keyed gaps and amplitudes.
void building_pulses() {
  CameraModel m = camera_fixtures::hex7();
  m.pixels.gain_scale[2] = 1.25;
  m.pixels.time_offset[3] = 0.7;
  m.pixels.enabled[5] = 0;
  for (std::size_t p = 0; p < 7; ++p)
    m.pixels.nsb_rate[p] = 0.25 + 0.05 * static_cast<double>(p);
  m.detection.collection_efficiency = 0.8;
  m.pixels.qe_scale[4] = 1.5;
  m.detection.pixel_cells = 10;
  m.spe.time_jitter = 0.3;
  m.variations.transit_time_sigma = 0.2;
  m.electronics.trace_start = -20.0;
  m.validate();
  const SpeSampler spe(m.spe.amplitude_pdf);
  const SpeSampler nsb_spe(Curve{.x = {0.0, 1.0, 2.0, 3.0}, .y = {0.0, 0.5, 1.0, 0.0}});
  const EventKey key{.seed = 99, .event = 4, .telescope = 2, .reuse = 0};
  const std::vector<std::uint32_t> pe_pixel{2, 4, 2, 2, 1, 5, 4, 2, 2, 2, 2, 2, 2};
  std::vector<double> pe_time;
  for (std::size_t i = 0; i < pe_pixel.size(); ++i)
    pe_time.push_back(10.0 + 3.0 * static_cast<double>(i));

  PixelPulses with, without;
  build_pulses(m, spe, nsb_spe, pe_pixel.data(), pe_time.data(), pe_pixel.size(), key, true, 50.0,
               with);
  build_pulses(m, spe, nsb_spe, pe_pixel.data(), pe_time.data(), pe_pixel.size(), key, false, 50.0,
               without);
  CHECK(with.nsb_included && !without.nsb_included);
  CHECK_NEAR(with.signal_spe_mean, spe.mean(), 0.0);
  CHECK_NEAR(with.time_origin, 50.0, 0.0);
  CHECK_NEAR(with.grid_origin, 30.0, 0.0);
  CHECK(with.offsets.size() == 8 && without.offsets.size() == 8);
  const NsbWindow window = nsb_window(m, with.grid_origin);
  std::size_t total_nsb = 0;
  for (std::uint32_t p = 0; p < 7; ++p) {
    // Primary pulses come first, in input order; a pixel is disabled: no pulses at all.
    std::vector<std::size_t> mine;
    for (std::size_t i = 0; i < pe_pixel.size(); ++i)
      if (pe_pixel[i] == p)
        mine.push_back(i);
    if (p == 5) {
      CHECK(with.offsets[5] == with.offsets[6]);
      CHECK(without.offsets[5] == without.offsets[6]);
      continue;
    }
    const double saturation =
        mine.size() > 1 ? std::exp(-static_cast<double>(mine.size() - 1) / 10.0) : 1.0;
    CHECK_NEAR(with.saturation[p], saturation, 1e-15);
    const double gain = m.pixels.gain_scale[p] * saturation;
    const double transit =
        mine.empty() ? 0.0
                     : 0.2 * detail::gaussian(pixel_uniforms(key, Stream::transit_random, p, 0));
    for (std::size_t r = 0; r < mine.size(); ++r) {
      const std::size_t j = with.offsets[p] + r;
      CHECK(with.is_nsb[j] == 0);
      CHECK_NEAR(with.amplitude[j],
                 spe.sample(pixel_uniforms(key, Stream::spe_amplitude, p, r)[0]) * gain, 1e-14);
      CHECK_NEAR(with.time[j],
                 pe_time[mine[r]] + transit +
                     0.3 * detail::gaussian(pixel_uniforms(key, Stream::jitter, p, r)),
                 1e-12);
      // The same primary pulses without NSB.
      CHECK_NEAR(without.amplitude[without.offsets[p] + r], with.amplitude[j], 0.0);
      CHECK_NEAR(without.time[without.offsets[p] + r], with.time[j], 0.0);
    }
    CHECK(without.offsets[p + 1] - without.offsets[p] == mine.size());
    // NSB: Poisson arrivals from the start of the window with keyed gaps.
    const double rate = m.pixels.nsb_rate[p] * 0.8 * m.pixels.qe_scale[p];
    double arrival = window.begin;
    std::size_t index = with.offsets[p] + mine.size();
    for (std::uint64_t j = 0;; ++j) {
      arrival += -std::log(pixel_uniforms(key, Stream::nsb, p, j)[0]) / rate;
      if (!(arrival < window.end))
        break;
      CHECK(index < with.offsets[p + 1]);
      CHECK(with.is_nsb[index] == 1);
      const std::uint64_t draw = detail::nsb_offset + j;
      CHECK_NEAR(with.amplitude[index],
                 nsb_spe.sample(pixel_uniforms(key, Stream::spe_amplitude, p, draw)[0]) * gain,
                 1e-14);
      CHECK_NEAR(with.time[index],
                 arrival + m.pixels.time_offset[p] +
                     0.3 * detail::gaussian(pixel_uniforms(key, Stream::jitter, p, draw)),
                 1e-12);
      ++index;
      ++total_nsb;
    }
    CHECK(index == with.offsets[p + 1]);
  }
  CHECK(total_nsb > 200);
  // A pixel's draws do not depend on the other pixels: leave out all PEs but those of pixel 2.
  {
    std::vector<std::uint32_t> only_pixel;
    std::vector<double> only_time;
    for (std::size_t i = 0; i < pe_pixel.size(); ++i)
      if (pe_pixel[i] == 2) {
        only_pixel.push_back(2);
        only_time.push_back(pe_time[i]);
      }
    PixelPulses one;
    build_pulses(m, spe, nsb_spe, only_pixel.data(), only_time.data(), only_pixel.size(), key, true,
                 50.0, one);
    const std::uint32_t count = one.offsets[3] - one.offsets[2];
    CHECK(count == with.offsets[3] - with.offsets[2]);
    for (std::uint32_t r = 0; r < count; ++r) {
      CHECK_NEAR(one.time[one.offsets[2] + r], with.time[with.offsets[2] + r], 0.0);
      CHECK_NEAR(one.amplitude[one.offsets[2] + r], with.amplitude[with.offsets[2] + r], 0.0);
    }
  }
  // Without cells there is no saturation, and a single PE does not saturate.
  m.detection.pixel_cells = 0;
  PixelPulses unsaturated;
  build_pulses(m, spe, nsb_spe, pe_pixel.data(), pe_time.data(), pe_pixel.size(), key, false, 50.0,
               unsaturated);
  CHECK_NEAR(unsaturated.saturation[2], 1.0, 0.0);
  // Errors.
  PixelPulses scratch;
  const std::uint32_t bad_pixel = 7;
  const double bad_time = 1.0;
  CHECK(throws_with(
      [&] { build_pulses(m, spe, nsb_spe, &bad_pixel, &bad_time, 1, key, false, 0.0, scratch); },
      "out of range"));
  CHECK(throws_with(
      [&] { build_pulses(m, spe, nsb_spe, nullptr, nullptr, 1, key, false, 0.0, scratch); },
      "arrays missing"));
  m.spe.amplitude_pdf_nsb = Curve{.x = {0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.0}};
  CHECK(throws_with([&] { build_pulses(m, spe, nullptr, nullptr, 0, key, false, 0.0, scratch); },
                    "amplitude_pdf_nsb"));
}

// Digitization from the documented formula: pedestal (plus the event and per-pixel offsets) plus
// the sensitivity times the corrected signal and noise, rounded and clipped to the full scale.
void digitizing() {
  CameraModel m = camera_fixtures::hex7();
  m.electronics.sampling_rate = 2.0; // an interval of 0.5 ns
  m.trigger.time_step = 0.125;
  m.electronics.trace_length = 60.0;
  m.electronics.trace_start = -20.0;
  m.detection.pixel_cells = 20; // saturation exp(-(n - 1) / 20) of a pixel with n PEs
  m.electronics.gains[1].noise = 1.5;
  m.electronics.gains[1].max_signal = 120.7;
  m.electronics.gains[1].pedestal = 30.0;
  m.electronics.gains[1].amplitude = 4.0;
  m.pixels.enabled[3] = 0;
  m.pixels.gain_scale[2] = 1.1;
  for (std::size_t p = 0; p < 7; ++p)
    m.pixels.nsb_rate[p] = 0.02 * static_cast<double>(p + 1);
  m.pixels.pedestal_offset = {std::vector<double>(7, 0.0), std::vector<double>(7, 0.0)};
  m.pixels.sensitivity = {{}, std::vector<double>(7, 1.0)};
  m.pixels.readout_gain_correction = {{}, std::vector<double>(7, 1.0)};
  for (std::size_t p = 0; p < 7; ++p) {
    m.pixels.pedestal_offset[1][p] = -3.0 + 1.0 * static_cast<double>(p);
    m.pixels.sensitivity[1][p] = 0.9 + 0.03 * static_cast<double>(p);
    m.pixels.readout_gain_correction[1][p] = 1.2 - 0.05 * static_cast<double>(p);
  }
  m.variations.pedestal_event_sigma = {0.0, 2.0};
  m.electronics.fadc_ac_coupled = true;
  m.validate();
  const SpeSampler spe(m.spe.amplitude_pdf);
  const EventKey key{.seed = 8, .event = 3, .telescope = 1, .reuse = 0};
  std::vector<std::uint32_t> pe_pixel;
  std::vector<double> pe_time;
  Lcg rng(5);
  for (int i = 0; i < 60; ++i) {
    pe_pixel.push_back(static_cast<std::uint32_t>(rng.next() * 7));
    pe_time.push_back(-5.0 + 40.0 * rng.next());
  }
  PixelPulses pulses;
  build_pulses(m, spe, pe_pixel.data(), pe_time.data(), pe_pixel.size(), key, true, 0.0, pulses);
  for (const std::size_t gain : {std::size_t{0}, std::size_t{1}}) {
    for (const std::uint64_t first : {std::uint64_t{0}, std::uint64_t{7}}) {
      constexpr std::size_t n = 50;
      std::vector<std::uint16_t> samples;
      digitize_samples(m, pulses, gain, first, n, key, samples);
      const GainChannel &g = m.electronics.gains[gain];
      const double dt = 0.5, t0 = pulses.grid_origin + static_cast<double>(first) * dt;
      const double event_offset =
          gain == 1 ? 2.0 * detail::gaussian(pixel_uniforms(key, Stream::pedestal_event, 0, 1))
                    : 0.0;
      const double area = pulse_area(g.pulse_shape);
      CHECK(samples.size() == 7 * n);
      for (std::uint32_t p = 0; p < 7; ++p) {
        std::vector<double> signal(n, 0.0);
        double baseline = 0.0;
        if (m.pixels.enabled[p] != 0) {
          accumulate_fadc_pulses(pulses, p, g.pulse_shape, g.amplitude, pulses.grid_origin, dt, t0,
                                 n, signal.data());
          baseline = g.amplitude * pulses.signal_spe_mean * m.pixels.gain_scale[p] *
                     pulses.saturation_of(p) * m.pixels.nsb_rate[p] * area;
        }
        const double sensitivity = gain == 1 ? m.pixels.sensitivity[1][p] : 1.0;
        const double correction = gain == 1 ? m.pixels.readout_gain_correction[1][p] : 1.0;
        const double base =
            g.pedestal + event_offset + (gain == 1 ? m.pixels.pedestal_offset[1][p] : 0.0);
        for (std::size_t k = 0; k < n; ++k) {
          double raw = (signal[k] - baseline) * correction;
          if (g.noise > 0.0)
            raw += g.noise * detail::gaussian(pixel_uniforms(
                                 key, Stream::noise, p,
                                 (static_cast<std::uint64_t>(gain) << 20) + first + k));
          const double v = std::min(std::max(std::round(base + sensitivity * raw), 0.0),
                                    std::floor(g.max_signal));
          CHECK_NEAR(static_cast<double>(samples[p * n + k]), v, 0.0);
        }
      }
    }
  }
  // The noise of a sample is keyed by its absolute grid index: overlapping windows agree.
  {
    std::vector<std::uint16_t> a, b;
    digitize_samples(m, pulses, 1, 0, 30, key, a);
    digitize_samples(m, pulses, 1, 10, 20, key, b);
    for (std::size_t p = 0; p < 7; ++p)
      for (std::size_t k = 0; k < 20; ++k)
        CHECK(a[p * 30 + 10 + k] == b[p * 20 + k]);
  }
  // digitize() takes the window start in ns and checks that it is on the grid.
  {
    std::vector<std::uint16_t> a, b;
    m.electronics.n_samples = 30;
    digitize(m, pulses, 1, pulses.grid_origin + 2.0, key, a);
    digitize_samples(m, pulses, 1, 4, 30, key, b);
    CHECK(a == b);
    CHECK(throws_with([&] { digitize(m, pulses, 1, pulses.grid_origin + 2.25, key, a); },
                      "not on the FADC grid"));
  }
  // Limits: the 20-bit sample index, the gain index, the full scale and the camera match.
  {
    std::vector<std::uint16_t> s;
    const std::uint64_t top = std::uint64_t{1} << 20;
    digitize_samples(m, pulses, 0, top - 4, 4, key, s);
    CHECK(throws_with([&] { digitize_samples(m, pulses, 0, top - 3, 4, key, s); }, "2^20"));
    CHECK(throws_with([&] { digitize_samples(m, pulses, 2, 0, 4, key, s); }, "gain index"));
    CameraModel big = m;
    big.electronics.gains[0].max_signal = 65535.0;
    digitize_samples(big, pulses, 0, 0, 4, key, s);
    big.electronics.gains[0].max_signal = 65535.5;
    CHECK(throws_with([&] { digitize_samples(big, pulses, 0, 0, 4, key, s); }, "65535"));
    PixelPulses short_pulses = pulses;
    short_pulses.offsets.pop_back();
    CHECK(throws_with([&] { digitize_samples(m, short_pulses, 0, 0, 4, key, s); }, "do not match"));
  }
  // The integrated signal over a window minus the pedestal.
  const std::uint16_t row[] = {10, 20, 30, 40, 50};
  CHECK_NEAR(adc_sum(row, 1, 3, 2.5), 90.0 - 7.5, 1e-12);
  CHECK_NEAR(adc_sum(row, 0, 5, 0.0), 150.0, 1e-12);
}

// A triangular pulse becomes a plateau at 4 p.e. At 3 p.e. its second sample
// is halfway between the two templates. No extra factor of illumination applies.
void nonlinear_response() {
  CameraModel m = camera_fixtures::hex7();
  auto &g = m.electronics.gains.front();
  g.pulse_shape = Curve{{0, 1, 2, 3}, {0, 1, 0, 0}};
  const auto linear = m;
  g.response_templates = {{2, {{0, 1, 2, 3}, {0, 2, 0, 0}}}, {4, {{0, 1, 2, 3}, {0, 2, 2, 0}}}};
  m.validate();
  PixelPulses p;
  p.offsets = {0, 2, 2, 2, 2, 2, 2, 2};
  p.time = {0, 0};
  p.amplitude = {1, 1};
  p.is_nsb = {0, 0};
  const auto samples = [&](const CameraModel &model, std::size_t gain = 0, std::size_t first = 0) {
    std::vector<std::uint16_t> out;
    digitize_samples(model, p, gain, first, 8, EventKey{}, out);
    out.resize(8);
    return out;
  };
  CHECK(samples(m) == samples(linear));
  p.amplitude = {1, 2};
  CHECK(samples(m)[0] == 420);
  CHECK(samples(m)[1] == 410);
  CHECK(samples(m, 1) == samples(linear, 1));
  CHECK(samples(m, 0, 1)[0] == samples(m)[1]);
  // Separated pulses stay linear even when their total exceeds the onset.
  p.time[1] = 4;
  CHECK(samples(m) == samples(linear));
  p.time[1] = 0;
  p.amplitude = {2, 2};
  const auto plateau = samples(m);
  CHECK(plateau[0] == 420);
  CHECK(plateau[1] == 420);
  p.amplitude = {10, 10};
  CHECK(samples(m) == plateau);
  p.is_nsb[1] = 1;
  CHECK(samples(m)[0] == 519);
  CHECK(samples(m)[1] == 421);
  g.max_signal = 450;
  CHECK(samples(m)[0] == 450);

  // The stochastic jitter remains available for the linear and discriminator paths.
  m.spe.time_jitter = 0.7;
  const SpeSampler spe(m.spe.amplitude_pdf);
  const std::vector<std::uint32_t> pixels(100, 0);
  const std::vector<double> times(100, 0);
  build_pulses(m, spe, pixels.data(), times.data(), times.size(), EventKey{}, false, 20, p);
  CHECK(p.arrival_time == times);
  CHECK(p.time != times);
  CHECK(samples(m) == plateau);
  build_pulses(linear, spe, pixels.data(), times.data(), times.size(), EventKey{}, false, 20, p);
  CHECK(p.arrival_time.empty());
}

void local_bunches() {
  CameraModel m = camera_fixtures::hex7();
  auto &g = m.electronics.gains.front();
  g.pulse_shape = Curve{{0, 1, 2, 3}, {0, 1, 0, 0}};
  const auto linear = m;
  g.response_templates = {{2, {{0, 1, 2, 3}, {0, 2, 0, 0}}}, {4, {{0, 1, 2, 3}, {0, 2, 2, 0}}}};
  m.electronics.saturation_grouping_window_ns = 1;
  m.validate();
  PixelPulses p;
  const auto read = [&](const CameraModel &model, std::size_t gain = 0, std::size_t first = 0) {
    p.offsets.assign(8, static_cast<std::uint32_t>(p.time.size()));
    p.offsets[0] = 0;
    std::vector<std::uint16_t> out;
    digitize_samples(model, p, gain, first, 12, EventKey{}, out);
    out.resize(12);
    return out;
  };

  // No bunch reaches threshold, even though their combined amplitude exceeds it.
  p.time = {0, 1, 4};
  p.amplitude = {1, 1, 1};
  CHECK(read(m) == read(linear));

  // The bright bunch uses its pre-jitter time. The weak pulses keep their jitter.
  p.time = {5, 1, 8};
  p.arrival_time = {4, 0, 9};
  p.amplitude = {3, 1, 1};
  const auto mixed = read(m);
  CHECK(mixed[1] == 410);
  CHECK(mixed[4] == 420);
  CHECK(mixed[5] == 410);
  CHECK(mixed[8] == 410);
  CHECK(read(m, 1) == read(linear, 1));
  CHECK(read(m, 0, 5)[0] == mixed[5]);

  // Three bunches. Two are exactly one window apart and overlap on the plateau.
  p.arrival_time.clear();
  p.time = {1, 6, 0};
  p.amplitude = {4, 3, 8};
  const auto three = read(m);
  CHECK(three[0] == 420);
  CHECK(three[1] == 420);
  CHECK(three[2] == 420);
  CHECK(three[6] == 420);
  CHECK(three[7] == 410);
  p.time = {0, 1, 6};
  p.amplitude = {8, 4, 3};
  CHECK(read(m) == three);
  // Widening the window merges the first two bunches at (8 * 0 + 4 * 1) / 12 ns.
  auto wider = m;
  wider.electronics.saturation_grouping_window_ns = 1.5;
  CHECK(read(wider)[0] == 413);
  CHECK(read(wider)[6] == three[6]);

  // The brightest window is the later pair. Its centre is 0.75 + 3/4 * 0.5 ns.
  p.time = {0, 0.75, 1.25};
  p.amplitude = {0.5, 1, 3};
  const auto weighted = read(m);
  CHECK(weighted[0] == 405);
  CHECK(weighted[1] == 417);
  CHECK(weighted[2] == 420);
  CHECK(weighted[3] == 403);

  // Equality uses the first template, even if jitter moved the individual pulse.
  p.time = {2, 0};
  p.arrival_time = {0, 0};
  p.amplitude = {2, 1};
  p.is_nsb = {0, 1};
  CHECK(read(m)[0] == 430);
  CHECK(read(m)[1] == 400);
  CHECK(read(m)[2] == 400);
}

// Separate windows must change the partition even for identical arrival times.
void gain_specific_bunches() {
  CameraModel m = camera_fixtures::hex7();
  auto &hg = m.electronics.gains[0];
  auto &lg = m.electronics.gains[1];
  hg.pulse_shape = lg.pulse_shape = Curve{{0, 1, 2}, {0, 1, 0}};
  hg.amplitude = lg.amplitude = 1;
  hg.pedestal = lg.pedestal = 0;
  hg.saturation_grouping_window_ns = 2.27;
  lg.saturation_grouping_window_ns = 3.25;
  hg.response_templates = {{100, {{0, 1, 2}, {0, 100, 0}}}, {1000, {{0, 1, 2}, {0, 200, 0}}}};
  lg.response_templates = {{2000, {{0, 1, 2}, {0, 1000, 0}}}, {4000, {{0, 1, 2}, {0, 2000, 0}}}};
  m.validate();
  PixelPulses p;
  p.offsets = {0, 3, 3, 3, 3, 3, 3, 3};
  p.time = {0, 20, 25};
  p.amplitude = {20, 3000, 500};
  const auto read = [&](std::size_t gain) {
    std::vector<std::uint16_t> out;
    digitize_samples(m, p, gain, 0, 30, EventKey{}, out);
    out.resize(30);
    return out;
  };
  const auto separate = read(1);
  CHECK(separate[0] == 20);
  CHECK(separate[20] == 1481); // 1500 at a phase offset of 0.0125 ns
  CHECK(separate[25] == 494);  // 500 p.e. remains linear in low gain
  CHECK(read(0)[25] == 143);
  p.time[2] = 23;
  const auto high = read(0);
  const auto low = read(1);
  CHECK(high[20] == 198);
  CHECK(high[23] == 143);
  CHECK(low[0] == 20);
  // 3500 p.e. at 20 + 3/7 ns, placed at the phase midpoint 20.4375 ns.
  CHECK(low[20] == 984);
  CHECK(low[21] == 766);
  CHECK(low[23] == 0);
  lg.saturation_grouping_window_ns = 2.27;
  CHECK(read(0) == high);
  CHECK(read(1)[23] == 494);
}

// Without NSB expectation or sensitivity, a lone pedestal channel digitizes to the pedestal.
void pedestal_only() {
  CameraModel m = camera_fixtures::hex7();
  m.electronics.gains[0].noise = 0.0;
  m.electronics.gains[0].pedestal = 123.4;
  const SpeSampler spe(m.spe.amplitude_pdf);
  const EventKey key{};
  PixelPulses pulses;
  build_pulses(m, spe, nullptr, nullptr, 0, key, false, 0.0, pulses);
  std::vector<std::uint16_t> samples;
  digitize_samples(m, pulses, 0, 0, 16, key, samples);
  for (const std::uint16_t v : samples)
    CHECK(v == 123);
  m.electronics.gains[0].pedestal = 123.6;
  digitize_samples(m, pulses, 0, 0, 16, key, samples);
  for (const std::uint16_t v : samples)
    CHECK(v == 124);
  m.electronics.gains[0].pedestal = -50.0; // clipped at zero
  digitize_samples(m, pulses, 0, 0, 16, key, samples);
  for (const std::uint16_t v : samples)
    CHECK(v == 0);
}

} // namespace

int main() {
  return run_checks([] {
    window_helpers();
    grid_index();
    spe_sampler();
    accumulation(camera_fixtures::test_pulse(), 1.0); // support 0 to 8 ns
    // A support that starts before zero: the kernels tabulate offsets from before the pulse.
    Curve wide;
    for (int i = 0; i <= 14; ++i) {
      const double x = -3.7 + 0.7 * i;
      wide.x.push_back(x);
      wide.y.push_back(std::exp(-0.5 * (x - 1.0) * (x - 1.0) / 2.25));
    }
    accumulation(wide, 1.3);
    onset_scale_invariance();
    building_pulses();
    digitizing();
    nonlinear_response();
    local_bunches();
    gain_specific_bunches();
    pedestal_only();
  });
}
