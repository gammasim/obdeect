#pragma once

// Electronics kernels of the camera: primary photoelectrons and night-sky background (NSB) to
// per-pixel pulses, pulses to FADC samples, and integrated ADC sums. Units: times ns, amplitudes
// in units of the mean single-photoelectron (SPE) amplitude, rates GHz (per ns), signals counts.
//
// Random-number identities (all keyed by EventKey, see random.hpp):
//   primary PE k of pixel p:  pixel_uniforms(key, spe_amplitude, p, k)  -> SPE amplitude
//                             pixel_uniforms(key, jitter,        p, k)  -> transit-time jitter
//                             (k = rank of the PE within its pixel, in the caller's order)
//   NSB pulse j of pixel p:   pixel_uniforms(key, nsb,           p, j)  -> exponential gap to pulse
//   j
//                             pixel_uniforms(key, spe_amplitude, p, nsb_offset + j) -> SPE
//                             amplitude pixel_uniforms(key, jitter,        p, nsb_offset + j) ->
//                             jitter
//   FADC noise of pixel p:    pixel_uniforms(key, noise, p, gain * 2^20 + sample)
// nsb_offset = 2^23, so primary draws (k < 2^23) and NSB draws (>= 2^23) never share a counter.
// The primary index k is the rank of the PE among the PEs of its pixel in the caller's arrays:
// appending PEs to the end leaves the pulses of other PEs unchanged. Draws of one pixel never
// depend on other pixels.

#include "obdeect/camera/curve.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace obdeect::camera {

// Per-pixel signal sources of one telescope event: primary PE (pixel, time) and NSB, sorted into
// pixels (CSR). Within a pixel the primary pulses come first (in input order), then the NSB pulses
// (in arrival order). Disabled pixels have no pulses.
struct PixelPulses {
  std::vector<std::uint32_t> offsets; // size n_pixels + 1 (CSR)
  std::vector<double> time;           // ns, after transit-time jitter and pixel time offset
  // ns, the same arrival before the per-pulse transit-time jitter (the transit spread of the pixel
  // is included; NSB entries equal time). Intensity-dependent templates include the jitter and
  // are placed at these times (accumulate_template_pulses).
  std::vector<double> nominal_time;
  std::vector<double> amplitude;    // mean-PE units, from SPE pdf * gain_scale[pixel]
  std::vector<std::uint8_t> is_nsb; // 1 for NSB photoelectrons (truth)
  // Per-pixel SiPM cell saturation factor of the event (1 without saturation). It scales every
  // pulse of the pixel, so the NSB baselines carry it too.
  std::vector<double> saturation;
  [[nodiscard]] double saturation_of(std::size_t p) const {
    return p < saturation.size() ? saturation[p] : 1.0;
  }
  // True when the NSB background was generated (build_pulses include_nsb). AC coupling subtracts
  // the expected NSB baseline only then.
  bool nsb_included{false};
  // Mean of the signal amplitude sampler (spe.amplitude_pdf, the prompt spectrum). Every NSB
  // baseline (FADC and discriminator AC coupling, digital-sum pedestal) carries this factor, a
  // convention taken from sim_telarray. The NSB amplitudes themselves are drawn from the NSB
  // sampler (spe.amplitude_pdf_nsb), so their mean can differ from this one.
  double signal_spe_mean{1.0};
  // ns, time origin of the event (photon frame, see telescope.hpp). The FADC grid
  // starts at time_origin + trace_start. Set by build_pulses.
  double time_origin{0.0};
  // ns, FADC grid origin in the photon frame: sample k of the FADC (and the trigger grid, with its
  // offset) lies at grid_origin + k / sampling_rate. Set by build_pulses from time_origin; every
  // grid evaluation of the event uses it.
  double grid_origin{0.0};
};

// Integral of a pulse shape over its nodes (ns for a shape in ns, peak-normalised). The curve is
// linear between nodes, so the trapezoid rule is exact.
[[nodiscard]] inline double pulse_area(const Curve &c) {
  double area = 0.0;
  for (std::size_t i = 0; i + 1 < c.x.size(); ++i) {
    area += 0.5 * (c.y[i] + c.y[i + 1]) * (c.x[i + 1] - c.x[i]);
  }
  return area;
}

// Expected NSB baseline (mean signal of the background) of one pixel in a signal path: scale x
// signal_spe_mean x gain_scale x nsb_rate x integral of the path's pulse (ns). `scale` is the
// path's amplitude per mean photoelectron (GainChannel::amplitude for the FADC, Trigger::amplitude
// for the trigger path). The baseline uses the mean of the signal (prompt) spectrum, a convention
// taken from sim_telarray, although the NSB amplitudes are drawn from the NSB sampler
// (spe.amplitude_pdf_nsb). Every baseline term
// (FADC and discriminator AC coupling, digital-sum pedestal) uses this helper. The NSB pulses then
// leave a residual of (nsb mean - signal mean) x scale x rate x area in the AC-coupled signal.
[[nodiscard]] inline double nsb_baseline(double scale, double pulse_area_ns, double gain_scale,
                                         double nsb_rate, double signal_spe_mean) {
  return scale * signal_spe_mean * gain_scale * nsb_rate * pulse_area_ns;
}

// Expected NSB baseline per FADC sample of one pixel on one gain channel (counts), see
// nsb_baseline. This is the baseline shift of the pixel including its background. AC coupling
// subtracts it from the samples; DC coupling leaves it in them. `pulse_area_ns` is pulse_area of
// the gain's pulse shape; `signal_spe_mean` is the mean of the signal sampler
// (PixelPulses::signal_spe_mean).
[[nodiscard]] inline double nsb_baseline_per_sample(const GainChannel &g, double pulse_area_ns,
                                                    double gain_scale, double nsb_rate,
                                                    double signal_spe_mean) {
  return nsb_baseline(g.amplitude, pulse_area_ns, gain_scale, nsb_rate, signal_spe_mean);
}

// Start of the trigger-path window (ns) on the event grid of origin grid_origin:
// grid_origin + trigger_path_offset (see Electronics). The trigger grid
// is t_start + k * time_step, length trigger_window_length.
[[nodiscard]] inline double trigger_window_length(const Electronics &e) {
  return e.trigger_length > 0.0 ? e.trigger_length : e.trace_length;
}

[[nodiscard]] inline double trigger_window_start(const Electronics &e, double grid_origin) {
  return grid_origin + e.trigger_path_offset;
}

// Per-event sub-sample phase of the FADC clock (ns): (u - 1/2) * interval with u uniform in (0, 1)
// from Philox (Stream::fadc_phase, one draw per telescope event). The model has one FADC per
// channel (the exporter rejects fadc_per_channel > 1), so the window is one sample. It enters the
// time origin through fadc_delay (see below).
[[nodiscard]] inline double fadc_sampling_phase(const EventKey &key, double interval) {
  return (photon_uniforms(key, Stream::fadc_phase, 0)[0] - 0.5) * interval;
}

// Readout latency of the FADC trace (sim_telarray convention, not a physical value): a fraction
// of the trace length, in FADC bins (dimensionless).
inline constexpr double fadc_latency_trace_fraction = 0.2;
// Fixed readout latency offset (FADC bins, dimensionless), added to the trace-length term.
inline constexpr double fadc_latency_offset_bins = 1.5;

// fadc_delay (ns): (fadc_latency_trace_fraction fadc_bins + fadc_latency_offset_bins + phase) x
// interval + photon_delay, with fadc_bins the trace length in FADC bins. The phase is the event's
// one draw, so the trace, trigger grid and readout share it.
[[nodiscard]] inline double fadc_delay(const CameraModel &m, const EventKey &key) {
  const Electronics &e = m.electronics;
  const double interval = 1.0 / e.sampling_rate;
  const double fadc_bins = std::round(e.trace_length * e.sampling_rate);
  return (fadc_latency_trace_fraction * fadc_bins + fadc_latency_offset_bins) * interval +
         fadc_sampling_phase(key, interval) + e.photon_delay;
}

// End of a pulse shape table (ns): its last node, 0 for an empty table.
[[nodiscard]] inline double pulse_end(const Curve &c) { return c.x.empty() ? 0.0 : c.x.back(); }

// Pre-history of the NSB (ns). A sample at time T sees a photoelectron at t only if T - t lies in
// the shape's support, so the earliest contributing t is T - pulse_end (the shape's own start only
// truncates). The longest end of the model (FADC gains and discriminator path) plus one sampling
// interval (the discriminator places a pulse at the start of its FADC bin, and the shaping memory
// of the readout) is the pre-history: NSB pulses are generated that far before the earliest grid,
// so that the NSB background is stationary from the first sample; without it the first samples
// miss NSB pulses and fall below the stationary baseline that AC coupling subtracts.
[[nodiscard]] inline double nsb_prehistory(const CameraModel &m) {
  double longest = pulse_end(m.trigger.pulse_shape);
  for (const GainChannel &g : m.electronics.gains) {
    longest = std::max(longest, pulse_end(g.pulse_shape));
    for (const IntensityTemplate &t : g.intensity_templates) {
      longest = std::max(longest, pulse_end(t.pulse_shape));
    }
  }
  return longest + 1.0 / m.electronics.sampling_rate;
}

// NSB window (ns, photon frame) of an event whose FADC grid starts at grid_origin (time origin +
// trace_start): [begin, end). It covers the readout trace and the trigger window (which differ by
// trigger_path_offset), extended by nsb_prehistory at the start, and one sample at the end. Pulses
// are generated sequentially from begin, so the extension only adds pulses at the end.
struct NsbWindow {
  double begin{};
  double end{};
};

[[nodiscard]] inline NsbWindow nsb_window(const CameraModel &m, double grid_origin) {
  const Electronics &e = m.electronics;
  const double trigger_start = grid_origin + e.trigger_path_offset;
  return NsbWindow{
      std::min(grid_origin, trigger_start) - nsb_prehistory(m),
      std::max(grid_origin + e.trace_length, trigger_start + trigger_window_length(e)) +
          1.0 / e.sampling_rate};
}

namespace detail {

// Draw index offset separating NSB SPE/jitter draws from primary PE draws (see header comment).
inline constexpr std::uint64_t nsb_offset = std::uint64_t{1} << 23;

// Standard normal deviate from two uniforms (Box-Muller, cosine branch).
[[nodiscard]] inline double gaussian(const std::array<double, 4> &u) {
  return std::sqrt(-2.0 * std::log(u[0])) * std::cos(2.0 * std::numbers::pi * u[1]);
}

} // namespace detail

// Inverse-CDF table of the SPE amplitude pdf: the pdf nodes give the cumulative distribution at
// the bin edges (midpoints between nodes), and sample() interpolates linearly in it. The values
// are in units of the gain's amplitude, not rescaled: their mean over the table (mean()) is the
// mean photoelectron amplitude the table achieves, about 0.997 for the NectarCam table. The FADC
// amplitude is multiplied by the sampled values without dividing by that mean, so the same is
// done here.
class SpeSampler {
public:
  // Throws std::invalid_argument for an invalid, negative or zero-integral pdf.
  explicit SpeSampler(const Curve &pdf, const std::string &name = "spe.amplitude_pdf");

  // Amplitude for a uniform deviate u in [0, 1] (values outside are clamped).
  [[nodiscard]] double sample(double u) const;

  // Mean of sample() over the uniform deviate (midpoints of 10000
  // steps).
  [[nodiscard]] double mean() const { return mean_; }

private:
  std::vector<double> edges_; // amplitude at each cumulative node (n + 1 values)
  std::vector<double> cdf_;   // cumulative probability at each node (cdf_[0] = 0, cdf_.back() = 1)
  // bucket_[j] = first index with cdf_ > j / buckets_: a start for the search of sample(), so that
  // the result equals the bisection (upper_bound) of the whole table.
  std::vector<std::uint32_t> bucket_;
  double buckets_{1.0};
  double mean_{1.0};
};

inline SpeSampler::SpeSampler(const Curve &pdf, const std::string &name) {
  pdf.validate(name);
  // Negative values are read as 0 when they are negligible (|y| <= 1e-9 of the peak, e.g. the
  // -1e-64 tails of measured tables): such values change the distribution by nothing, and the
  // CDF below must stay monotone. Clearly negative
  // values are rejected.
  double peak = 0.0;
  for (const double y : pdf.y) {
    peak = std::max(peak, y);
  }
  for (const double y : pdf.y) {
    if (y < 0.0 && !(-y <= 1e-9 * peak)) {
      throw std::invalid_argument(name + " must not be negative (values below -1e-9 of the peak "
                                         "are rejected)");
    }
  }
  // Trailing rows of zeros are dropped.
  std::size_t n = pdf.x.size();
  for (std::size_t i = pdf.x.size() - 1; i >= 2; --i) {
    if (pdf.y[i] != 0.0 || pdf.y[i - 1] != 0.0) {
      break;
    }
    n = i;
  }
  if (n < 2) {
    throw std::invalid_argument(name + " needs at least two nodes");
  }
  std::vector<double> x(pdf.x.begin(), pdf.x.begin() + static_cast<std::ptrdiff_t>(n));
  std::vector<double> y(n);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = std::max(0.0, pdf.y[i]);
  }
  const double dx = x[1] - x[0];
  if (!(dx > 0.0)) {
    throw std::invalid_argument(name + " nodes must be increasing");
  }
  // Cumulative table over the node bins, extended by half a bin at both ends.
  const double xlow = x[0] - 0.5 * dx;
  const double xhigh = x[n - 1] + 0.5 * (x[n - 1] - x[n - 2]);
  // Each node owns the bin between its edges; the probability mass is y times the bin width.
  edges_.resize(n + 1);
  edges_[0] = xlow;
  for (std::size_t i = 1; i < n; ++i) {
    edges_[i] = 0.5 * (x[i - 1] + x[i]);
  }
  edges_[n] = xhigh;
  std::vector<double> cum(n + 1, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    cum[i + 1] = cum[i] + y[i] * (edges_[i + 1] - edges_[i]) / dx;
  }
  if (!(cum[n] > 0.0)) {
    throw std::invalid_argument(name + " must have a positive integral");
  }
  cdf_.resize(n + 1);
  for (std::size_t i = 0; i < n; ++i) {
    cdf_[i] = cum[i] / cum[n];
  }
  cdf_[n] = 1.0;
  {
    const std::size_t count = 4 * cdf_.size();
    buckets_ = static_cast<double>(count);
    bucket_.resize(count + 1);
    for (std::size_t j = 0; j <= count; ++j) {
      bucket_[j] = static_cast<std::uint32_t>(
          std::upper_bound(cdf_.begin(), cdf_.end(), static_cast<double>(j) / buckets_) -
          cdf_.begin());
    }
  }
  // Mean over u = 0.5 dr, 1.5 dr, ... < 1 with dr = 1 / mean_quadrature_steps (midpoint rule).
  // Number of quadrature points (dimensionless); a discretisation choice, not a physical constant.
  constexpr int mean_quadrature_steps = 10000;
  double sum = 0.0;
  for (int k = 0; k < mean_quadrature_steps; ++k) {
    sum += sample((k + 0.5) / mean_quadrature_steps);
  }
  mean_ = sum / mean_quadrature_steps;
}

inline double SpeSampler::sample(double u) const {
  const double v = std::clamp(u, 0.0, 1.0);
  // Start one bucket early (rounding of v * buckets_), then walk to the first cdf_ above v.
  std::size_t hi = cdf_.size(); // a NaN deviate: upper_bound gives the end
  if (!std::isnan(v)) {
    const auto bucket = static_cast<std::size_t>(v * buckets_);
    hi = bucket_[bucket > 0 ? bucket - 1 : 0];
    while (hi < cdf_.size() && cdf_[hi] <= v) {
      ++hi;
    }
  }
  hi = std::clamp<std::size_t>(hi, 1, cdf_.size() - 1);
  const std::size_t lo = hi - 1;
  const double dc = cdf_[hi] - cdf_[lo];
  const double f = dc > 0.0 ? (v - cdf_[lo]) / dc : 0.0;
  return edges_[lo] + f * (edges_[hi] - edges_[lo]);
}

// Build the pulses of one event. Primary PEs (pe_pixel[i], pe_time[i]) for i in [0, n_pe) plus,
// when include_nsb, NSB as a Poisson point process per enabled pixel with rate nsb_rate[p] (GHz)
// over nsb_window (the trace and trigger windows, extended by nsb_prehistory). Primary PE
// amplitudes are drawn from `spe`, NSB amplitudes from `nsb_spe` (spe.amplitude_pdf_nsb, see
// CompiledCamera). Primary PE times already include the pixel time offset (detect()); the offset
// is added to NSB pulses here. The event's time origin (photon frame, telescope.hpp) is
// time_origin; the FADC grid starts at time_origin + trace_start. PEs in disabled pixels produce
// no pulses. Throws std::invalid_argument for a pixel index out of range and std::out_of_range for
// more than 2^23 primary PEs or NSB pulses in one pixel. `out` is overwritten; it is sized once
// per call.
inline void build_pulses(const CameraModel &m, const SpeSampler &spe, const SpeSampler &nsb_spe,
                         const std::uint32_t *pe_pixel, const double *pe_time, std::size_t n_pe,
                         const EventKey &key, bool include_nsb, double time_origin,
                         PixelPulses &out);

// Analog signal of one pixel on a uniform grid: sample k at time t0 + k*dt gets
// sum_j amplitude_j * scale * shape(t0 + k*dt - time_j). Point sampling of the pulse shape; the
// shape is zero outside its tabulated range. `out` has n entries and is overwritten.
// Throws std::invalid_argument for a pixel outside the pulses or dt <= 0.
inline void accumulate_pulses(const PixelPulses &pulses, std::uint32_t pixel, const Curve &shape,
                              double scale, double t0, double dt, std::size_t n, double *out) {
  if (!(dt > 0.0)) {
    throw std::invalid_argument("accumulate_pulses: dt must be > 0");
  }
  if (static_cast<std::size_t>(pixel) + 1 >= pulses.offsets.size()) {
    throw std::invalid_argument("accumulate_pulses: pixel outside the pulses");
  }
  std::fill(out, out + n, 0.0);
  const std::uint32_t end = pulses.offsets[pixel + 1];
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    const double a = pulses.amplitude[j] * scale;
    const double tj = pulses.time[j];
    for (std::size_t k = 0; k < n; ++k) {
      const double t = t0 + static_cast<double>(k) * dt - tj;
      out[k] += a * shape.at(t);
    }
  }
}

// Sampling convention: the FADC pulse shape is evaluated on 40 phases per sample (the
// discriminator sub-bins per sample, disc_bits_per_bin, are defined in model.hpp).
inline constexpr int fadc_phases = 40; // phase bins per FADC sample (dimensionless)
// Width of the FADC sample index in a digitizer noise counter: gain << 20 | sample, so one gain
// channel covers 2^20 samples (bits).
inline constexpr int fadc_sample_index_bits = 20;
// Full scale of the digitized ADC signal (counts, 16-bit unsigned range).
inline constexpr double adc_full_scale = 65535.0;

// PE time on the FADC phase grid: the centre of its phase bin, counted from the grid origin
// (ibin0 = floor(t/I), is = floor(40 t/I) mod 40, shape at (is + 0.5)/40).
[[nodiscard]] inline double fadc_phase_time(double t, double origin, double interval) {
  return origin + (std::floor((t - origin) / interval * static_cast<double>(fadc_phases)) + 0.5) *
                      interval / static_cast<double>(fadc_phases);
}

// Onset of the discriminator pulse shape: walking down from the peak in sub_step steps, the last
// point with |shape| >= 1e-3 of the peak, plus one sub_step. Returns the first tabulated time if no
// point qualifies. The shape is read from this onset (a shape time, not the file's zero). The
// shape is the clamped cubic spline through its nodes (see SplineCurve), so that the onset and the
// sub-bin samples follow the same curve.
[[nodiscard]] inline double discriminator_shape_onset(const SplineCurve &shape, double sub_step) {
  const Curve &nodes = shape.nodes;
  if (nodes.x.empty() || !(sub_step > 0.0) || !std::isfinite(sub_step)) {
    throw std::invalid_argument("discriminator_shape_onset: needs a shape and finite sub_step > 0");
  }
  double peak = nodes.y.front();
  double tpeak = nodes.x.front();
  for (std::size_t i = 1; i < nodes.x.size(); ++i) {
    if (nodes.y[i] > peak) {
      peak = nodes.y[i];
      tpeak = nodes.x[i];
    }
  }
  if (!(peak > 0.0)) {
    throw std::invalid_argument("discriminator_shape_onset: shape needs a positive peak");
  }
  // Onset threshold as a fraction of the peak (dimensionless): the level where the shape is taken
  // to start.
  constexpr double onset_fraction = 1e-3;
  const double threshold = onset_fraction * peak;
  double onset = nodes.x.front();
  for (double t = tpeak; t >= nodes.x.front();) {
    const double next = t - sub_step;
    if (next == t) {
      throw std::invalid_argument("discriminator_shape_onset: sub_step cannot advance the scan");
    }
    if (std::abs(shape.at(t)) >= threshold) {
      onset = t + sub_step;
    }
    t = next;
  }
  return onset;
}

// Pulse shape sampled on the grids that the pulse times are snapped to. The FADC pulse time is
// quantised to 1/fadc_phases of a sample, and the discriminator pulse starts at a whole FADC bin,
// so the shape at a sample depends only on the sample offset from the pulse and, for the FADC, on
// the phase: it is tabulated once (per event) and a pulse then costs one multiply-add per sample.
// The argument of the shape is formed as (offset * step) - phase instead of
// (grid time) - (pulse time), so it differs from the direct expression by rounding (about 1e-16
// relative), far below the 1e-3 level of any physical parameter; a pixel with a non-finite
// amplitude or time keeps the direct evaluation.
struct FadcKernel {
  bool valid = false;
  double interval = 0.0;
  long long first = 0; // grid index of t0 counted from the origin: t0 = origin + first * interval
  long long s_lo = 0;  // lowest sample offset s of the table
  std::size_t width = 0;
  std::vector<double> table; // [phase][s - s_lo]

  FadcKernel() = default;
  template <class Shape>
  FadcKernel(const Shape &shape, double low, double high, double interval_, double origin,
             double t0, std::size_t phases)
      : interval(interval_) {
    if (!(interval > 0.0) || !std::isfinite(low) || !std::isfinite(high) || !(low <= high)) {
      return;
    }
    const double steps = (t0 - origin) / interval;
    if (!std::isfinite(steps) || std::fabs(steps) > 1e12) {
      return;
    }
    first = std::llround(steps);
    if (std::fabs(steps - static_cast<double>(first)) > 1e-9) {
      return;
    }
    s_lo = static_cast<long long>(std::floor(low / interval)) - 1;
    const long long s_hi = static_cast<long long>(std::ceil(high / interval)) + 1;
    width = static_cast<std::size_t>(s_hi - s_lo + 1);
    table.assign(phases * width, 0.0);
    for (std::size_t r = 0; r < phases; ++r) {
      const double phase = (static_cast<double>(r) + 0.5) * interval / static_cast<double>(phases);
      for (std::size_t i = 0; i < width; ++i) {
        const double s = static_cast<double>(s_lo + static_cast<long long>(i));
        table[r * width + i] = shape.at(s * interval - phase);
      }
    }
    valid = true;
  }
};

struct DiscriminatorKernel {
  bool valid = false;
  double interval = 0.0;
  long long ratio = 0; // FADC interval / trigger step (4)
  long long j_lo = 0;
  std::size_t width = 0;
  std::vector<double> table; // [j - j_lo]

  DiscriminatorKernel() = default;
  template <class Shape>
  DiscriminatorKernel(const Shape &shape, double low, double high, double onset, double origin,
                      double interval_, double t0, double dt)
      : interval(interval_) {
    if (!(interval > 0.0) || !(dt > 0.0) || !std::isfinite(low) || !std::isfinite(high) ||
        !(low <= high)) {
      return;
    }
    const double r = interval / dt;
    ratio = std::llround(r);
    if (ratio < 1 || std::fabs(r - static_cast<double>(ratio)) > 1e-9) {
      return;
    }
    const double c = (t0 - origin) + onset;
    j_lo = static_cast<long long>(std::floor((low - c) / dt)) - 1;
    const long long j_hi = static_cast<long long>(std::ceil((high - c) / dt)) + 1;
    width = static_cast<std::size_t>(j_hi - j_lo + 1);
    table.resize(width);
    for (std::size_t i = 0; i < width; ++i) {
      table[i] = shape.at(c + static_cast<double>(j_lo + static_cast<long long>(i)) * dt);
    }
    valid = true;
  }
};

namespace detail {

// Are all amplitudes and times of the pixel finite and in the range that the integer grid
// indices below can hold?
[[nodiscard]] inline bool pixel_pulses_regular(const PixelPulses &pulses, std::uint32_t pixel,
                                               double scale) {
  const std::uint32_t end = pulses.offsets[pixel + 1];
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    const double a = pulses.amplitude[j] * scale;
    if (!std::isfinite(a) || !std::isfinite(pulses.time[j]) || std::fabs(pulses.time[j]) > 1e12) {
      return false;
    }
  }
  return true;
}

} // namespace detail

namespace detail {

template <bool RestrictSupport>
inline void accumulate_fadc_pulses(const PixelPulses &pulses, std::uint32_t pixel,
                                   const Curve &shape, double scale, double origin, double interval,
                                   double t0, std::size_t n, double *out,
                                   const FadcKernel *kernel = nullptr) {
  if (!(interval > 0.0)) {
    throw std::invalid_argument("accumulate_fadc_pulses: interval must be > 0");
  }
  if (static_cast<std::size_t>(pixel) + 1 >= pulses.offsets.size()) {
    throw std::invalid_argument("accumulate_fadc_pulses: pixel outside the pulses");
  }
  std::fill(out, out + n, 0.0);
  const std::uint32_t end = pulses.offsets[pixel + 1];
  if (kernel != nullptr && kernel->valid && kernel->interval == interval &&
      pixel_pulses_regular(pulses, pixel, scale)) {
    const long long phases = static_cast<long long>(fadc_phases);
    const long long count = static_cast<long long>(n);
    const long long width = static_cast<long long>(kernel->width);
    for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
      const double a = pulses.amplitude[j] * scale;
      const double x =
          std::floor((pulses.time[j] - origin) / interval * static_cast<double>(phases));
      if (!(std::fabs(x) < 1e15)) {
        // Not representable on the integer phase grid: the direct evaluation below handles it.
        const double tq = fadc_phase_time(pulses.time[j], origin, interval);
        for (std::size_t k = 0; k < n; ++k) {
          out[k] += a * shape.at((t0 + static_cast<double>(k + 1) * interval) - tq);
        }
        continue;
      }
      const long long phase_index = static_cast<long long>(x);
      long long bin = phase_index / phases;
      long long r = phase_index - bin * phases;
      if (r < 0) {
        r += phases;
        --bin;
      }
      // sample k sees s = first + k + 1 - bin; the table starts at s_lo
      const long long k0 = kernel->s_lo - 1 - kernel->first + bin;
      const long long i0 = std::max(0LL, -k0);
      const long long i1 = std::min(width, count - k0);
      const double *row = kernel->table.data() + static_cast<std::size_t>(r) * kernel->width;
      for (long long i = i0; i < i1; ++i) {
        out[k0 + i] += a * row[i];
      }
    }
    return;
  }
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    const double a = pulses.amplitude[j] * scale;
    const double tq = fadc_phase_time(pulses.time[j], origin, interval);
    const auto relative_time = [&](std::size_t k) {
      const double bin_end = t0 + static_cast<double>(k + 1) * interval;
      return bin_end - tq;
    };
    std::size_t first = 0;
    std::size_t last = n;
    // Use the accumulation expression for both inclusive boundaries. Scan the full window
    // for a non-finite amplitude so that multiplication by zero still propagates NaN.
    if constexpr (RestrictSupport) {
      if (std::isfinite(a)) {
        std::size_t hi = last;
        while (first < hi) {
          const std::size_t mid = first + (hi - first) / 2;
          if (relative_time(mid) < shape.x.front()) {
            first = mid + 1;
          } else {
            hi = mid;
          }
        }
        std::size_t lo = first;
        while (lo < last) {
          const std::size_t mid = lo + (last - lo) / 2;
          if (relative_time(mid) <= shape.x.back()) {
            lo = mid + 1;
          } else {
            last = mid;
          }
        }
      }
    }
    // Increasing arguments: the interval of the shape only moves forward (same values as at()).
    std::size_t interval = 0;
    for (std::size_t k = first; k < last; ++k) {
      out[k] += a * shape.at_from(relative_time(k), interval);
    }
  }
}

} // namespace detail

// Analog FADC signal of one pixel on the sample grid t0 + k * interval (bin starts), n samples.
// Sample k takes the pulse shape at the end of its bin, relative to the PE time on the FADC phase
// grid: shape((t0 + (k + 1) interval) - fadc_phase_time(t_j)). origin is
// the FADC grid origin (trace_start). `out` has n entries and is overwritten. Throws
// std::invalid_argument for a pixel outside the pulses or interval <= 0.
inline void accumulate_fadc_pulses(const PixelPulses &pulses, std::uint32_t pixel,
                                   const Curve &shape, double scale, double origin, double interval,
                                   double t0, std::size_t n, double *out) {
  detail::accumulate_fadc_pulses<false>(pulses, pixel, shape, scale, origin, interval, t0, n, out);
}

// Intensity reference of a gain for the intensity-dependent templates (sim_telarray
// init_nonlinear_pulse_reference, sim_signal.c): the linear single-photoelectron pulse smeared by
// the Gaussian transit-time jitter, peak-normalised, sampled every dt (ns). response[m] is the
// value at time start + m dt relative to a photoelectron arrival.
struct IntensityReference {
  double dt{};
  double start{};
  std::vector<double> response;
};

[[nodiscard]] inline IntensityReference intensity_reference(const GainChannel &g, double jitter,
                                                            double dt) {
  if (!(dt > 0.0) || !(jitter >= 0.0)) {
    throw std::invalid_argument("intensity_reference: dt must be > 0 and jitter >= 0");
  }
  // Kernel of the jitter: Gaussian with sigma = jitter, truncated at 4 sigma, normalised to 1.
  const auto half = static_cast<std::ptrdiff_t>(jitter > 0.0 ? std::ceil(4.0 * jitter / dt) : 0.0);
  std::vector<double> kernel(static_cast<std::size_t>(2 * half + 1), 0.0);
  if (half == 0) {
    kernel[0] = 1.0;
  } else {
    double norm = 0.0;
    for (std::ptrdiff_t j = -half; j <= half; ++j) {
      const double u = static_cast<double>(j) * dt / jitter;
      kernel[static_cast<std::size_t>(j + half)] = std::exp(-0.5 * u * u);
      norm += kernel[static_cast<std::size_t>(j + half)];
    }
    for (double &k : kernel) {
      k /= norm;
    }
  }
  IntensityReference r;
  r.dt = dt;
  r.start = g.pulse_shape.x.front() - static_cast<double>(half) * dt;
  const double stop = g.pulse_shape.x.back() + static_cast<double>(half) * dt;
  const auto n = static_cast<std::size_t>(std::ceil((stop - r.start) / dt)) + 1;
  r.response.assign(n, 0.0);
  double peak = 0.0;
  for (std::size_t m = 0; m < n; ++m) {
    const double tau = r.start + static_cast<double>(m) * dt;
    double value = 0.0;
    for (std::ptrdiff_t j = -half; j <= half; ++j) {
      value += kernel[static_cast<std::size_t>(j + half)] *
               g.pulse_shape.at(tau - static_cast<double>(j) * dt);
    }
    r.response[m] = value;
    peak = std::max(peak, value);
  }
  if (!(peak > 0.0)) {
    throw std::invalid_argument("intensity_reference: the linear pulse has no positive peak");
  }
  for (double &v : r.response) {
    v /= peak;
  }
  return r;
}

using IntensityHistogram = std::vector<std::pair<std::size_t, double>>;

// Effective signal of one pixel in mean photoelectrons (sim_telarray apply_nonlinear_pulse): the
// peak of the signal photoelectrons' amplitudes (PixelPulses::amplitude, gain and saturation
// included) convolved with the intensity reference. The arrival times are binned on the reference
// grid. `scratch` holds the histogram (reused between calls). Returns 0 without signal
// photoelectrons.
[[nodiscard]] inline double effective_intensity(const PixelPulses &pulses, std::uint32_t pixel,
                                                const IntensityReference &ref,
                                                IntensityHistogram &scratch) {
  const std::uint32_t end = pulses.offsets[pixel + 1];
  double t_min = 0.0;
  bool any = false;
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    if (pulses.is_nsb[j] != 0) {
      continue;
    }
    const double t = pulses.nominal_time[j];
    t_min = any ? std::min(t_min, t) : t;
    any = true;
  }
  if (!any) {
    return 0.0;
  }
  scratch.clear();
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    if (pulses.is_nsb[j] == 0) {
      const double bin = std::floor((pulses.nominal_time[j] - t_min) / ref.dt);
      if (!(bin >= 0.0 && bin < static_cast<double>(std::numeric_limits<std::size_t>::max()))) {
        throw std::invalid_argument("effective_intensity: arrival outside the bin index range");
      }
      scratch.emplace_back(static_cast<std::size_t>(bin), pulses.amplitude[j]);
    }
  }

  // Combine coincident arrivals in deterministic amplitude order.
  std::sort(scratch.begin(), scratch.end());
  std::size_t count = 0;
  for (const auto &[bin, amplitude] : scratch) {
    if (count && scratch[count - 1].first == bin) {
      scratch[count - 1].second += amplitude;
    } else {
      scratch[count++] = {bin, amplitude};
    }
  }
  scratch.resize(count);

  // Evaluate only the union of the occupied bins' response intervals.
  const std::size_t len = ref.response.size();
  if (scratch.back().first > std::numeric_limits<std::size_t>::max() - len) {
    throw std::invalid_argument("effective_intensity: response exceeds the bin index range");
  }
  double peak = 0.0;
  std::size_t first = 0;
  std::size_t k = 0;
  for (const auto &[bin, amplitude] : scratch) {
    k = std::max(k, bin);
    for (; k < bin + len; ++k) {
      while (k - scratch[first].first >= len) {
        ++first;
      }
      double sum = 0.0;
      for (std::size_t i = first; i < count && scratch[i].first <= k; ++i) {
        sum += scratch[i].second * ref.response[k - scratch[i].first];
      }
      peak = std::max(peak, sum);
    }
  }
  return peak;
}

// Signal of one pixel of one gain with intensity-dependent templates (sim_telarray
// apply_nonlinear_pulse, sim_signal.c). If the effective intensity is above the lowest template,
// the signal photoelectrons of the pixel are digitized with the templates: each one contributes
// amplitude / intensity times the template pair that brackets the intensity (linear weight in the
// intensity; the highest template above its range), at its arrival time before the per-pulse
// jitter (the templates include it). The result replaces the linear signal of those photoelectrons
// in `out` (n FADC samples, overwritten) and the function returns true. Otherwise `out` is
// overwritten with zeros and the function returns false: the caller then uses the linear path.
// Night-sky photoelectrons are always linear (the caller adds them with accumulate_nsb_pulses).
// Throws std::invalid_argument when the pulses carry no nominal arrival times.
inline bool accumulate_template_pulses(const PixelPulses &pulses, std::uint32_t pixel,
                                       const GainChannel &g, const IntensityReference &ref,
                                       double origin, double interval, double t0, std::size_t n,
                                       double *out, IntensityHistogram &scratch) {
  if (pulses.nominal_time.size() != pulses.time.size()) {
    throw std::invalid_argument("accumulate_template_pulses: pulses have no nominal arrival times");
  }
  std::fill(out, out + n, 0.0);
  const auto &templates = g.intensity_templates;
  const double intensity = effective_intensity(pulses, pixel, ref, scratch);
  if (templates.empty() || !(intensity > templates.front().intensity)) {
    return false;
  }
  // Bracketing pair: `hi` is the first template above the intensity. Above the last template the
  // last one is held (lo = hi, no interpolation).
  std::size_t hi = 1;
  while (hi < templates.size() && intensity > templates[hi].intensity) {
    ++hi;
  }
  std::size_t lo = hi - 1;
  double weight = 0.0;
  if (hi == templates.size()) {
    lo = hi = templates.size() - 1;
  } else {
    weight =
        (intensity - templates[lo].intensity) / (templates[hi].intensity - templates[lo].intensity);
  }
  const Curve &shape_lo = templates[lo].pulse_shape;
  const Curve &shape_hi = templates[hi].pulse_shape;
  const std::uint32_t end = pulses.offsets[pixel + 1];
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    if (pulses.is_nsb[j] != 0) {
      continue;
    }
    const double scale = g.amplitude * pulses.amplitude[j] / intensity;
    const double tq = fadc_phase_time(pulses.nominal_time[j], origin, interval);
    for (std::size_t k = 0; k < n; ++k) {
      const double rel = t0 + static_cast<double>(k + 1) * interval - tq;
      out[k] += scale * ((1.0 - weight) * shape_lo.at(rel) + weight * shape_hi.at(rel));
    }
  }
  return true;
}

// Adds the linear signal of the night-sky photoelectrons of one pixel to out (n FADC samples),
// with the same sampling as accumulate_fadc_pulses.
inline void accumulate_nsb_pulses(const PixelPulses &pulses, std::uint32_t pixel,
                                  const Curve &shape, double scale, double origin, double interval,
                                  double t0, std::size_t n, double *out) {
  const std::uint32_t end = pulses.offsets[pixel + 1];
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    if (pulses.is_nsb[j] == 0) {
      continue;
    }
    const double a = pulses.amplitude[j] * scale;
    const double tq = fadc_phase_time(pulses.time[j], origin, interval);
    for (std::size_t k = 0; k < n; ++k) {
      out[k] += a * shape.at(t0 + static_cast<double>(k + 1) * interval - tq);
    }
  }
}

// Discriminator input of one pixel on the trigger grid t0 + k * dt (dt = interval / 4, the
// sub-bin): the pulse of a PE starts at the FADC bin that holds it,
// o = origin + floor((t - origin) / interval) * interval, and the sample at time tau takes
// shape(tau - o + onset), with onset = discriminator_shape_onset(shape, dt). This is the
// Placement on the FADC grid: the pulse is quantised to whole FADC bins, and the trigger-path
// offset cancels in the trigger time (see docs/camera/physics.md). `out` has n entries and
// is overwritten. Throws std::invalid_argument for a pixel outside the pulses or non-positive
// steps.
inline void accumulate_discriminator_pulses(const PixelPulses &pulses, std::uint32_t pixel,
                                            const SplineCurve &shape, double onset, double scale,
                                            double origin, double interval, double t0, double dt,
                                            std::size_t n, double *out,
                                            const DiscriminatorKernel *kernel = nullptr) {
  if (!(interval > 0.0) || !(dt > 0.0)) {
    throw std::invalid_argument("accumulate_discriminator_pulses: interval and dt must be > 0");
  }
  if (static_cast<std::size_t>(pixel) + 1 >= pulses.offsets.size()) {
    throw std::invalid_argument("accumulate_discriminator_pulses: pixel outside the pulses");
  }
  std::fill(out, out + n, 0.0);
  const std::uint32_t end = pulses.offsets[pixel + 1];
  if (kernel != nullptr && kernel->valid && kernel->interval == interval &&
      detail::pixel_pulses_regular(pulses, pixel, scale)) {
    const long long count = static_cast<long long>(n);
    const long long width = static_cast<long long>(kernel->width);
    for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
      const double a = pulses.amplitude[j] * scale;
      const double bin = std::floor((pulses.time[j] - origin) / interval);
      if (!(std::fabs(bin) < 1e12)) {
        // Not representable on the integer bin grid: direct evaluation.
        const double bin_start = origin + bin * interval;
        for (std::size_t k = 0; k < n; ++k) {
          out[k] += a * shape.at((t0 + static_cast<double>(k) * dt) - bin_start + onset);
        }
        continue;
      }
      const long long k0 = kernel->ratio * static_cast<long long>(bin) + kernel->j_lo;
      const long long i0 = std::max(0LL, -k0);
      const long long i1 = std::min(width, count - k0);
      const double *row = kernel->table.data();
      for (long long i = i0; i < i1; ++i) {
        out[k0 + i] += a * row[i];
      }
    }
    return;
  }
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    const double a = pulses.amplitude[j] * scale;
    const double bin_start = origin + std::floor((pulses.time[j] - origin) / interval) * interval;
    // The shape is zero outside its nodes, so only the samples inside them add anything (a * 0 is
    // 0 for a finite a). The argument is nondecreasing in k, so two bisections on the same
    // expression as the accumulation give the exact range; a non-finite a keeps the full window
    // so that a * 0 still propagates NaN.
    const auto relative = [&](std::size_t k) {
      const double tau = t0 + static_cast<double>(k) * dt;
      return tau - bin_start + onset;
    };
    std::size_t first = 0;
    std::size_t last = n;
    if (std::isfinite(a) && !shape.nodes.x.empty()) {
      const double low = shape.nodes.x.front();
      const double high = shape.nodes.x.back();
      std::size_t hi = last;
      while (first < hi) {
        const std::size_t mid = first + (hi - first) / 2;
        if (relative(mid) < low) {
          first = mid + 1;
        } else {
          hi = mid;
        }
      }
      std::size_t lo = first;
      while (lo < last) {
        const std::size_t mid = lo + (last - lo) / 2;
        if (relative(mid) <= high) {
          lo = mid + 1;
        } else {
          last = mid;
        }
      }
    }
    std::size_t interval = 0;
    for (std::size_t k = first; k < last; ++k) {
      out[k] += a * shape.at_from(relative(k), interval);
    }
  }
}

// The intensity reference of every gain with intensity templates (an empty one for the others),
// for digitize_samples and digitize. It depends only on the model, so a caller digitizing many
// events builds it once.
[[nodiscard]] inline std::vector<IntensityReference> intensity_references(const CameraModel &m) {
  std::vector<IntensityReference> references(m.electronics.gains.size());
  const double dt = 1.0 / m.electronics.sampling_rate;
  for (std::size_t i = 0; i < references.size(); ++i) {
    if (!m.electronics.gains[i].intensity_templates.empty()) {
      references[i] =
          intensity_reference(m.electronics.gains[i], m.spe.time_jitter, dt / fadc_phases);
    }
  }
  return references;
}

// FADC samples of all pixels for one gain channel. Samples lie on the event FADC grid
// t_k = trace_start + k / sampling_rate (k >= 0); `first_sample` is the grid index of the first
// output sample and `n` the number of samples per pixel. The noise of sample k is keyed by the
// absolute index k, so the trigger path and the readout of the same telescope event see the
// same noise realization. Each sample is pedestal + amplitude * signal(t) + Gaussian noise,
// rounded to the nearest integer and clipped to [0, floor(max_signal)]. signal(t) is the
// pulse-shape sum at the sample time (point sampling, no integration over the sampling
// interval). Disabled pixels get the pedestal and noise only. Output is row-major
// [pixel][sample]. Throws std::invalid_argument for an invalid gain index, max_signal > 65535,
// pulses that do not match the camera, or grid indices of 2^20 or more. `references` holds one
// intensity_reference per gain (see intensity_references); when null, a gain with intensity
// templates builds its reference here.
inline void digitize_samples(const CameraModel &m, const PixelPulses &pulses, std::size_t gain,
                             std::uint64_t first_sample, std::size_t n, const EventKey &key,
                             std::vector<std::uint16_t> &samples,
                             const std::vector<IntensityReference> *references = nullptr);

// Grid index of a readout window start (ns); throws std::invalid_argument unless the time lies on
// the FADC grid of the event (within 1e-6 ns) at or after its grid origin.
[[nodiscard]] inline std::uint64_t fadc_grid_index(const Electronics &e, double grid_origin,
                                                   double time) {
  const double k = (time - grid_origin) * e.sampling_rate;
  const double r = std::round(k);
  if (!std::isfinite(k) || r < 0.0 || std::abs(k - r) * (1.0 / e.sampling_rate) > 1e-6) {
    throw std::invalid_argument("digitize: window start is not on the FADC grid of the event");
  }
  return static_cast<std::uint64_t>(r);
}

// Readout window of m.electronics.n_samples samples starting at window_start (ns, on the grid).
inline void digitize(const CameraModel &m, const PixelPulses &pulses, std::size_t gain,
                     double window_start, const EventKey &key, std::vector<std::uint16_t> &samples,
                     const std::vector<IntensityReference> *references = nullptr) {
  digitize_samples(m, pulses, gain,
                   fadc_grid_index(m.electronics, pulses.grid_origin, window_start),
                   m.electronics.n_samples, key, samples, references);
}

// Integrated signal of pixel samples over [first, first + width) minus width * pedestal.
[[nodiscard]] inline double adc_sum(const std::uint16_t *pixel_samples, std::size_t first,
                                    std::size_t width, double pedestal) {
  double sum = 0.0;
  for (std::size_t i = first; i < first + width; ++i) {
    sum += static_cast<double>(pixel_samples[i]);
  }
  return sum - static_cast<double>(width) * pedestal;
}

inline void build_pulses(const CameraModel &m, const SpeSampler &spe, const SpeSampler &nsb_spe,
                         const std::uint32_t *pe_pixel, const double *pe_time, std::size_t n_pe,
                         const EventKey &key, bool include_nsb, double time_origin,
                         PixelPulses &out) {
  const std::size_t n_pix = m.pixels.size();
  if (n_pe > 0 && (pe_pixel == nullptr || pe_time == nullptr)) {
    throw std::invalid_argument("build_pulses: primary PE arrays missing");
  }
  // Counting sort of the primary PEs by pixel; stable, so input order is kept within a pixel.
  std::vector<std::size_t> start(n_pix + 1, 0);
  for (std::size_t i = 0; i < n_pe; ++i) {
    if (pe_pixel[i] >= n_pix) {
      throw std::invalid_argument("build_pulses: primary PE pixel " + std::to_string(pe_pixel[i]) +
                                  " out of range");
    }
    ++start[pe_pixel[i] + 1];
  }
  for (std::size_t p = 0; p < n_pix; ++p) {
    start[p + 1] += start[p];
  }
  std::vector<std::size_t> fill(start.begin(), start.end() - 1);
  std::vector<std::size_t> order(n_pe);
  for (std::size_t i = 0; i < n_pe; ++i) {
    order[fill[pe_pixel[i]]++] = i;
  }

  out.offsets.assign(n_pix + 1, 0);
  out.saturation.assign(n_pix, 1.0);
  out.nsb_included = include_nsb;
  out.signal_spe_mean = spe.mean();
  out.time_origin = time_origin;
  out.grid_origin = time_origin + m.electronics.trace_start;
  out.time.clear();
  out.nominal_time.clear();
  out.amplitude.clear();
  out.is_nsb.clear();
  out.time.reserve(n_pe);
  out.nominal_time.reserve(n_pe);
  out.amplitude.reserve(n_pe);
  out.is_nsb.reserve(n_pe);
  const auto push = [&out](double t, double nominal, double a, std::uint8_t nsb) {
    out.time.push_back(t);
    out.nominal_time.push_back(nominal);
    out.amplitude.push_back(a);
    out.is_nsb.push_back(nsb);
  };

  const double sigma = m.spe.time_jitter;
  // NSB over the trace and trigger windows, from nsb_prehistory before them (see nsb_window).
  const NsbWindow window = nsb_window(m, out.grid_origin);
  const double t_begin = window.begin;
  const double t_end = window.end;
  for (std::size_t p = 0; p < n_pix; ++p) {
    out.offsets[p] = static_cast<std::uint32_t>(out.time.size());
    if (m.pixels.enabled[p] == 0) {
      continue;
    }
    const auto pixel = static_cast<std::uint32_t>(p);
    // SiPM cell saturation: the primary photo-electrons of the pixel scale all its pulses.
    const std::size_t n_primary = start[p + 1] - start[p];
    if (n_primary > detail::nsb_offset) {
      throw std::out_of_range("build_pulses: more than 2^23 primary photoelectrons in one pixel");
    }
    const double saturation =
        (m.detection.pixel_cells > 0 && n_primary > 1)
            ? std::exp(-static_cast<double>(n_primary - 1) / m.detection.pixel_cells)
            : 1.0;
    out.saturation[p] = saturation;
    const double gain = m.pixels.gain_scale[p] * saturation;
    const double offset = m.pixels.time_offset[p]; // NSB pulses only (see below)
    // Event-level transit-time spread of this pixel, one draw for all its primary PEs
    // Drawn once per pixel and event.
    const double transit =
        (m.variations.transit_time_sigma > 0.0 && start[p] < start[p + 1])
            ? m.variations.transit_time_sigma *
                  detail::gaussian(pixel_uniforms(key, Stream::transit_random, pixel, 0))
            : 0.0;

    for (std::size_t q = start[p]; q < start[p + 1]; ++q) {
      const std::size_t k = order[q];
      // The draw index is the rank of the PE within its pixel, so a pixel's draws do not depend
      // on the other pixels.
      const std::uint64_t rank = q - start[p];
      const double a =
          spe.sample(pixel_uniforms(key, Stream::spe_amplitude, pixel, rank)[0]) * gain;
      // pe_time already includes the pixel time offset (detect(), detection.hpp): not added again.
      const double nominal = pe_time[k] + transit;
      double t = nominal;
      if (sigma > 0.0) {
        t += sigma * detail::gaussian(pixel_uniforms(key, Stream::jitter, pixel, rank));
      }
      push(t, nominal, a, 0);
    }

    const double rate = pixel_nsb_rate(m, p);
    if (include_nsb && rate > 0.0) {
      double t_arrival = t_begin;
      for (std::uint64_t j = 0;; ++j) {
        if (j >= detail::nsb_offset) {
          throw std::out_of_range("build_pulses: too many NSB pulses in one pixel");
        }
        const double gap = -std::log(pixel_uniforms(key, Stream::nsb, pixel, j)[0]) / rate;
        t_arrival += gap;
        if (!(t_arrival < t_end)) {
          break;
        }
        const std::uint64_t draw = detail::nsb_offset + j;
        const double a =
            nsb_spe.sample(pixel_uniforms(key, Stream::spe_amplitude, pixel, draw)[0]) * gain;
        const double nominal = t_arrival + offset;
        double t = nominal;
        if (sigma > 0.0) {
          t += sigma * detail::gaussian(pixel_uniforms(key, Stream::jitter, pixel, draw));
        }
        push(t, nominal, a, 1);
      }
    }
  }
  out.offsets[n_pix] = static_cast<std::uint32_t>(out.time.size());
}

// Build the pulses with the signal amplitudes from `spe` and the NSB amplitudes from the same
// sampler (no spe.amplitude_pdf_nsb). A model with an NSB spectrum must use the overload with the
// NSB sampler, so that its NSB amplitudes are never taken from the signal spectrum by mistake.
inline void build_pulses(const CameraModel &m, const SpeSampler &spe, const std::uint32_t *pe_pixel,
                         const double *pe_time, std::size_t n_pe, const EventKey &key,
                         bool include_nsb, double time_origin, PixelPulses &out) {
  if (!m.spe.amplitude_pdf_nsb.x.empty()) {
    throw std::invalid_argument("build_pulses: the model has spe.amplitude_pdf_nsb; pass the NSB "
                                "sampler to the overload with nsb_spe");
  }
  build_pulses(m, spe, spe, pe_pixel, pe_time, n_pe, key, include_nsb, time_origin, out);
}

inline void digitize_samples(const CameraModel &m, const PixelPulses &pulses, std::size_t gain,
                             std::uint64_t first_sample, std::size_t n, const EventKey &key,
                             std::vector<std::uint16_t> &samples,
                             const std::vector<IntensityReference> *references) {
  if (gain >= m.electronics.gains.size()) {
    throw std::invalid_argument("digitize: gain index " + std::to_string(gain) + " out of range");
  }
  const GainChannel &g = m.electronics.gains[gain];
  if (g.max_signal > adc_full_scale) {
    throw std::invalid_argument("digitize: max_signal must not exceed 65535");
  }
  if (first_sample + n > (std::uint64_t{1} << fadc_sample_index_bits)) {
    throw std::invalid_argument("digitize: FADC grid index of 2^20 or more");
  }
  const std::size_t n_pix = m.pixels.size();
  if (pulses.offsets.size() != n_pix + 1) {
    throw std::invalid_argument("digitize: pulses do not match the camera pixels");
  }
  const double dt = 1.0 / m.electronics.sampling_rate;
  const double t0 = pulses.grid_origin + static_cast<double>(first_sample) * dt;
  const double ceiling = std::floor(g.max_signal);
  const std::uint64_t gain_draw = static_cast<std::uint64_t>(gain) << fadc_sample_index_bits;
  // Pedestal offset common to all pixels of this event and gain.
  double event_offset = 0.0;
  if (gain < m.variations.pedestal_event_sigma.size() &&
      m.variations.pedestal_event_sigma[gain] > 0.0) {
    event_offset = m.variations.pedestal_event_sigma[gain] *
                   detail::gaussian(pixel_uniforms(key, Stream::pedestal_event, 0, gain));
  }
  // Expected NSB baseline per sample of one pixel: rate x integral of the readout pulse, per
  // mean photoelectron amplitude. AC coupling subtracts it.
  const double area = pulse_area(g.pulse_shape);

  // Bounds searches repay their cost for long windows and short pulse shapes. Both paths give the
  // same samples (the shape is zero outside its support), so these thresholds only select the
  // faster path: a performance heuristic, not a model parameter. n / 8 is integer division.
  constexpr std::size_t support_search_min_samples = 128;
  constexpr std::size_t support_search_window_divisor = 8;
  const auto &support = g.pulse_shape.x;
  const bool restrict_support =
      n >= support_search_min_samples && !support.empty() &&
      support.back() - support.front() <= dt * (n / support_search_window_divisor);
  const auto accumulate = restrict_support ? detail::accumulate_fadc_pulses<true>
                                           : detail::accumulate_fadc_pulses<false>;
  const FadcKernel kernel =
      g.pulse_shape.x.empty()
          ? FadcKernel{}
          : FadcKernel(g.pulse_shape, g.pulse_shape.x.front(), g.pulse_shape.x.back(), dt,
                       pulses.grid_origin, t0, fadc_phases);
  samples.assign(n_pix * n, 0);
  std::vector<double> signal(n, 0.0);
  // Intensity-dependent templates (accumulate_template_pulses): reference on the phase grid.
  const bool templated = !g.intensity_templates.empty();
  // The reference depends only on the immutable model: use the cached one when given.
  IntensityReference local_reference;
  if (templated && (references == nullptr || gain >= references->size())) {
    local_reference = intensity_reference(g, m.spe.time_jitter, dt / fadc_phases);
  }
  const IntensityReference &reference =
      templated && references != nullptr && gain < references->size() ? (*references)[gain]
                                                                      : local_reference;
  IntensityHistogram intensity_scratch;
  for (std::size_t p = 0; p < n_pix; ++p) {
    const auto pixel = static_cast<std::uint32_t>(p);
    // The sensitivity scales the whole digitized signal: pulses, NSB baseline and noise, but not
    // the pedestal.
    const bool has_sensitivity =
        gain < m.pixels.sensitivity.size() && !m.pixels.sensitivity[gain].empty();
    const double sensitivity = has_sensitivity ? m.pixels.sensitivity[gain][p] : 1.0;
    const double correction = gain < m.pixels.readout_gain_correction.size() &&
                                      !m.pixels.readout_gain_correction[gain].empty()
                                  ? m.pixels.readout_gain_correction[gain][p]
                                  : 1.0;
    double baseline_shift = 0.0;
    if (m.pixels.enabled[p] != 0) {
      const bool from_templates =
          templated && accumulate_template_pulses(pulses, pixel, g, reference, pulses.grid_origin,
                                                  dt, t0, n, signal.data(), intensity_scratch);
      if (from_templates) {
        accumulate_nsb_pulses(pulses, pixel, g.pulse_shape, g.amplitude, pulses.grid_origin, dt, t0,
                              n, signal.data());
      } else {
        accumulate(pulses, pixel, g.pulse_shape, g.amplitude, pulses.grid_origin, dt, t0, n,
                   signal.data(), &kernel);
      }
      if (m.electronics.fadc_ac_coupled && pulses.nsb_included) {
        baseline_shift =
            nsb_baseline_per_sample(g, area, m.pixels.gain_scale[p] * pulses.saturation_of(p),
                                    pixel_nsb_rate(m, p), pulses.signal_spe_mean);
      }
    } else {
      std::fill(signal.begin(), signal.end(), 0.0);
    }
    double base = g.pedestal + event_offset;
    if (gain < m.pixels.pedestal_offset.size() && !m.pixels.pedestal_offset[gain].empty()) {
      base += m.pixels.pedestal_offset[gain][p];
    }
    std::uint16_t *row = samples.data() + p * n;
    for (std::size_t k = 0; k < n; ++k) {
      double raw = (signal[k] - baseline_shift) * correction;
      if (g.noise > 0.0) {
        const std::uint64_t draw = gain_draw + first_sample + static_cast<std::uint64_t>(k);
        raw += g.noise * detail::gaussian(pixel_uniforms(key, Stream::noise, pixel, draw));
      }
      const double v = std::clamp(std::round(base + sensitivity * raw), 0.0, ceiling);
      row[k] = static_cast<std::uint16_t>(v);
    }
  }
}

} // namespace obdeect::camera
