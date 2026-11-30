#pragma once

// Electronics kernels of the camera: primary photoelectrons and night-sky background (NSB) to
// per-pixel pulses, pulses to FADC samples, and integrated ADC sums. Units: times ns, amplitudes
// in units of the mean single-photoelectron (SPE) amplitude, rates GHz (per ns), signals counts.
//
// Random-number identities (all keyed by EventKey, see random.hpp):
//   primary PE k of pixel p:  pixel_uniforms(key, spe_amplitude, p, k)  -> SPE amplitude
//                             pixel_uniforms(key, jitter,        p, k)  -> transit-time jitter
//   NSB pulse j of pixel p:   pixel_uniforms(key, nsb,           p, j)  -> exponential gap to pulse
//   j
//                             pixel_uniforms(key, spe_amplitude, p, nsb_offset + j) -> SPE
//                             amplitude pixel_uniforms(key, jitter,        p, nsb_offset + j) ->
//                             jitter
//   FADC noise of pixel p:    pixel_uniforms(key, noise, p, gain * 2^20 + sample)
// nsb_offset = 2^23, so primary draws (k < 2^23) and NSB draws (>= 2^23) never share a counter.
// The primary index k is the position of the PE in the caller's arrays: appending PEs to the end
// leaves the pulses of other PEs unchanged. Draws of one pixel never depend on other pixels.

#include "obdeect/camera/curve.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::camera {

// Per-pixel signal sources of one telescope event: primary PE (pixel, time) and NSB, sorted into
// pixels (CSR). Within a pixel the primary pulses come first (in input order), then the NSB pulses
// (in arrival order). Disabled pixels have no pulses.
struct PixelPulses {
  std::vector<std::uint32_t> offsets; // size n_pixels + 1 (CSR)
  std::vector<double> time;           // ns, after transit-time jitter and pixel time offset
  std::vector<double> amplitude;      // mean-PE units, from SPE pdf * gain_scale[pixel]
  std::vector<std::uint8_t> is_nsb;   // 1 for NSB photoelectrons (truth)
  // True when the NSB background was generated (build_pulses include_nsb). AC coupling subtracts
  // the expected NSB baseline only then.
  bool nsb_included{false};
  // ns, time origin of the event's FADC grid in the photon frame: sample k of the FADC (and the
  // trigger grid, with its offset) lies at grid_origin + k / sampling_rate. Set by build_pulses
  // from fadc_grid_origin (the per-event clock phase); every grid evaluation of the event uses it.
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

// Expected NSB baseline per FADC sample of one pixel on one gain channel (counts): amplitude x
// gain_scale x nsb_rate x integral of the readout pulse (ns), per mean photoelectron. This is the
// sim_telarray fadc_ped_shift (sim_signal.c:986-988, with the pixel background, sim_signal.c:966).
// AC coupling subtracts it from the samples (sim_signal.c:969-972); DC coupling leaves it in them.
// `pulse_area_ns` is pulse_area of the gain's pulse shape.
[[nodiscard]] inline double nsb_baseline_per_sample(const GainChannel &g, double pulse_area_ns,
                                                    double gain_scale, double nsb_rate) {
  return g.amplitude * gain_scale * nsb_rate * pulse_area_ns;
}

// Start of the trigger-path window (ns) on the event grid of origin grid_origin:
// grid_origin + trigger_path_offset (sim_telarray's disc_start, see Electronics). The trigger grid
// is t_start + k * time_step, length trace_length.
[[nodiscard]] inline double trigger_window_start(const Electronics &e, double grid_origin) {
  return grid_origin + e.trigger_path_offset;
}

// Per-event sub-sample phase of the FADC clock (ns): (u - 1/2) * interval with u uniform in (0, 1)
// from Philox (Stream::fadc_phase, one draw per telescope event). sim_telarray draws
// phase_delay = (RandFlat() - 0.5) * fadc_per_channel samples per event (sim_signal.c:1203); the
// model has one FADC per channel (the exporter rejects fadc_per_channel > 1), so the window is
// one sample. The event's FADC grid is shifted by -phase against the photons, as sim_telarray
// shifts its trace by -fadc_delay (sim_telarray.c:3582, sim_signal.c:1204-1208).
[[nodiscard]] inline double fadc_sampling_phase(const EventKey &key, double interval) {
  return (photon_uniforms(key, Stream::fadc_phase, 0)[0] - 0.5) * interval;
}

// Grid origin of the event (ns, photon frame): trace_start - fadc_sampling_phase. Sample k of the
// event's FADC and trigger grids lies at this origin + k / sampling_rate, so trigger path and
// readout share the phase of one realization.
[[nodiscard]] inline double fadc_grid_origin(const CameraModel &m, const EventKey &key) {
  return m.electronics.trace_start - fadc_sampling_phase(key, 1.0 / m.electronics.sampling_rate);
}

// End of a pulse shape table (ns): its last node, 0 for an empty table.
[[nodiscard]] inline double pulse_end(const Curve &c) { return c.x.empty() ? 0.0 : c.x.back(); }

// Pre-history of the NSB (ns). A sample at time T sees a photoelectron at t only if T - t lies in
// the shape's support, so the earliest contributing t is T - pulse_end (the shape's own start only
// truncates). The longest end of the model (FADC gains and discriminator path) plus one sampling
// interval (the discriminator places a pulse at the start of its FADC bin, and the shaping memory
// of the readout) is the pre-history: NSB pulses are generated that far before the earliest grid,
// as sim_telarray does (REVISED_NSB_HANDLING: NSB starts bkg_shape_length bins before the trace,
// sim_signal.c:1941-1955). Without it the first samples miss NSB pulses and fall below the
// stationary baseline that AC coupling subtracts.
[[nodiscard]] inline double nsb_prehistory(const CameraModel &m) {
  double longest = pulse_end(m.trigger.pulse_shape);
  for (const GainChannel &g : m.electronics.gains) {
    longest = std::max(longest, pulse_end(g.pulse_shape));
  }
  return longest + 1.0 / m.electronics.sampling_rate;
}

// NSB window (ns) of the model: [begin, end). It covers the readout trace and the trigger window
// (which differ by trigger_path_offset), extended by nsb_prehistory at the start. The event grid
// is shifted by at most half a sample against trace_start (fadc_sampling_phase), so the end is
// extended by one sample; the start margin already covers the shift. Pulses are generated
// sequentially from begin, so the extension only adds pulses at the end.
struct NsbWindow {
  double begin{};
  double end{};
};

[[nodiscard]] inline NsbWindow nsb_window(const CameraModel &m) {
  const Electronics &e = m.electronics;
  const double trigger_start = e.trace_start + e.trigger_path_offset;
  return NsbWindow{std::min(e.trace_start, trigger_start) - nsb_prehistory(m),
                   std::max(e.trace_start + e.trace_length, trigger_start + e.trace_length) +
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

// Inverse-CDF table of the SPE amplitude pdf. The pdf is piecewise linear between its nodes
// (zero outside them); it is integrated by the trapezoid rule on a grid refined 64 times per
// segment, normalised, and the mean of the normalised pdf is stored. sample() returns the
// amplitude divided by that mean, so the table has mean exactly 1 (up to rounding of the
// quadrature), in units of the mean SPE amplitude.
class SpeSampler {
public:
  // Throws std::invalid_argument for an invalid, negative or zero-integral pdf.
  explicit SpeSampler(const Curve &pdf);

  // Amplitude for a uniform deviate u in [0, 1] (values outside are clamped).
  [[nodiscard]] double sample(double u) const;

  // Mean of the normalised pdf before rescaling (1 for a pdf with unit mean).
  [[nodiscard]] double mean_before_scaling() const { return mean_; }

private:
  std::vector<double> x_;   // amplitude grid before rescaling
  std::vector<double> cdf_; // cumulative distribution at x_ (cdf_[0] = 0, cdf_.back() = 1)
  double mean_{1.0};
};

inline SpeSampler::SpeSampler(const Curve &pdf) {
  pdf.validate("spe.amplitude_pdf");
  if (pdf.x.size() < 2) {
    throw std::invalid_argument("spe.amplitude_pdf needs at least two nodes");
  }
  // Negative values are read as 0 when they are negligible (|y| <= 1e-9 of the peak, e.g. the
  // -1e-64 tails of measured tables): sim_telarray integrates the table as it is, so such values
  // change its distribution by nothing, and the CDF below must stay monotone. Clearly negative
  // values are rejected.
  double peak = 0.0;
  for (const double y : pdf.y) {
    peak = std::max(peak, y);
  }
  for (const double y : pdf.y) {
    if (y < 0.0 && !(-y <= 1e-9 * peak)) {
      throw std::invalid_argument("spe.amplitude_pdf must not be negative (values below -1e-9 of "
                                  "the peak are rejected)");
    }
  }
  const auto clamped = [](double y) { return std::max(0.0, y); };
  constexpr std::size_t refinement = 64;
  const std::size_t segments = pdf.x.size() - 1;
  std::vector<double> gy;
  x_.reserve(segments * refinement + 1);
  gy.reserve(segments * refinement + 1);
  for (std::size_t s = 0; s < segments; ++s) {
    const double x0 = pdf.x[s];
    const double x1 = pdf.x[s + 1];
    const double y0 = clamped(pdf.y[s]);
    const double y1 = clamped(pdf.y[s + 1]);
    for (std::size_t i = 0; i < refinement; ++i) {
      const double f = static_cast<double>(i) / static_cast<double>(refinement);
      x_.push_back(x0 + f * (x1 - x0));
      gy.push_back(y0 + f * (y1 - y0));
    }
  }
  x_.push_back(pdf.x.back());
  gy.push_back(clamped(pdf.y.back()));

  std::vector<double> cum(x_.size(), 0.0);
  std::vector<double> cum_mean(x_.size(), 0.0);
  for (std::size_t i = 1; i < x_.size(); ++i) {
    const double dx = x_[i] - x_[i - 1];
    cum[i] = cum[i - 1] + 0.5 * (gy[i - 1] + gy[i]) * dx;
    cum_mean[i] = cum_mean[i - 1] + 0.5 * (x_[i - 1] * gy[i - 1] + x_[i] * gy[i]) * dx;
  }
  const double total = cum.back();
  if (!(total > 0.0)) {
    throw std::invalid_argument("spe.amplitude_pdf must have a positive integral");
  }
  mean_ = cum_mean.back() / total;
  cdf_.resize(x_.size());
  for (std::size_t i = 0; i < x_.size(); ++i) {
    cdf_[i] = cum[i] / total;
  }
  cdf_.back() = 1.0;
}

inline double SpeSampler::sample(double u) const {
  const double v = std::clamp(u, 0.0, 1.0);
  const auto it = std::upper_bound(cdf_.begin(), cdf_.end(), v);
  const std::size_t hi = std::min(static_cast<std::size_t>(it - cdf_.begin()), cdf_.size() - 1);
  const std::size_t lo = hi - 1;
  const double dc = cdf_[hi] - cdf_[lo];
  const double f = dc > 0.0 ? (v - cdf_[lo]) / dc : 0.0;
  return (x_[lo] + f * (x_[hi] - x_[lo])) / mean_;
}

// Build the pulses of one event. Primary PEs (pe_pixel[i], pe_time[i]) for i in [0, n_pe) plus,
// when include_nsb, NSB as a Poisson point process per enabled pixel with rate nsb_rate[p] (GHz)
// over nsb_window(m) (the trace and trigger windows, extended by nsb_prehistory). Primary PE
// times already include the pixel time offset (detect()); the offset is added to NSB pulses here.
// PEs in disabled pixels produce no pulses. Throws std::invalid_argument for a pixel index out of
// range and std::out_of_range for more than 2^23 primary PEs or NSB pulses in one pixel.
// `out` is overwritten; it is sized once per call.
inline void build_pulses(const CameraModel &m, const SpeSampler &spe, const std::uint32_t *pe_pixel,
                         const double *pe_time, std::size_t n_pe, const EventKey &key,
                         bool include_nsb, PixelPulses &out);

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

// sim_telarray sampling conventions (common/mc_aux.h): the FADC pulse shape is evaluated on
// OVERSAMPLING = 40 phases per sample, the discriminator input has DISC_BITS_PER_BIN = 4 sub-bins
// per sample (sim_signal.c:1466-1487).
inline constexpr int fadc_phases = 40;
inline constexpr int disc_bits_per_bin = 4;

// PE time on the FADC phase grid: the centre of its phase bin, counted from the grid origin
// (sim_signal.c:1475-1478: ibin0 = floor(t/I), is = floor(40 t/I) mod 40, shape at (is + 0.5)/40).
[[nodiscard]] inline double fadc_phase_time(double t, double origin, double interval) {
  return origin + (std::floor((t - origin) / interval * static_cast<double>(fadc_phases)) + 0.5) *
                      interval / static_cast<double>(fadc_phases);
}

// Onset of the discriminator pulse shape (sim_signal.c read_pulse_shape, discriminator part):
// walking down from the peak in sub_step steps, the last point with |shape| >= 1e-3 of the peak,
// plus one sub_step. Returns the first tabulated time if no point qualifies. sim_telarray reads
// the shape from this onset (a shape time, not the file's zero). Linear interpolation here,
// cubic spline in sim_telarray.
[[nodiscard]] inline double discriminator_shape_onset(const Curve &shape, double sub_step) {
  if (shape.x.empty() || shape.x.size() != shape.y.size() || !(sub_step > 0.0)) {
    throw std::invalid_argument("discriminator_shape_onset: needs a shape and sub_step > 0");
  }
  double peak = shape.y.front();
  double tpeak = shape.x.front();
  for (std::size_t i = 1; i < shape.x.size(); ++i) {
    if (shape.y[i] > peak) {
      peak = shape.y[i];
      tpeak = shape.x[i];
    }
  }
  if (!(peak > 0.0)) {
    throw std::invalid_argument("discriminator_shape_onset: shape needs a positive peak");
  }
  const double threshold = 1e-3 * peak;
  double onset = shape.x.front();
  for (double t = tpeak; t >= shape.x.front(); t -= sub_step) {
    if (std::abs(shape.at(t)) >= threshold) {
      onset = t + sub_step;
    }
  }
  return onset;
}

// Analog FADC signal of one pixel on the sample grid t0 + k * interval (bin starts), n samples.
// Sample k takes the pulse shape at the end of its bin, relative to the PE time on the FADC phase
// grid: shape((t0 + (k + 1) interval) - fadc_phase_time(t_j)) (sim_signal.c:1466-1470). origin is
// the FADC grid origin (trace_start). `out` has n entries and is overwritten. Throws
// std::invalid_argument for a pixel outside the pulses or interval <= 0.
inline void accumulate_fadc_pulses(const PixelPulses &pulses, std::uint32_t pixel,
                                   const Curve &shape, double scale, double origin, double interval,
                                   double t0, std::size_t n, double *out) {
  if (!(interval > 0.0)) {
    throw std::invalid_argument("accumulate_fadc_pulses: interval must be > 0");
  }
  if (static_cast<std::size_t>(pixel) + 1 >= pulses.offsets.size()) {
    throw std::invalid_argument("accumulate_fadc_pulses: pixel outside the pulses");
  }
  std::fill(out, out + n, 0.0);
  const std::uint32_t end = pulses.offsets[pixel + 1];
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    const double a = pulses.amplitude[j] * scale;
    const double tq = fadc_phase_time(pulses.time[j], origin, interval);
    for (std::size_t k = 0; k < n; ++k) {
      const double bin_end = t0 + static_cast<double>(k + 1) * interval;
      out[k] += a * shape.at(bin_end - tq);
    }
  }
}

// Discriminator input of one pixel on the trigger grid t0 + k * dt (dt = interval / 4, the
// sub-bin): the pulse of a PE starts at the FADC bin that holds it,
// o = origin + floor((t - origin) / interval) * interval, and the sample at time tau takes
// shape(tau - o + onset), with onset = discriminator_shape_onset(shape, dt). This is the
// sim_telarray placement (sim_signal.c:1479-1487): the pulse is quantised to whole FADC bins, and
// disc_start cancels in the trigger time (see docs/camera/architecture.md). `out` has n entries and
// is overwritten. Throws std::invalid_argument for a pixel outside the pulses or non-positive
// steps.
inline void accumulate_discriminator_pulses(const PixelPulses &pulses, std::uint32_t pixel,
                                            const Curve &shape, double onset, double scale,
                                            double origin, double interval, double t0, double dt,
                                            std::size_t n, double *out) {
  if (!(interval > 0.0) || !(dt > 0.0)) {
    throw std::invalid_argument("accumulate_discriminator_pulses: interval and dt must be > 0");
  }
  if (static_cast<std::size_t>(pixel) + 1 >= pulses.offsets.size()) {
    throw std::invalid_argument("accumulate_discriminator_pulses: pixel outside the pulses");
  }
  std::fill(out, out + n, 0.0);
  const std::uint32_t end = pulses.offsets[pixel + 1];
  for (std::uint32_t j = pulses.offsets[pixel]; j < end; ++j) {
    const double a = pulses.amplitude[j] * scale;
    const double bin_start = origin + std::floor((pulses.time[j] - origin) / interval) * interval;
    for (std::size_t k = 0; k < n; ++k) {
      const double tau = t0 + static_cast<double>(k) * dt;
      out[k] += a * shape.at(tau - bin_start + onset);
    }
  }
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
// pulses that do not match the camera, or grid indices of 2^20 or more.
inline void digitize_samples(const CameraModel &m, const PixelPulses &pulses, std::size_t gain,
                             std::uint64_t first_sample, std::size_t n, const EventKey &key,
                             std::vector<std::uint16_t> &samples);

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
                     double window_start, const EventKey &key,
                     std::vector<std::uint16_t> &samples) {
  digitize_samples(m, pulses, gain,
                   fadc_grid_index(m.electronics, pulses.grid_origin, window_start),
                   m.electronics.n_samples, key, samples);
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

inline void build_pulses(const CameraModel &m, const SpeSampler &spe, const std::uint32_t *pe_pixel,
                         const double *pe_time, std::size_t n_pe, const EventKey &key,
                         bool include_nsb, PixelPulses &out) {
  const std::size_t n_pix = m.pixels.size();
  if (n_pe > 0 && (pe_pixel == nullptr || pe_time == nullptr)) {
    throw std::invalid_argument("build_pulses: primary PE arrays missing");
  }
  if (n_pe > detail::nsb_offset) {
    throw std::out_of_range("build_pulses: more than 2^23 primary photoelectrons per event");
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
  out.nsb_included = include_nsb;
  out.grid_origin = fadc_grid_origin(m, key);
  out.time.clear();
  out.amplitude.clear();
  out.is_nsb.clear();
  out.time.reserve(n_pe);
  out.amplitude.reserve(n_pe);
  out.is_nsb.reserve(n_pe);
  const auto push = [&out](double t, double a, std::uint8_t nsb) {
    out.time.push_back(t);
    out.amplitude.push_back(a);
    out.is_nsb.push_back(nsb);
  };

  const double sigma = m.spe.time_jitter;
  // NSB over the trace and trigger windows, from nsb_prehistory before them (see nsb_window).
  const NsbWindow window = nsb_window(m);
  const double t_begin = window.begin;
  const double t_end = window.end;
  for (std::size_t p = 0; p < n_pix; ++p) {
    out.offsets[p] = static_cast<std::uint32_t>(out.time.size());
    if (m.pixels.enabled[p] == 0) {
      continue;
    }
    const auto pixel = static_cast<std::uint32_t>(p);
    const double gain = m.pixels.gain_scale[p];
    const double offset = m.pixels.time_offset[p]; // NSB pulses only (see below)
    // Event-level transit-time spread of this pixel, one draw for all its primary PEs
    // (sim_signal.c:1814-1816).
    const double transit =
        (m.variations.transit_time_sigma > 0.0 && start[p] < start[p + 1])
            ? m.variations.transit_time_sigma *
                  detail::gaussian(pixel_uniforms(key, Stream::transit_random, pixel, 0))
            : 0.0;

    for (std::size_t q = start[p]; q < start[p + 1]; ++q) {
      const std::size_t k = order[q];
      const double a = spe.sample(pixel_uniforms(key, Stream::spe_amplitude, pixel, k)[0]) * gain;
      // pe_time already includes the pixel time offset (detect(), detection.hpp): not added again.
      double t = pe_time[k] + transit;
      if (sigma > 0.0) {
        t += sigma * detail::gaussian(pixel_uniforms(key, Stream::jitter, pixel, k));
      }
      push(t, a, 0);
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
            spe.sample(pixel_uniforms(key, Stream::spe_amplitude, pixel, draw)[0]) * gain;
        double t = t_arrival + offset;
        if (sigma > 0.0) {
          t += sigma * detail::gaussian(pixel_uniforms(key, Stream::jitter, pixel, draw));
        }
        push(t, a, 1);
      }
    }
  }
  out.offsets[n_pix] = static_cast<std::uint32_t>(out.time.size());
}

inline void digitize_samples(const CameraModel &m, const PixelPulses &pulses, std::size_t gain,
                             std::uint64_t first_sample, std::size_t n, const EventKey &key,
                             std::vector<std::uint16_t> &samples) {
  if (gain >= m.electronics.gains.size()) {
    throw std::invalid_argument("digitize: gain index " + std::to_string(gain) + " out of range");
  }
  const GainChannel &g = m.electronics.gains[gain];
  if (g.max_signal > 65535.0) {
    throw std::invalid_argument("digitize: max_signal must not exceed 65535");
  }
  if (first_sample + n > (std::uint64_t{1} << 20)) {
    throw std::invalid_argument("digitize: FADC grid index of 2^20 or more");
  }
  const std::size_t n_pix = m.pixels.size();
  if (pulses.offsets.size() != n_pix + 1) {
    throw std::invalid_argument("digitize: pulses do not match the camera pixels");
  }
  const double dt = 1.0 / m.electronics.sampling_rate;
  const double t0 = pulses.grid_origin + static_cast<double>(first_sample) * dt;
  const double ceiling = std::floor(g.max_signal);
  const std::uint64_t gain_draw = static_cast<std::uint64_t>(gain) << 20;
  // Pedestal offset common to all pixels of this event and gain (sim_signal.c:1716, 2135).
  double event_offset = 0.0;
  if (gain < m.variations.pedestal_event_sigma.size() &&
      m.variations.pedestal_event_sigma[gain] > 0.0) {
    event_offset = m.variations.pedestal_event_sigma[gain] *
                   detail::gaussian(pixel_uniforms(key, Stream::pedestal_event, 0, gain));
  }
  // Expected NSB baseline per sample of one pixel: rate x integral of the readout pulse, per
  // mean photoelectron amplitude. AC coupling subtracts it (sim_signal.c:969-972, 2104).
  const double area = pulse_area(g.pulse_shape);

  samples.assign(n_pix * n, 0);
  std::vector<double> signal(n, 0.0);
  for (std::size_t p = 0; p < n_pix; ++p) {
    const auto pixel = static_cast<std::uint32_t>(p);
    // The sensitivity scales the whole digitized signal: pulses, NSB baseline and noise, but not
    // the pedestal (sim_signal.c:2124-2135).
    const bool has_sensitivity =
        gain < m.pixels.sensitivity.size() && !m.pixels.sensitivity[gain].empty();
    const double sensitivity = has_sensitivity ? m.pixels.sensitivity[gain][p] : 1.0;
    double baseline_shift = 0.0;
    if (m.pixels.enabled[p] != 0) {
      accumulate_fadc_pulses(pulses, pixel, g.pulse_shape, g.amplitude, pulses.grid_origin, dt, t0,
                             n, signal.data());
      if (m.electronics.fadc_ac_coupled && pulses.nsb_included) {
        baseline_shift =
            nsb_baseline_per_sample(g, area, m.pixels.gain_scale[p], pixel_nsb_rate(m, p));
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
      double raw = signal[k] - baseline_shift;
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
