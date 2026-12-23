#pragma once

// Telescope task (docs/camera/physics.md): the camera of one telescope for one event and
// reuse, from photons in the C frame to the local trigger, and the readout of the same signal
// and noise realization after the array decision.
//
// Order of work: detection -> primary photoelectrons (canonical order) ->
// pulses with NSB -> trigger-path signals -> local trigger -> (array decision) -> readout. The
// task keeps its workspace (pulses, trigger samples) until the readout, so the readout never
// redraws a random number. Results depend only on the photons, the model and the event key,
// never on photon chunking or worker count.

#include "obdeect/camera/detection.hpp"
#include "obdeect/camera/electronics.hpp"
#include "obdeect/camera/geometry.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/camera/trigger.hpp"

#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::camera {

// Immutable per-camera state shared by all tasks of that camera: the validated model, its pixel
// index and the single-photoelectron samplers of the signal and of the NSB (the NSB sampler is the
// signal sampler when the model has no spe.amplitude_pdf_nsb).
class CompiledCamera {
public:
  explicit CompiledCamera(CameraModel model)
      : model_(validated(std::move(model))), index_(model_),
        filter_envelope_(camera_filter_envelope(model_)),
        spe_(model_.spe.amplitude_pdf, "spe.amplitude_pdf"),
        nsb_spe_(model_.spe.amplitude_pdf_nsb.x.empty()
                     ? spe_
                     : SpeSampler(model_.spe.amplitude_pdf_nsb, "spe.amplitude_pdf_nsb")) {
    references_ = intensity_references(model_);
    const Trigger &t = model_.trigger;
    n_trigger_steps_ =
        steps(trigger_window_length(model_.electronics), t.time_step, "trigger.time_step");
    if (t.kind == TriggerKind::digital_sum) {
      const double fadc_step = 1.0 / model_.electronics.sampling_rate;
      if (std::abs(t.time_step - fadc_step) > 1e-9 * fadc_step) {
        throw std::invalid_argument(
            "camera model: a digital sum is evaluated on the FADC samples; trigger.time_step "
            "must equal 1 / sampling_rate");
      }
    } else {
      // Discriminator paths: the pulse shape (clamped cubic spline) is read from its onset on the
      // sub-bin grid of one FADC sample.
      disc_shape_ = SplineCurve(t.pulse_shape);
      disc_onset_ = discriminator_shape_onset(
          disc_shape_, 1.0 / (model_.electronics.sampling_rate * disc_bits_per_bin));
    }
  }

  [[nodiscard]] const CameraModel &model() const { return model_; }
  [[nodiscard]] const PixelIndex &index() const { return index_; }
  // Angle-independent filter envelope of the model (empty without a filter), for qe_weight.
  [[nodiscard]] const Curve &filter_envelope() const { return filter_envelope_; }
  [[nodiscard]] const SpeSampler &spe() const { return spe_; }
  [[nodiscard]] const SpeSampler &nsb_spe() const { return nsb_spe_; }
  [[nodiscard]] std::size_t trigger_steps() const { return n_trigger_steps_; }
  [[nodiscard]] double discriminator_onset() const { return disc_onset_; }
  [[nodiscard]] const SplineCurve &discriminator_shape() const { return disc_shape_; }
  // Intensity reference of each gain (see intensity_references), built once per camera.
  [[nodiscard]] const std::vector<IntensityReference> &references() const { return references_; }

private:
  static CameraModel validated(CameraModel m) {
    m.validate();
    return m;
  }

  static std::size_t steps(double length, double step, const char *name) {
    const double n = std::floor(length / step + 1e-9);
    if (!(n >= 1.0) || n > 1e8) {
      throw std::invalid_argument(std::string("camera model: trigger window length / ") + name +
                                  " must give 1 to 10^8 steps");
    }
    return static_cast<std::size_t>(n);
  }

  CameraModel model_;
  PixelIndex index_;
  Curve filter_envelope_;
  SpeSampler spe_;
  SpeSampler nsb_spe_;
  std::size_t n_trigger_steps_{};
  SplineCurve disc_shape_;
  double disc_onset_{};
  std::vector<IntensityReference> references_;
};

// Per-worker scratch space, reused between tasks (no allocation once sizes are reached).
struct TelescopeWorkspace {
  PhotoElectrons photoelectrons;
  DetectionCounts counts;
  PixelPulses pulses;
  std::vector<double> trigger_signal;
  std::vector<std::uint16_t> trigger_samples;
  // trigger_samples hold the gain-0 FADC samples of the pulses of this event, from grid index 0, n
  // per pixel (digital-sum triggers); the readout copies them instead of drawing the same noise.
  bool trigger_samples_valid{false};
  std::size_t trigger_samples_per_pixel{0};
  std::vector<double> pixel_pedestal;
  std::vector<std::size_t> order;
  std::vector<std::uint32_t> sorted_pixel;
  std::vector<double> sorted_time;
  std::vector<double> median_scratch;
};

// Skip cut of a telescope event (trigger.min_photons, trigger.min_photoelectrons;
// docs/camera/model.md). The photons entering the camera (sum of the weights before detection) and
// the primary photoelectrons are compared with the minima. A minimum of 0 never skips, since the
// weights and the counts are not negative.
[[nodiscard]] inline bool below_min_photons(const Trigger &t, double photons) {
  return photons < t.min_photons;
}

[[nodiscard]] inline bool below_min_photoelectrons(const Trigger &t, std::uint64_t photoelectrons) {
  return photoelectrons < t.min_photoelectrons;
}

// Digital-sum pedestal per pixel (counts): the gain-0 pedestal with the realized per-pixel
// offset and calibration error, plus the mean NSB baseline when the FADC is DC coupled and NSB
// is in the signal. The event-level pedestal offset is not included. The kernel truncates it.
inline void digital_pedestal(const CameraModel &m, const PixelPulses &pulses,
                             std::vector<double> &out) {
  const GainChannel &g0 = m.electronics.gains[0];
  const double area = pulse_area(g0.pulse_shape);
  const bool offsets = !m.pixels.pedestal_offset.empty() && !m.pixels.pedestal_offset[0].empty();
  const bool calibration = !m.pixels.pedestal_calibration_offset.empty() &&
                           !m.pixels.pedestal_calibration_offset[0].empty();
  const bool dc_nsb = !m.electronics.fadc_ac_coupled && pulses.nsb_included;
  const std::size_t n_pix = m.pixels.size();
  out.assign(n_pix, g0.pedestal);
  for (std::size_t p = 0; p < n_pix; ++p) {
    if (offsets) {
      out[p] += m.pixels.pedestal_offset[0][p];
    }
    if (calibration)
      out[p] += m.pixels.pedestal_calibration_offset[0][p];
    if (dc_nsb && m.pixels.enabled[p] != 0) {
      out[p] += nsb_baseline_per_sample(g0, area, m.pixels.gain_scale[p] * pulses.saturation_of(p),
                                        pixel_nsb_rate(m, p), pulses.signal_spe_mean);
    }
  }
}

// Median photoelectron time (ns) of the n >= 1 arrival times t. Odd n: the middle value. Even n:
// the mean of the upper pair t[n/2] and t[n/2 + 1] (0-based, sorted ascending). This is
// sim_telarray's rule (sim_telarray/common/sim_telarray.c:3587-3590), kept for parity. It reads
// past the end for n = 2, where the mean of the two values is used here. `scratch` is overwritten
// (the sort), t is not.
[[nodiscard]] inline double median_arrival_time(std::vector<double> &scratch, const double *t,
                                                std::size_t n) {
  scratch.assign(t, t + n);
  std::sort(scratch.begin(), scratch.end());
  if (n % 2 == 1) {
    return scratch[n / 2];
  }
  if (n == 2) {
    return 0.5 * (scratch[0] + scratch[1]);
  }
  return 0.5 * (scratch[n / 2] + scratch[n / 2 + 1]);
}

// Time origin t0 of a telescope event (ns, photon frame):
//  - an event with photoelectrons: t0 = median photoelectron time - fadc_delay;
//  - an event without photoelectrons: t0 = 0, and no clock phase is drawn;
//  - a calibration (no-signal) event: t0 = -fadc_delay.
// The trace, trigger grid and readout are relative to t0 (trace_start is measured from it).
[[nodiscard]] inline double event_time_origin(const CameraModel &m, const EventKey &key,
                                              std::optional<double> median) {
  if (!median) {
    return 0.0;
  }
  return *median - fadc_delay(m, key);
}

struct LocalTrigger {
  TriggerResult trigger; // times in the photon frame (readout and reports convert them)
  double time_origin{};  // ns, t0 of the event (photon frame)
  std::uint64_t primary_photoelectrons{};
  std::uint64_t nsb_photoelectrons{};
};

// Start a task: clears the workspace.
inline void begin_task(TelescopeWorkspace &ws) {
  ws.photoelectrons.clear();
  ws.counts = DetectionCounts{};
}

// Add one photon chunk (C frame) of the telescope and event.
// Fractional (efficiency-corrected) weights are rejected unless allow_weighted: thinning upstream
// inflates the per-event photoelectron variance by N p^2 (1 - f) / f against an unthinned
// control (test_statistics.cpp), so such photons do not reproduce the trigger response. Unit
// photons and integer bunches are sampled exactly.
inline void add_photons(const CompiledCamera &camera, const obdeect::stream::PhotonChunk &chunk,
                        const EventKey &key, TelescopeWorkspace &ws, bool allow_weighted = false) {
  if (!allow_weighted && chunk.has(obdeect::stream::Column::w)) {
    for (const float w : chunk[obdeect::stream::Column::w]) {
      if (w != std::floor(w)) {
        throw std::invalid_argument(
            "photon chunk has fractional weights (efficiency-corrected photons); their "
            "photoelectron fluctuations differ from unthinned light: pass allow_weighted to "
            "accept them");
      }
    }
  }
  const PixelIndex &index = camera.index();
  detect(
      camera.model(), camera.filter_envelope(),
      [&index](double x, double y, double z, double cx, double cy, double cz) {
        return index.locate(x, y, z, cx, cy, cz);
      },
      chunk, key, ws.photoelectrons, ws.counts);
}

// Signals, NSB and the local trigger of the photoelectrons added so far. Photoelectrons are put
// in canonical order (photon index, then order of creation within the photon) before any
// further random draw, so chunk order does not matter. With include_nsb the model's per-pixel
// NSB rates supply the background; the caller must not also pass simulated NSB photons.
// The event's time origin is the median of the primary photoelectron arrival times minus
// fadc_delay (see event_time_origin); calibration = true takes the no-signal origin of
// calibration events instead, whatever the photoelectrons. Reported trigger times
// are photon-frame.
inline LocalTrigger local_trigger(const CompiledCamera &camera, const EventKey &key,
                                  bool include_nsb, TelescopeWorkspace &ws,
                                  bool calibration = false) {
  const CameraModel &m = camera.model();
  const PhotoElectrons &pe = ws.photoelectrons;
  const std::size_t n_pe = pe.size();
  ws.trigger_samples_valid = false;
  ws.order.resize(n_pe);
  std::iota(ws.order.begin(), ws.order.end(), std::size_t{0});
  std::stable_sort(ws.order.begin(), ws.order.end(),
                   [&pe](std::size_t a, std::size_t b) { return pe.photon[a] < pe.photon[b]; });
  ws.sorted_pixel.resize(n_pe);
  ws.sorted_time.resize(n_pe);
  for (std::size_t i = 0; i < n_pe; ++i) {
    ws.sorted_pixel[i] = pe.pixel[ws.order[i]];
    ws.sorted_time[i] = pe.time[ws.order[i]];
  }
  double origin = 0.0;
  if (calibration) {
    origin = -fadc_delay(m, key);
  } else if (n_pe > 0) {
    origin = event_time_origin(m, key,
                               median_arrival_time(ws.median_scratch, ws.sorted_time.data(), n_pe));
  }
  build_pulses(m, camera.spe(), camera.nsb_spe(), ws.sorted_pixel.data(), ws.sorted_time.data(),
               n_pe, key, include_nsb, origin, ws.pulses);

  const std::size_t n_pix = m.pixels.size();
  const std::size_t n_steps = camera.trigger_steps();
  const Trigger &t = m.trigger;
  ws.trigger_signal.resize(n_pix * n_steps);
  TriggerInput in;
  in.n_pixels = n_pix;
  in.n_steps = n_steps;
  // The trigger grid starts at the trigger-path window of the event grid (grid origin +
  // trigger_path_offset). The reported trigger times are in the discriminator frame
  // (report_offset = -trigger_path_offset), and the readout is anchored to them.
  in.t0 = trigger_window_start(m.electronics, ws.pulses.grid_origin);
  in.dt = t.time_step;
  in.report_offset = -m.electronics.trigger_path_offset;
  if (t.kind == TriggerKind::digital_sum) {
    // FADC samples of the first gain over the whole trace: the same noise as the readout.
    digitize_samples(m, ws.pulses, 0, 0, n_steps, key, ws.trigger_samples, &camera.references());
    ws.trigger_samples_valid = true;
    ws.trigger_samples_per_pixel = n_steps;
    std::transform(ws.trigger_samples.begin(), ws.trigger_samples.end(), ws.trigger_signal.begin(),
                   [](std::uint16_t v) { return static_cast<double>(v); });
    digital_pedestal(m, ws.pulses, ws.pixel_pedestal);
    in.pixel_pedestal = ws.pixel_pedestal.data();
    in.pedestal = m.electronics.gains[0].pedestal;
  } else {
    const SplineCurve &disc_shape = camera.discriminator_shape();
    const double fadc_interval = 1.0 / m.electronics.sampling_rate;
    const DiscriminatorKernel kernel =
        disc_shape.nodes.x.empty()
            ? DiscriminatorKernel{}
            : DiscriminatorKernel(disc_shape, disc_shape.nodes.x.front(), disc_shape.nodes.x.back(),
                                  camera.discriminator_onset(), ws.pulses.grid_origin,
                                  fadc_interval, in.t0, in.dt);
    for (std::size_t p = 0; p < n_pix; ++p) {
      accumulate_discriminator_pulses(ws.pulses, static_cast<std::uint32_t>(p), disc_shape,
                                      camera.discriminator_onset(), t.amplitude,
                                      ws.pulses.grid_origin, fadc_interval, in.t0, in.dt, n_steps,
                                      ws.trigger_signal.data() + p * n_steps, &kernel);
    }
    // AC-coupled discriminators subtract the expected NSB baseline of each pixel: the trigger
    // amplitude x signal_spe_mean x gain_scale x rate x integral of the trigger pulse (see
    // nsb_baseline, the same convention as the FADC baseline). Only when the NSB background is part
    // of the pulses.
    if (m.electronics.disc_ac_coupled && ws.pulses.nsb_included) {
      // The integral of the spline the discriminator reads, so the baseline matches the pulse
      // the discriminator sees.
      const double area = camera.discriminator_shape().area();
      for (std::size_t p = 0; p < n_pix; ++p) {
        if (m.pixels.enabled[p] == 0 || !(pixel_nsb_rate(m, p) > 0.0)) {
          continue;
        }
        const double shift =
            nsb_baseline(t.amplitude, area, m.pixels.gain_scale[p] * ws.pulses.saturation_of(p),
                         pixel_nsb_rate(m, p), ws.pulses.signal_spe_mean);
        double *row = ws.trigger_signal.data() + p * n_steps;
        for (std::size_t k = 0; k < n_steps; ++k) {
          row[k] -= shift;
        }
      }
    }
  }
  in.signal = ws.trigger_signal.data();

  LocalTrigger out;
  out.time_origin = ws.pulses.time_origin;
  evaluate_trigger(m, in, out.trigger);
  for (const std::uint8_t nsb : ws.pulses.is_nsb) {
    if (nsb != 0) {
      ++out.nsb_photoelectrons;
    } else {
      ++out.primary_photoelectrons;
    }
  }
  return out;
}

// Start of the readout window for a telescope trigger time (ns): trigger time + readout_offset,
// moved down to the FADC grid of the event (grid_origin), then clamped so that the window lies in
// the trace: istart = trigger_time / interval - sum_offset, to 0 below and to fadc_bins - sum_bins
// above. A trigger before the trace (or after its end) reads out the first (or last) window of the
// trace; no valid model fails here.
[[nodiscard]] inline double readout_start(const Electronics &e, double grid_origin,
                                          double trigger_time) {
  const double dt = 1.0 / e.sampling_rate;
  const double k = std::floor((trigger_time + e.readout_offset - grid_origin) / dt + 1e-9);
  const double trace_bins = std::floor(e.trace_length / dt + 1e-9);
  const double last = std::max(0.0, trace_bins - static_cast<double>(e.n_samples));
  return grid_origin + std::clamp(k, 0.0, last) * dt;
}

// Readout of the realization of local_trigger: n_samples per pixel and gain, row-major
// [gain][pixel][sample]. `trigger_time` is the telescope trigger time used for the window (for a
// forced readout of an untriggered telescope, the time the caller assigns).
inline void readout(const CompiledCamera &camera, const EventKey &key, double trigger_time,
                    const TelescopeWorkspace &ws, std::vector<std::uint16_t> &samples) {
  const CameraModel &m = camera.model();
  const double start = readout_start(m.electronics, ws.pulses.grid_origin, trigger_time);
  const std::size_t per_gain = m.pixels.size() * m.electronics.n_samples;
  samples.resize(per_gain * m.electronics.gains.size());
  std::vector<std::uint16_t> one;
  const std::size_t n_samples = m.electronics.n_samples;
  const std::uint64_t first = fadc_grid_index(m.electronics, ws.pulses.grid_origin, start);
  for (std::size_t g = 0; g < m.electronics.gains.size(); ++g) {
    if (g == 0 && ws.trigger_samples_valid && first + n_samples <= ws.trigger_samples_per_pixel) {
      // Same function of the same pulses and noise keys as the trigger path: a slice of it.
      one.resize(per_gain);
      for (std::size_t p = 0; p < m.pixels.size(); ++p) {
        const std::uint16_t *row =
            ws.trigger_samples.data() + p * ws.trigger_samples_per_pixel + first;
        std::copy(row, row + n_samples, one.begin() + static_cast<std::ptrdiff_t>(p * n_samples));
      }
    } else {
      digitize(m, ws.pulses, g, start, key, one, &camera.references());
    }
    std::copy(one.begin(), one.end(), samples.begin() + static_cast<std::ptrdiff_t>(g * per_gain));
  }
}

} // namespace obdeect::camera
