#pragma once

// Run-level realization of the channel variations (docs/camera/model.md, section "variations";
// docs/camera/random-numbers.md, stream run_variation). realize_run draws one value per pixel
// and setting for a (run, telescope) and returns a model that carries the realized values in
// its per-pixel columns. The run-level sigmas of the returned model are zero, so realizing it
// again changes nothing. Event-level settings (transit_time_sigma, pedestal_event_sigma) are
// kept for the telescope task.
//
// Draws use the Philox generator with stage camera, event = run, telescope = telescope, reuse 0
// and identity (pixel << 8) | parameter. A truncated draw uses further Philox blocks (attempts),
// so results do not depend on the order of pixels or on other settings.
//
// Besides the channel draws, realize_run applies the pixel DC-current limit
// (electronics.pixel_current) to the realized NSB rates and
// gains, and sets Trigger::pixel_trigger_disabled. The discriminator output amplitude variation is
// realized into Trigger::pixel_output_amplitude (majority triggers only; the output amplitude
// applies to the discriminator output alone).

#include "obdeect/camera/electronics.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/camera/variations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace obdeect::camera {

namespace realize_detail {

// Parameter index within the identity (pixel << 8) | index.
inline constexpr std::uint64_t p_qe = 0;
inline constexpr std::uint64_t p_gain = 1;
inline constexpr std::uint64_t p_voltage = 2;
inline constexpr std::uint64_t p_threshold = 3;
inline constexpr std::uint64_t p_gate = 4;
inline constexpr std::uint64_t p_time_over_threshold = 5;
inline constexpr std::uint64_t p_transit_error = 6;
inline constexpr std::uint64_t p_transit_compensate = 7;
inline constexpr std::uint64_t p_sensitivity = 8; // + gain channel
inline constexpr std::uint64_t p_pedestal = 16;   // + gain channel
inline constexpr std::uint64_t p_output_amplitude = 24;
inline constexpr std::uint64_t p_pedestal_calibration = 32;
inline constexpr std::size_t max_gains = 8;
inline constexpr std::uint32_t max_attempts = 1000;
// Discriminator output amplitude: nominal value in integer percent of the output amplitude.
inline constexpr double nominal_output_percent = 100.0;

class Draws {
public:
  explicit Draws(const EventKey &key) : key_(key) {}

  // Standard normal deviate of (pixel, parameter) from Philox block `attempt`.
  [[nodiscard]] double normal(std::uint32_t pixel, std::uint64_t param,
                              std::uint32_t attempt = 0) const {
    return detail::gaussian(
        photon_uniforms(key_, Stream::run_variation, (std::uint64_t{pixel} << 8) | param, attempt));
  }

  // Gaussian with the given mean and sigma, conditioned on a positive value by rejection: the
  // draws are repeated while the value is not positive. Not clipping: the result is the Gaussian
  // restricted to positive values.
  [[nodiscard]] double positive(double mean, double sigma, std::uint32_t pixel,
                                std::uint64_t param) const {
    for (std::uint32_t attempt = 0; attempt < max_attempts; ++attempt) {
      const double value = mean + sigma * normal(pixel, param, attempt);
      if (value > 0.0) {
        return value;
      }
    }
    throw std::runtime_error("realize_run: no positive draw within the attempt limit");
  }

private:
  EventKey key_;
};

} // namespace realize_detail

// Realized copy of `nominal` for run `run` and telescope `telescope` (see the header comment).
// Throws std::invalid_argument for an invalid model or more than 8 gain channels, and
// std::runtime_error when a positive-only draw does not converge.
//
// Order of the channel setup:
//   QE -> FADC sensitivity per gain -> gain (divided by QE if flatfielded and by the sensitivity)
//   -> transit time from the voltage (depends on the gain ratio), transit-time error, electronic
//      compensation -> pedestal per gain -> discriminator threshold, gate length, time over
//      threshold, output amplitude
//   -> DC current limit of the pixel (uses the realized NSB rate and gain).
// NSB rates scale with the QE of their pixel.
inline CameraModel realize_run(const CameraModel &nominal, std::uint64_t seed, std::uint32_t run,
                               std::uint32_t telescope) {
  nominal.validate();
  const std::size_t n_gains = nominal.electronics.gains.size();
  if (n_gains > realize_detail::max_gains) {
    throw std::invalid_argument("realize_run: at most 8 gain channels are supported");
  }
  CameraModel m = nominal;
  const Variations &v = nominal.variations;
  const std::size_t n = m.pixels.size();
  const realize_detail::Draws draws(EventKey{seed, run, telescope, 0});

  // Sensitivity sigma per gain. A shared draw uses the draw of gain 0 for
  // all gains; validate() requires equal sigmas then.
  std::vector<double> sensitivity_sigma(n_gains, 0.0);
  for (std::size_t k = 0; k < n_gains && k < v.sensitivity_relative_sigma.size(); ++k) {
    sensitivity_sigma[k] = v.sensitivity_relative_sigma[k];
  }
  bool sensitivity_on = false;
  for (std::size_t k = 0; k < n_gains; ++k) {
    if (sensitivity_sigma[k] > 0.0) {
      sensitivity_on = true;
      m.pixels.sensitivity.resize(n_gains);
      m.pixels.sensitivity[k].assign(n, 1.0);
    }
  }
  if (sensitivity_on) {
    m.pixels.readout_gain_correction.resize(n_gains);
    for (auto &column : m.pixels.readout_gain_correction) {
      if (column.empty()) {
        column.assign(n, 1.0);
      }
    }
  }
  for (std::size_t k = 0; k < n_gains; ++k) {
    if (k < v.pedestal_calibration_sigma.size() && v.pedestal_calibration_sigma[k] > 0.0) {
      m.pixels.pedestal_calibration_offset.resize(n_gains);
      m.pixels.pedestal_calibration_offset[k].assign(n, 0.0);
    }
    if (k < v.pedestal_sigma.size() && v.pedestal_sigma[k] > 0.0) {
      m.pixels.pedestal_offset.resize(n_gains);
      m.pixels.pedestal_offset[k].assign(n, 0.0);
    }
  }
  // The gain follows the voltage only when some of these settings are active. Otherwise the
  // transit-time offsets would be drawn as zero anyway; this keeps a zero-variation model exact.
  const bool voltage_coupling = v.qe_relative_sigma > 0.0 || v.gain_relative_sigma > 0.0 ||
                                v.voltage_relative_sigma > 0.0 || sensitivity_on;

  const bool threshold_on = v.discriminator_threshold_sigma > 0.0;
  const bool gate_on = v.discriminator_gate_length_sigma > 0.0;
  const bool tot_on = v.discriminator_time_over_threshold_sigma > 0.0;
  const bool output_on = v.discriminator_output_var_percent > 0.0 &&
                         m.trigger.kind == TriggerKind::majority &&
                         m.trigger.output_amplitude > 0.0;
  Trigger &t = m.trigger;
  const double gate_nominal = t.gate_length;
  // The realized gate length is used as time over threshold when both nominal values are equal,
  // and the time-over-threshold variation is ignored then.
  const bool tot_follows_gate = t.time_over_threshold == t.gate_length;
  const bool store_tot = tot_follows_gate ? gate_on : tot_on;
  if (threshold_on) {
    t.pixel_threshold_offset.assign(n, 0.0);
  }
  if (gate_on) {
    t.pixel_gate_length.assign(n, gate_nominal);
  }
  if (store_tot) {
    t.pixel_time_over_threshold.assign(n, t.time_over_threshold);
  }
  if (output_on) {
    t.pixel_output_amplitude.assign(n, t.output_amplitude);
  }

  for (std::size_t p = 0; p < n; ++p) {
    const auto pixel = static_cast<std::uint32_t>(p);

    // Quantum efficiency. It scales the photon detection probability; the
    // NSB rate of the pixel follows qe_scale (pixel_nsb_rate), so it is not scaled here again.
    double qe = 1.0;
    if (v.qe_relative_sigma > 0.0) {
      qe = draws.positive(1.0, v.qe_relative_sigma, pixel, realize_detail::p_qe);
      m.pixels.qe_scale[p] *= qe; // the NSB rate follows qe_scale (pixel_nsb_rate)
    }

    // FADC sensitivity per gain. One FADC per channel is assumed.
    double sensitivity0 = 1.0;
    for (std::size_t k = 0; k < n_gains; ++k) {
      if (sensitivity_sigma[k] > 0.0) {
        double s = 0.0;
        if (k > 0 && v.sensitivity_shared_between_gains) {
          s = m.pixels.sensitivity[0][p];
        } else {
          s = draws.positive(1.0, sensitivity_sigma[k], pixel, realize_detail::p_sensitivity + k);
        }
        m.pixels.sensitivity[k][p] = s;
        if (k == 0) {
          sensitivity0 = s;
        }
      }
    }

    if (sensitivity_on) {
      for (std::size_t k = 0; k < n_gains; ++k) {
        const double sensitivity = sensitivity_sigma[k] > 0.0 ? m.pixels.sensitivity[k][p] : 1.0;
        m.pixels.readout_gain_correction[k][p] *= sensitivity0 / sensitivity;
      }
    }

    // Gain. The gain is divided by the sensitivity factor in both branches
    // and by the QE factor when flatfielded. The readout multiplies it back by the sensitivity.
    double gain = 1.0;
    if (v.gain_relative_sigma > 0.0) {
      gain = draws.positive(1.0, v.gain_relative_sigma, pixel, realize_detail::p_gain);
    }
    // Flatfielding divides by the full relative QE of the pixel: the layout factor times the draw
    // (the QE starts from the camera-config value; the gain divides by it). The
    // layout factor is in qe_scale already, so the divisor is qe_scale after the draw above.
    const double qe_full = m.pixels.qe_scale[p] > 0.0 ? m.pixels.qe_scale[p] : 1.0;
    const double gain_ratio = gain / ((v.flatfielding ? qe_full : 1.0) * sensitivity0);
    m.pixels.gain_scale[p] *= gain_ratio;

    // Transit time. The voltage has its own draw and follows the gain ratio
    // through the gain index. The delay is then offset by the transit-time error
    // and reduced by the electronic compensation: the compensation removes the rounded delay, so
    // the residual is delay - step x floor(delay / step + 1/2).
    double delay = 0.0;
    if (voltage_coupling) {
      double voltage = 1.0;
      if (v.voltage_relative_sigma > 0.0) {
        const double fraction = v.voltage.first_dynode_fraction;
        voltage = draws.positive(1.0, v.voltage_relative_sigma / (1.0 - fraction), pixel,
                                 realize_detail::p_voltage);
      }
      if (v.voltage.gain_index > 0.0) {
        voltage *= std::pow(gain_ratio, 1.0 / v.voltage.gain_index);
      }
      delay = (v.voltage.transit_time - v.voltage.transit_time_first_dynode) *
              (1.0 / std::sqrt(voltage) - 1.0);
    }
    if (v.transit_time_error > 0.0) {
      delay += v.transit_time_error * draws.normal(pixel, realize_detail::p_transit_error);
    }
    if (v.transit_time_compensate_step > 0.0) {
      const double step = v.transit_time_compensate_step;
      double error = 0.0;
      if (v.transit_time_compensate_error > 0.0) {
        error = v.transit_time_compensate_error *
                draws.normal(pixel, realize_detail::p_transit_compensate);
      }
      delay -= std::floor((delay + error) / step + 0.5) * step;
    }
    m.pixels.time_offset[p] += delay;

    // Pedestal per gain: Gaussian, not truncated.
    for (std::size_t k = 0; k < n_gains; ++k) {
      if (k < v.pedestal_sigma.size() && v.pedestal_sigma[k] > 0.0) {
        m.pixels.pedestal_offset[k][p] =
            v.pedestal_sigma[k] * draws.normal(pixel, realize_detail::p_pedestal + k);
      }
      if (k < v.pedestal_calibration_sigma.size() && v.pedestal_calibration_sigma[k] > 0.0) {
        m.pixels.pedestal_calibration_offset[k][p] =
            v.pedestal_calibration_sigma[k] *
            draws.normal(pixel, realize_detail::p_pedestal_calibration + k);
      }
    }

    // Discriminator threshold: Gaussian offset, not truncated.
    if (threshold_on) {
      t.pixel_threshold_offset[p] =
          v.discriminator_threshold_sigma * draws.normal(pixel, realize_detail::p_threshold);
    }

    // Discriminator gate length: restricted to positive values.
    double gate = gate_nominal;
    if (gate_on) {
      gate = draws.positive(gate_nominal, v.discriminator_gate_length_sigma, pixel,
                            realize_detail::p_gate);
      t.pixel_gate_length[p] = gate;
    }

    // Time over threshold: clipped at zero, not restricted.
    if (store_tot) {
      if (tot_follows_gate) {
        t.pixel_time_over_threshold[p] = gate;
      } else {
        t.pixel_time_over_threshold[p] =
            std::max(0.0, t.time_over_threshold +
                              v.discriminator_time_over_threshold_sigma *
                                  draws.normal(pixel, realize_detail::p_time_over_threshold));
      }
    }

    // Discriminator output amplitude: integer percent, round(nominal_output_percent + sigma N),
    // not truncated. Rounding is trunc(value + 0.5) for any sign.
    if (output_on) {
      const double percent =
          std::trunc(realize_detail::nominal_output_percent +
                     v.discriminator_output_var_percent *
                         draws.normal(pixel, realize_detail::p_output_amplitude) +
                     0.5);
      t.pixel_output_amplitude[p] =
          t.output_amplitude * percent / realize_detail::nominal_output_percent;
    }
  }

  // Pixel DC-current limit: the anode current in uA of a pixel is
  // rate [GHz] x 1e9 x gain_scale x pm_gain x e [C] x 1e6 x spe_norm, with the realized rate and
  // gain. A pixel at or above the limit, or a pixel that is off, cannot trigger.
  if (nominal.electronics.pixel_current.active) {
    const PixelCurrentLimit &c = nominal.electronics.pixel_current;
    const double per_unit_rate = 1e9 * c.pm_gain * c.elementary_charge_c * 1e6 * c.spe_norm;
    if (t.pixel_trigger_disabled.empty()) {
      t.pixel_trigger_disabled.assign(n, 0);
    }
    for (std::size_t p = 0; p < n; ++p) {
      const double current = pixel_nsb_rate(m, p) * m.pixels.gain_scale[p] * per_unit_rate;
      if (m.pixels.enabled[p] == 0 || current >= c.limit_ua) {
        t.pixel_trigger_disabled[p] = 1;
      }
    }
  }

  // The run-level settings are now realized: zero them, so that realizing the result again
  // changes nothing. The event-level settings are kept for the telescope task.
  m.variations.qe_relative_sigma = 0.0;
  m.variations.gain_relative_sigma = 0.0;
  m.variations.voltage_relative_sigma = 0.0;
  m.variations.sensitivity_relative_sigma.clear();
  m.variations.sensitivity_shared_between_gains = false;
  m.variations.pedestal_sigma.clear();
  m.variations.pedestal_calibration_sigma.clear();
  m.variations.discriminator_threshold_sigma = 0.0;
  m.variations.discriminator_gate_length_sigma = 0.0;
  m.variations.discriminator_time_over_threshold_sigma = 0.0;
  m.variations.transit_time_error = 0.0;
  m.variations.transit_time_compensate_step = 0.0;
  m.variations.transit_time_compensate_error = 0.0;
  m.variations.discriminator_output_var_percent = 0.0;
  // The gain is now flatfielded by the full QE (layout factor times draw). Realizing the result
  // again must not divide by the layout factor a second time, so the flag is cleared here.
  m.variations.flatfielding = false;
  return m;
}

} // namespace obdeect::camera
