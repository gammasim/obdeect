#pragma once

// Channel variations of the camera (docs/camera/model.md, section "variations"): the
// pixel-to-pixel and event-to-event spread of the electronics, as settings. Run-level
// settings are drawn once per run and telescope by realize_run (realize.hpp); event-level
// settings are drawn by the telescope task for each event. The schema is in docs/camera/model.md.
//
// Units: relative factors are dimensionless, pedestals counts, thresholds mV, times ns.

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::camera {

// Voltage-to-time relation of a photomultiplier. A relative total voltage v gives the delay
// (transit_time - transit_time_first_dynode) * (1/sqrt(v) - 1).
struct VoltageRelation {
  double transit_time{};              // ns, transit time at nominal voltage
  double transit_time_first_dynode{}; // ns, transit time of the first dynode
  // Fraction of the total voltage at the first dynode, in [0, 1). Ratio of the third to the fourth
  // photomultiplier transit-time setting, or the third alone when the fourth is 0.
  double first_dynode_fraction{};
  // Gain ~ voltage^gain_index. Values <= 0 decouple the gain from the transit time.
  double gain_index{};
};

struct Variations {
  // Run-level: realize_run draws these once per (run, telescope) and then sets them to zero.

  // Relative quantum efficiency per pixel, Gaussian with mean 1, truncated to > 0 by rejection.
  // Also scales the NSB rate of the pixel.
  double qe_relative_sigma{};
  // Relative gain per pixel, Gaussian with mean 1, truncated to > 0 by rejection.
  double gain_relative_sigma{};
  // Relative total voltage per pixel, Gaussian with mean 1 and sigma
  // voltage_relative_sigma / (1 - first_dynode_fraction), truncated to > 0. Shifts the transit
  // time only.
  double voltage_relative_sigma{};
  // Relative FADC sensitivity per pixel and gain, Gaussian with mean 1, truncated to > 0.
  // Index = gain channel (high gain first). Empty = no variation.
  std::vector<double> sensitivity_relative_sigma;
  // True when all gains share one sensitivity draw per pixel: the draw of gain 0 is used for every
  // gain. Requires equal sigmas for all gains (validate).
  bool sensitivity_shared_between_gains{false};
  // Pedestal per pixel and gain, counts, Gaussian with mean 0 and no truncation. Index = gain
  // channel. Empty = no variation.
  std::vector<double> pedestal_sigma;
  // Error of the calibrated pedestal estimate per pixel and gain, counts.
  // Does not change digitized samples; used by calibration-dependent outputs.
  std::vector<double> pedestal_calibration_sigma;
  // Discriminator threshold per pixel, mV, Gaussian with mean 0 and no truncation, added to
  // Trigger::threshold x Trigger::threshold_scale.
  double discriminator_threshold_sigma{};
  // Discriminator gate length per pixel, ns. Gaussian around the nominal gate length, truncated
  // to > 0 by rejection. The result is not rounded to whole discriminator bins.
  double discriminator_gate_length_sigma{};
  // Per pixel time over threshold, ns: Gaussian around Trigger::time_over_threshold, clipped at 0
  // (not rejected). When the nominal value equals the nominal gate length, the realized gate
  // length is used per pixel instead.
  double discriminator_time_over_threshold_sigma{};
  // Transit-time error per pixel, ns, Gaussian with mean 0 added to the transit-time delay of the
  // pixel before compensation. A uniform error within one FADC bin is not represented.
  double transit_time_error{};
  // Electronic transit-time compensation, ns. The delay is rounded to whole steps (ns) and the
  // rounded value is removed; the residual remains. 0 = no compensation.
  double transit_time_compensate_step{};
  // Error of the compensation evaluation, ns, Gaussian with mean 0 added to the delay before the
  // rounding.
  double transit_time_compensate_error{};
  // Discriminator output amplitude variation, percent: per pixel, the output amplitude is
  // round(100 + sigma x N(0,1)) percent of nominal. Realized into Trigger::pixel_output_amplitude.
  double discriminator_output_var_percent{};

  // Event-level: the telescope task draws these for each event. realize_run keeps them.

  // Transit time per pixel and event, ns, Gaussian with mean 0. Applied to the primary
  // photoelectrons of the pixel in that event.
  double transit_time_sigma{};
  // Pedestal offset common to all pixels of one event, counts, per gain channel. Gaussian with
  // mean 0 relative to the nominal pedestal, drawn per event. Empty = no variation.
  std::vector<double> pedestal_event_sigma;

  // Configuration of the draws.
  // When set, the gain is adjusted by the QE and sensitivity draws, so the readout amplitude per
  // photoelectron is flatfielded.
  bool flatfielding{true};
  VoltageRelation voltage;

  // True when any run-level setting is non-zero.
  [[nodiscard]] bool run_level_active() const;

  // Throws std::invalid_argument for negative, non-finite or inconsistent values. Per-gain lists
  // are empty or have one value per gain channel.
  void validate(std::size_t n_gains) const;
};

inline bool Variations::run_level_active() const {
  const auto nonzero = [](const std::vector<double> &v) {
    for (const double x : v) {
      if (x != 0.0) {
        return true;
      }
    }
    return false;
  };
  return qe_relative_sigma != 0.0 || gain_relative_sigma != 0.0 || voltage_relative_sigma != 0.0 ||
         nonzero(sensitivity_relative_sigma) || nonzero(pedestal_sigma) ||
         nonzero(pedestal_calibration_sigma) || discriminator_threshold_sigma != 0.0 ||
         discriminator_gate_length_sigma != 0.0 || discriminator_time_over_threshold_sigma != 0.0 ||
         transit_time_error != 0.0 || transit_time_compensate_step != 0.0 ||
         discriminator_output_var_percent != 0.0;
}

inline void Variations::validate(std::size_t n_gains) const {
  const auto fail = [](const std::string &what) {
    throw std::invalid_argument("camera model variations: " + what);
  };
  const auto non_negative = [&fail](double value, const char *name) {
    if (!(value >= 0.0) || !std::isfinite(value)) {
      fail(std::string(name) + " must be finite and >= 0");
    }
  };
  const auto per_gain = [&fail, n_gains](const std::vector<double> &values, const char *name) {
    if (!values.empty() && values.size() != n_gains) {
      fail(std::string(name) + " needs one value per gain channel or none");
    }
    for (const double x : values) {
      if (!(x >= 0.0) || !std::isfinite(x)) {
        fail(std::string(name) + " must be finite and >= 0");
      }
    }
  };
  non_negative(qe_relative_sigma, "qe_relative_sigma");
  non_negative(gain_relative_sigma, "gain_relative_sigma");
  non_negative(voltage_relative_sigma, "voltage_relative_sigma");
  per_gain(sensitivity_relative_sigma, "sensitivity_relative_sigma");
  per_gain(pedestal_sigma, "pedestal_sigma");
  per_gain(pedestal_calibration_sigma, "pedestal_calibration_sigma");
  if (sensitivity_shared_between_gains) {
    for (const double x : sensitivity_relative_sigma) {
      if (x != sensitivity_relative_sigma.front()) {
        fail("sensitivity_shared_between_gains needs one sensitivity_relative_sigma for all gains");
      }
    }
  }
  non_negative(transit_time_error, "transit_time_error");
  non_negative(transit_time_compensate_step, "transit_time_compensate_step");
  non_negative(transit_time_compensate_error, "transit_time_compensate_error");
  non_negative(discriminator_output_var_percent, "discriminator_output_var_percent");
  non_negative(discriminator_threshold_sigma, "discriminator_threshold_sigma");
  non_negative(discriminator_gate_length_sigma, "discriminator_gate_length_sigma");
  non_negative(discriminator_time_over_threshold_sigma, "discriminator_time_over_threshold_sigma");
  non_negative(transit_time_sigma, "transit_time_sigma");
  per_gain(pedestal_event_sigma, "pedestal_event_sigma");
  if (!std::isfinite(voltage.transit_time) || !std::isfinite(voltage.transit_time_first_dynode) ||
      !std::isfinite(voltage.gain_index)) {
    fail("voltage relation must be finite");
  }
  if (!(voltage.first_dynode_fraction >= 0.0 && voltage.first_dynode_fraction < 1.0)) {
    fail("voltage.first_dynode_fraction must be in [0, 1)");
  }
}

} // namespace obdeect::camera
