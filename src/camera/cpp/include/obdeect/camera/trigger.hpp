#pragma once

// Local trigger of one camera: the trigger groups of a CameraModel evaluated on a uniform time
// grid. The caller prepares the trigger-path signal of every pixel (one row per pixel, one
// column per step, time t0 + k * dt with dt = m.trigger.time_step):
//   analog_sum, majority: discriminator-path signal in mV, amplitude scaling included;
//   digital_sum: FADC counts of the trigger gain per sample (integer values), pedestal NOT
//                subtracted; the kernel subtracts it when dsum_pedsub is set.
// Majority pre-summation (presum_from, head[a,b] lists): the signal rows of a head's
// sources are added to the head's row before its discriminator; the sources have no discriminator
// (see the majority section below).
//
// The analog and majority kernels evaluate on a discriminator sub-bin grid. Their step is one
// sub-bin: dt = (1 / sampling_rate) / 4, i.e. four sub-bins per FADC sample.
//
// Conventions shared by all kinds:
//   - Pixel and group order are the model order. Groups are evaluated independently; each group
//     reports its first trigger time. The camera trigger is the earliest group time (lowest group
//     index on ties).
//   - Masked pixels (enabled = 0) are ignored by every kind. Trigger-disabled pixels
//     (pixel_trigger_disabled = 1, e.g. above the current limit) never fire a discriminator but
//     still contribute to analog and digital sums (the sums do not check the flag). A required
//     member that is ignored prevents its group from firing.
//   - Group times include m.trigger.delay. Result time = group time of first_group.
//   - Times are sample times (t0 + k * dt); no interpolation between steps.

#include "obdeect/camera/model.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::camera {

struct TriggerResult {
  bool triggered{false};
  // ns: group trigger time of first_group (earliest group, delay included). NaN if not triggered.
  double time{std::numeric_limits<double>::quiet_NaN()};
  // Group index giving the earliest trigger (lowest index on ties); 0 if not triggered.
  std::uint32_t first_group{};
  std::vector<std::uint8_t> group_fired; // per group
  std::vector<double> group_time;        // per group (ns, delay included), NaN if not fired
  // Majority only: per pixel, 1 if its discriminator fired (the trigger pixels of the telescope);
  // empty for the other trigger kinds and for a skipped event.
  std::vector<std::uint8_t> pixel_fired;
};

struct TriggerInput {
  const double *signal{nullptr}; // [n_pixels][n_steps], row-major
  std::size_t n_pixels{};
  std::size_t n_steps{};
  double t0{};       // ns, time of step 0
  double dt{};       // ns, must equal m.trigger.time_step (relative 1e-9)
  double pedestal{}; // counts, digital_sum only: common pedestal of all pixels
  // Digital sum only, optional: pedestal per pixel (counts, indexed by pixel; overrides `pedestal`
  // when non-null). The calibrated per-pixel pedestal, including the mean NSB baseline of
  // DC-coupled FADCs, is subtracted; the telescope task fills it.
  const double *pixel_pedestal{nullptr};
  // ns added to the reported times (group and camera trigger times, readout reference). The
  // analog and majority kinds report in the discriminator frame (trace time - trigger_path_offset);
  // the readout is anchored to it.
  double report_offset{};
};

// Amplitudes and multiplicity offsets are in integer percent of the nominal amplitude (1 = 1 %).
inline constexpr int percent_per_unit = 100;
// Sentinel for no limit on the digital-sum presum patch (2^24 - 1, dimensionless).
inline constexpr std::int64_t dsum_presum_unlimited = (std::int64_t{1} << 24) - 1;

namespace detail {

// A pixel contributes to analog and digital sums when it is enabled.
inline bool sum_active(const Pixels &pixels, std::size_t i) { return pixels.enabled[i] != 0; }

// A pixel's discriminator can fire when it is enabled and not trigger-disabled.
inline bool trigger_active(const Trigger &t, const Pixels &pixels, std::size_t i) {
  return pixels.enabled[i] != 0 &&
         (t.pixel_trigger_disabled.empty() || t.pixel_trigger_disabled[i] == 0);
}

// Steps in a duration (ns, >= 0) rounded half up: (int)(ns / dt + 0.5).
inline long long steps_of(double ns, double dt) {
  return static_cast<long long>(std::floor(ns / dt + 0.5));
}

// Majority parameters in trigger steps.
struct MajoritySteps {
  long long gate{1};      // output gate length (steps, >= 1)
  bool strict{false};     // strict gate: one gate per over-threshold episode
  long long min_over{0};  // time over threshold of a discriminator (steps)
  double min_sigsum{0.0}; // integral of (signal - threshold) over threshold (mV steps)
  long long min_n{0};     // group minimum time over threshold (steps)
  double q_min{0.0};      // group minimum integral of the excess (pixel steps)
  long long rise{0};      // output rise (steps); <= 1 means none
  long long fall{0};      // output fall (steps); <= 1 means none
  bool logic{true};       // rise and fall both 0: binary logic, otherwise amplitude sums
  long long offset{-50};  // multiplicity offset (percent, rounded to whole percent)
};

inline MajoritySteps majority_steps(const Trigger &t, double sampling_rate) {
  MajoritySteps s;
  const double dt = t.time_step;
  const double interval = 1.0 / sampling_rate; // ns per FADC sample
  const double disc_bins = interval / dt;      // discriminator sub-bins per FADC sample
  s.gate = std::max(1LL, steps_of(std::abs(t.gate_length), dt));
  s.strict = t.gate_strict;
  s.min_over = steps_of(t.time_over_threshold, dt);
  s.min_sigsum = t.sigsum_over_threshold / dt;
  s.min_n = steps_of(t.min_time, dt);
  s.q_min = t.output_amplitude != 0.0 ? t.min_sigsum / t.output_amplitude / dt : 0.0;
  // Rise steps: (int)((rise_time x 4 + 0.5) / interval).
  s.rise = t.output_rise_time > 0.0
               ? static_cast<long long>((t.output_rise_time * disc_bins + 0.5) / interval)
               : 0;
  s.fall = t.output_fall_time > 0.0
               ? static_cast<long long>((t.output_fall_time * disc_bins + 0.5) / interval)
               : 0;
  s.logic = s.rise == 0 && s.fall == 0;
  // Offset in whole percent, rounded half up. The cast truncates, so 100 is added before it and
  // removed after it.
  s.offset =
      static_cast<long long>(percent_per_unit * t.multiplicity_offset + (percent_per_unit + 0.5)) -
      percent_per_unit;
  return s;
}

// Per-pixel discriminator state of the majority kernel, filled once per evaluation.
struct MajorityPixels {
  std::vector<std::uint8_t> fired; // per pixel: 1 if the discriminator fired at any step
  std::vector<std::uint8_t> bits;  // [pixel][step]: discriminator output gate (0 or 1)
  std::vector<std::int32_t> out;   // [pixel][step]: output in percent (amplitude mode only)
  std::vector<std::int32_t> scale; // per pixel: full output in percent
};

// Discriminator of one pixel. The level is
// over threshold while the signal is at or above it; hysteresis lowers the level only while an
// over-threshold episode lasts. The discriminator fires at a step when the episode has lasted
// min_over steps and the integral of (signal - level) over the episode is at least min_sigsum.
// A firing step sets the output gate (gate steps from that step); a strict gate starts only
// when no gate is open. Returns true if the discriminator fired at any step.
inline bool discriminator_pixel(const Trigger &t, const MajoritySteps &s, const double *row,
                                std::size_t n, double level, std::uint8_t *bits) {
  std::fill(bits, bits + n, std::uint8_t{0});
  bool fired = false;
  long long over = 0;       // steps of the current episode over threshold
  double excess = 0.0;      // integral of (signal - level) over the episode (mV steps)
  long long close_gate = 0; // strict gate: last step of the open gate (0 = none open)
  for (std::size_t k = 0; k < n; ++k) {
    const long long kk = static_cast<long long>(k);
    const double v = row[k];
    const double below = level - (over > 0 ? t.hysteresis : 0.0);
    if (v < below) {
      over = 0;
      excess = 0.0;
      if (kk > close_gate) {
        close_gate = 0;
      }
      continue;
    }
    ++over;
    excess += v - level;
    if (over >= s.min_over && excess >= s.min_sigsum) {
      fired = true;
      if (!s.strict || close_gate == 0) {
        if (s.strict) {
          close_gate = kk + s.gate - 1;
        }
        const std::size_t end =
            static_cast<std::size_t>(std::min(static_cast<long long>(n), kk + s.gate));
        for (std::size_t j = k; j < end; ++j) {
          bits[j] = 1;
        }
      }
    }
  }
  return fired;
}

// Output of one pixel in percent: `scale`
// (100 nominal) in the gate, a linear rise of `rise` steps before each gate start and fall of
// `fall` steps after each gate end, ramp values (scale x (steps - j)) / steps in integer
// arithmetic; the larger value wins where ramps overlap.
inline void shape_output(const MajoritySteps &s, const std::uint8_t *bits, std::size_t n,
                         std::int32_t scale, std::int32_t *out) {
  for (std::size_t k = 0; k < n; ++k) {
    out[k] = bits[k] != 0 ? scale : 0;
  }
  if (s.rise > 1) {
    std::uint8_t prev = 0;
    for (std::size_t k = 1; k < n; ++k) {
      if (prev == 0 && bits[k] != 0) {
        for (long long j = 1; j < s.rise && static_cast<long long>(k) - j > 0; ++j) {
          const auto value = static_cast<std::int32_t>((scale * (s.rise - j)) / s.rise);
          std::int32_t &o = out[k - static_cast<std::size_t>(j)];
          o = std::max(o, value);
        }
      }
      prev = bits[k];
    }
  }
  if (s.fall > 1) {
    std::uint8_t prev = 0;
    for (std::size_t k = n - 1; k > 0; --k) {
      if (prev == 0 && bits[k] != 0) {
        for (long long j = 1;
             j < s.fall && static_cast<long long>(k) + j < static_cast<long long>(n); ++j) {
          const auto value = static_cast<std::int32_t>((scale * (s.fall - j)) / s.fall);
          std::int32_t &o = out[k + static_cast<std::size_t>(j)];
          o = std::max(o, value);
        }
      }
      prev = bits[k];
    }
  }
}

// Majority pre-summation map. A source pixel listed in presum_from of a member (head) is
// assigned to that head for the whole camera. Validation (CameraModel::validate) guarantees one
// head per source.
// offset/sources: CSR list of the sources of each head pixel.
struct PreSumMap {
  std::vector<std::int64_t> head_of; // per pixel: head of a source, -1 otherwise
  std::vector<std::size_t> offset;   // per pixel + 1
  std::vector<std::uint32_t> sources;
};

inline PreSumMap majority_presum_map(const Trigger &t, std::size_t n_pix) {
  PreSumMap map;
  map.head_of.assign(n_pix, -1);
  for (const TriggerGroup &g : t.groups) {
    for (std::size_t j = 0; j < g.presum_from.size(); ++j) {
      for (const std::uint32_t q : g.presum_from[j]) {
        map.head_of[q] = static_cast<std::int64_t>(g.pixels[j]);
      }
    }
  }
  map.offset.assign(n_pix + 1, 0);
  for (std::size_t q = 0; q < n_pix; ++q) {
    if (map.head_of[q] >= 0) {
      ++map.offset[static_cast<std::size_t>(map.head_of[q]) + 1];
    }
  }
  for (std::size_t p = 0; p < n_pix; ++p) {
    map.offset[p + 1] += map.offset[p];
  }
  map.sources.assign(map.offset[n_pix], 0);
  std::vector<std::size_t> fill(map.offset.begin(), map.offset.end() - 1);
  for (std::size_t q = 0; q < n_pix; ++q) {
    if (map.head_of[q] >= 0) {
      map.sources[fill[static_cast<std::size_t>(map.head_of[q])]++] = static_cast<std::uint32_t>(q);
    }
  }
  return map;
}

// Majority group. At each step the members that
// fired at any time contribute: in logic mode the count of set gates, in amplitude mode the sum
// of their outputs in percent. The group is over threshold when the count (logic) or
// (sum - offset) / 100 (amplitude) reaches the multiplicity. The group fires at the first step
// that is over threshold for at least min_n steps with an integral excess of at least q_min,
// and whose required members are all at full output. The integral is counted in pixel steps.
// Returns true and sets `time` (ns, delay not added) if fired.
inline bool majority_group(const MajoritySteps &s, const Pixels &pixels, const TriggerGroup &g,
                           const MajorityPixels &mp, const TriggerInput &in, double &time) {
  const std::size_t n = in.n_steps;
  std::size_t fired_members = 0;
  std::size_t n_required = 0;
  for (std::size_t j = 0; j < g.pixels.size(); ++j) {
    const std::uint32_t p = g.pixels[j];
    if (pixels.enabled[p] != 0 && mp.fired[p] != 0) {
      ++fired_members;
    }
    if (g.required[j] != 0) {
      ++n_required;
    }
  }
  if (fired_members < g.multiplicity) {
    return false;
  }
  const auto m = static_cast<long long>(g.multiplicity);
  long long over = 0; // steps of the current episode over the group threshold
  double q = 0.0;     // integral of the excess over the group threshold (pixel steps)
  for (std::size_t k = 0; k < n; ++k) {
    long long sum = 0;   // amplitude mode: sum of outputs (percent)
    long long count = 0; // logic mode: number of set gates
    for (const std::uint32_t p : g.pixels) {
      if (pixels.enabled[p] == 0 || mp.fired[p] == 0) {
        continue;
      }
      if (s.logic) {
        count += mp.bits[p * n + k];
      } else {
        sum += mp.out[p * n + k];
      }
    }
    bool over_threshold = false;
    if (s.logic) {
      over_threshold = count >= m;
      if (over_threshold) {
        ++over;
        q += static_cast<double>(count) + 0.5 - static_cast<double>(m);
      }
    } else {
      const long long n_eff = (sum - s.offset) / percent_per_unit;
      over_threshold = n_eff >= m;
      if (over_threshold) {
        ++over;
        q += 0.01 * static_cast<double>(sum - s.offset) - static_cast<double>(m);
      }
    }
    if (!over_threshold) {
      over = 0;
      q = 0.0;
      continue;
    }
    if (n_required > 0) {
      std::size_t n_full_required = 0;
      for (std::size_t j = 0; j < g.pixels.size(); ++j) {
        const std::uint32_t p = g.pixels[j];
        if (g.required[j] == 0 || pixels.enabled[p] == 0 || mp.fired[p] == 0) {
          continue;
        }
        // Full output: the gate in logic mode, the pixel's full output level in amplitude mode
        // (amplitude at or above the full output level).
        const bool full = s.logic ? mp.bits[p * n + k] != 0 : mp.out[p * n + k] >= mp.scale[p];
        if (full) {
          ++n_full_required;
        }
      }
      if (n_full_required < n_required) {
        continue;
      }
    }
    if (over >= s.min_n && q >= s.q_min) {
      time = in.t0 + static_cast<double>(k) * in.dt + in.report_offset;
      return true;
    }
  }
  return false;
}

} // namespace detail

// Analog sum. Each enabled member's signal is shaped by the
// analog-sum shaping (asum_shape, empty = delta), offset by asum_offset (ns, truncated to whole
// steps; the shaped sample k takes input k + offset/dt, minus the shape index), and
// clipped per pixel after shaping (clipping, 0 = none). The group fires at the first step
// where the sum is strictly above the threshold. Returns true and sets `time` (ns, delay not
// added) if the group fires.
inline bool analog_sum_group(const Trigger &t, const Pixels &pixels, const TriggerGroup &g,
                             const TriggerInput &in, double &time) {
  const auto offset_steps = static_cast<long long>(t.asum_offset / in.dt);
  const std::size_t taps = t.asum_shape.empty() ? 1 : t.asum_shape.size();
  const auto tap = [&t](std::size_t i) { return t.asum_shape.empty() ? 1.0 : t.asum_shape[i]; };
  const auto n = static_cast<long long>(in.n_steps);
  for (std::size_t k = 0; k < in.n_steps; ++k) {
    double sum = 0.0;
    for (const std::uint32_t p : g.pixels) {
      if (!detail::sum_active(pixels, p)) {
        continue;
      }
      const double *row = in.signal + p * in.n_steps;
      double shaped = 0.0;
      for (std::size_t i = 0; i < taps; ++i) {
        const long long idx = static_cast<long long>(k) + offset_steps - static_cast<long long>(i);
        if (idx >= 0 && idx < n) {
          shaped += row[idx] * tap(i);
        }
      }
      if (t.clipping > 0.0 && shaped > t.clipping) {
        shaped = t.clipping;
      }
      sum += shaped;
    }
    if (sum > t.threshold) {
      time = in.t0 + static_cast<double>(k) * in.dt + in.report_offset;
      return true;
    }
  }
  return false;
}

// Shaped (and clipped) analog-sum rows of all active pixels, row-major [pixel][step]: the per-pixel
// part of analog_sum_group. The groups overlap, so shaping once per pixel instead of once per
// group member gives the same values with far fewer operations.
inline void analog_sum_rows(const Trigger &t, const Pixels &pixels, const TriggerInput &in,
                            std::vector<double> &rows) {
  const auto offset_steps = static_cast<long long>(t.asum_offset / in.dt);
  const std::size_t taps = t.asum_shape.empty() ? 1 : t.asum_shape.size();
  const auto tap = [&t](std::size_t i) { return t.asum_shape.empty() ? 1.0 : t.asum_shape[i]; };
  const auto n = static_cast<long long>(in.n_steps);
  rows.assign(in.n_pixels * in.n_steps, 0.0);
  for (std::size_t p = 0; p < in.n_pixels; ++p) {
    if (!detail::sum_active(pixels, p)) {
      continue;
    }
    const double *row = in.signal + p * in.n_steps;
    double *out = rows.data() + p * in.n_steps;
    // Taps outermost, steps innermost: the same additions in the same order for each step (the
    // taps in ascending order, only those inside the trace), over contiguous memory.
    for (std::size_t i = 0; i < taps; ++i) {
      const double weight = tap(i);
      // step k reads index k + offset_steps - i, which must lie in [0, n)
      const long long shift = offset_steps - static_cast<long long>(i);
      const long long k_first = std::max(0LL, -shift);
      const long long k_last = std::min(n, n - shift); // exclusive
      for (long long k = k_first; k < k_last; ++k) {
        out[k] += row[k + shift] * weight;
      }
    }
    if (t.clipping > 0.0) {
      for (std::size_t k = 0; k < in.n_steps; ++k) {
        if (out[k] > t.clipping) {
          out[k] = t.clipping;
        }
      }
    }
  }
}

// analog_sum_group on rows from analog_sum_rows (same sums in the same order).
inline bool analog_sum_group_rows(const Trigger &t, const Pixels &pixels, const TriggerGroup &g,
                                  const TriggerInput &in, const std::vector<double> &rows,
                                  std::vector<double> &sum, double &time) {
  // Per step the sum of the member pixels in group order, accumulated row by row.
  sum.assign(in.n_steps, 0.0);
  for (const std::uint32_t p : g.pixels) {
    if (!detail::sum_active(pixels, p)) {
      continue;
    }
    const double *row = rows.data() + p * in.n_steps;
    for (std::size_t k = 0; k < in.n_steps; ++k) {
      sum[k] += row[k];
    }
  }
  for (std::size_t k = 0; k < in.n_steps; ++k) {
    if (sum[k] > t.threshold) {
      time = in.t0 + static_cast<double>(k) * in.dt + in.report_offset;
      return true;
    }
  }
  return false;
}

// Digital sum, integer arithmetic. Per pixel, in order:
//   1. z = counts - (dsum_pedsub ? (int) pedestal : 0)
//   2. z = min(z, dsum_pre_clipping) when dsum_pre_clipping > 0
//   3. shaping: s[j] = sum_i shape[i] x z[clamp(j - i + ks)], ks = dsum_shape_offset +
//      (int)(dsum_offset / interval) samples; indices clamped to the trace (constant extension);
//      an empty shape is the delta {1}
//   4. dsum_ignore_below > 0: s < ignore_below gives 0; otherwise dsum_zero_clip > 0: s < 0 gives 0
//   5. dsum_prescale: s = (s x num) / den when num != den (truncated toward zero)
//   6. clipping > 0: s = min(s, clipping)
// Masked and trigger-disabled pixels give 0. Per group: with pre-summed
// members (presum_from), the patch of member j is its sample plus the listed pixels; in the presum
// path (dsum_presum_shift > 0, dsum_presum_max > 0 or dsum_zero_clip < 0) the patch is limited to
// [0, presum_max] (presum_max 0 = 2^24 - 1) and shifted right by dsum_presum_shift. Without
// pre-summation each pixel is shifted by dsum_presum_shift. The group fires at the first sample
// whose sum is strictly above the threshold; time is the sample time t0 + k dt (no interpolation).

// Digital-sum samples of all pixels, row-major [pixel][sample] (steps 1-6 above).
inline void digital_samples(const Trigger &t, const Pixels &pixels, double sampling_rate,
                            const TriggerInput &in, std::vector<std::int64_t> &out) {
  const std::size_t n = in.n_steps;
  const std::size_t n_pix = pixels.size();
  out.assign(n_pix * n, 0);
  if (n == 0) {
    return;
  }
  const auto n_i = static_cast<long long>(n);
  const double interval = 1.0 / sampling_rate;
  const auto ks = static_cast<long long>(t.dsum_shape_offset) +
                  static_cast<long long>(t.dsum_offset / interval);
  const std::vector<std::int64_t> delta{1};
  const std::vector<std::int64_t> &shape = t.dsum_shape.empty() ? delta : t.dsum_shape;
  const auto taps = static_cast<long long>(shape.size());
  const auto common_pedestal = static_cast<std::int64_t>(in.pedestal); // truncated, as (dsum_t)
  const std::int64_t num = t.dsum_prescale[0];
  const std::int64_t den = t.dsum_prescale[1];
  std::vector<std::int64_t> z(n);
  for (std::size_t p = 0; p < n_pix; ++p) {
    if (!detail::sum_active(pixels, p)) {
      continue;
    }
    const double *row = in.signal + p * n;
    const std::int64_t pedestal = in.pixel_pedestal != nullptr
                                      ? static_cast<std::int64_t>(in.pixel_pedestal[p])
                                      : common_pedestal;
    for (std::size_t k = 0; k < n; ++k) {
      const double v = row[k];
      if (v != std::floor(v)) {
        throw std::invalid_argument("digital sum needs integer FADC counts");
      }
      z[k] = static_cast<std::int64_t>(v) - (t.dsum_pedsub ? pedestal : 0);
      if (t.dsum_pre_clipping > 0) {
        z[k] = std::min(z[k], t.dsum_pre_clipping);
      }
    }
    std::int64_t *o = out.data() + p * n;
    for (long long js = 0; js < n_i; ++js) {
      std::int64_t acc = 0;
      for (long long i = 0; i < taps; ++i) {
        const long long idx = std::clamp(js - i + ks, 0LL, n_i - 1);
        acc += shape[static_cast<std::size_t>(i)] * z[static_cast<std::size_t>(idx)];
      }
      o[js] = acc;
    }
    if (t.dsum_ignore_below > 0) {
      for (std::size_t k = 0; k < n; ++k) {
        if (o[k] < t.dsum_ignore_below) {
          o[k] = 0;
        }
      }
    } else if (t.dsum_zero_clip > 0) {
      for (std::size_t k = 0; k < n; ++k) {
        o[k] = std::max(o[k], std::int64_t{0});
      }
    }
    if (num != den) {
      for (std::size_t k = 0; k < n; ++k) {
        o[k] = (o[k] * num) / den;
      }
    }
    if (t.clipping > 0.0) {
      const auto clip = static_cast<std::int64_t>(t.clipping);
      for (std::size_t k = 0; k < n; ++k) {
        o[k] = std::min(o[k], clip);
      }
    }
  }
}

// Digital-sum group decision on the samples from digital_samples.
inline bool digital_sum_group(const Trigger &t, const TriggerGroup &g, const std::int64_t *samples,
                              const TriggerInput &in, double &time) {
  const std::size_t n = in.n_steps;
  const std::int64_t shift = t.dsum_presum_shift;
  const std::int64_t max_patch = t.dsum_presum_max > 0 ? t.dsum_presum_max : dsum_presum_unlimited;
  const bool presum_path = shift > 0 || max_patch < dsum_presum_unlimited || t.dsum_zero_clip < 0;
  const bool with_presum = !g.presum_from.empty();
  for (std::size_t k = 0; k < n; ++k) {
    std::int64_t sum = 0;
    if (with_presum) {
      for (std::size_t j = 0; j < g.pixels.size(); ++j) {
        std::int64_t patch = samples[g.pixels[j] * n + k];
        for (const std::uint32_t q : g.presum_from[j]) {
          patch += samples[q * n + k];
        }
        if (presum_path) {
          patch = std::clamp(patch, std::int64_t{0}, max_patch);
          if (shift != 0) {
            patch >>= shift;
          }
        }
        sum += patch;
      }
    } else {
      for (const std::uint32_t p : g.pixels) {
        std::int64_t v = samples[p * n + k];
        if (shift != 0) {
          v >>= shift;
        }
        sum += v;
      }
    }
    if (static_cast<double>(sum) > t.threshold) { // strict
      time = in.t0 + static_cast<double>(k) * in.dt + in.report_offset;
      return true;
    }
  }
  return false;
}

// Evaluates all trigger groups of a validated model (CameraModel::validate, done once by
// CompiledCamera, not per event) on the signal matrix. Throws std::invalid_argument if the
// pixel count differs from the model, dt differs from
// m.trigger.time_step (relative 1e-9), the signal is null while there are samples, or the
// signal size overflows. `out` is overwritten; its vectors are sized to the group count.
inline void evaluate_trigger(const CameraModel &m, const TriggerInput &in, TriggerResult &out) {
  const Trigger &t = m.trigger;
  if (in.n_pixels != m.pixels.size()) {
    throw std::invalid_argument("trigger signal has " + std::to_string(in.n_pixels) +
                                " pixels, camera model '" + m.name + "' has " +
                                std::to_string(m.pixels.size()));
  }
  if (in.n_steps != 0 && in.n_pixels > std::numeric_limits<std::size_t>::max() / in.n_steps) {
    throw std::invalid_argument("trigger signal matrix size overflows");
  }
  if (in.n_pixels * in.n_steps > 0 && in.signal == nullptr) {
    throw std::invalid_argument("trigger signal is null but the matrix has samples");
  }
  if (!(std::abs(in.dt - t.time_step) <= 1e-9 * t.time_step)) {
    throw std::invalid_argument("trigger signal time step " + std::to_string(in.dt) +
                                " ns differs from the model time step " +
                                std::to_string(t.time_step) + " ns");
  }
  if (!std::isfinite(in.t0)) {
    throw std::invalid_argument("trigger signal t0 must be finite");
  }
  if (t.kind == TriggerKind::digital_sum && !std::isfinite(in.pedestal)) {
    throw std::invalid_argument("digital sum pedestal must be finite");
  }
  if (t.kind == TriggerKind::digital_sum && in.pixel_pedestal != nullptr) {
    for (std::size_t p = 0; p < in.n_pixels; ++p) {
      if (!std::isfinite(in.pixel_pedestal[p])) {
        throw std::invalid_argument("digital sum pixel pedestal must be finite");
      }
    }
  }

  const std::size_t n_groups = t.groups.size();
  out.triggered = false;
  out.time = std::numeric_limits<double>::quiet_NaN();
  out.first_group = 0;
  out.group_fired.assign(n_groups, 0);
  out.group_time.assign(n_groups, std::numeric_limits<double>::quiet_NaN());
  out.pixel_fired.clear();

  detail::MajoritySteps steps;
  detail::MajorityPixels pixels;
  if (t.kind == TriggerKind::majority) {
    steps = detail::majority_steps(t, m.electronics.sampling_rate);
    const std::size_t n_pix = m.pixels.size();
    const std::size_t n_steps = in.n_steps;
    pixels.fired.assign(n_pix, 0);
    pixels.bits.assign(n_pix * n_steps, 0);
    if (!steps.logic) {
      pixels.out.assign(n_pix * n_steps, 0);
    }
    // Full output per pixel (percent): nominal 100, or the realized output amplitude relative to
    // the nominal one (a percentage of the nominal amplitude).
    pixels.scale.assign(n_pix, percent_per_unit);
    for (std::size_t p = 0; p < t.pixel_output_amplitude.size(); ++p) {
      pixels.scale[p] = static_cast<std::int32_t>(
          std::floor(percent_per_unit * t.pixel_output_amplitude[p] / t.output_amplitude + 0.5));
    }
    const detail::PreSumMap presum = detail::majority_presum_map(t, n_pix);
    std::vector<double> summed(n_steps, 0.0);
    for (std::size_t p = 0; p < n_pix; ++p) {
      // A pre-summed pixel has no discriminator of its own.
      if (presum.head_of[p] >= 0 || !detail::trigger_active(t, m.pixels, p)) {
        continue;
      }
      // Discriminator input of the pixel: its own row plus the rows of its enabled sources
      // (sums do not check the trigger mask).
      const double *row = in.signal + p * n_steps;
      if (presum.offset[p + 1] > presum.offset[p]) {
        std::copy(row, row + n_steps, summed.begin());
        for (std::size_t j = presum.offset[p]; j < presum.offset[p + 1]; ++j) {
          const std::uint32_t q = presum.sources[j];
          if (!detail::sum_active(m.pixels, q)) {
            continue;
          }
          const double *src = in.signal + q * n_steps;
          for (std::size_t k = 0; k < n_steps; ++k) {
            summed[k] += src[k];
          }
        }
        row = summed.data();
      }
      // Realized per-pixel values (variations) replace the nominal ones when given.
      detail::MajoritySteps ps = steps;
      double level = t.threshold * t.threshold_scale;
      if (!t.pixel_threshold_offset.empty()) {
        level += t.pixel_threshold_offset[p];
      }
      if (!t.pixel_gate_length.empty()) {
        ps.gate = std::max(1LL, detail::steps_of(std::abs(t.pixel_gate_length[p]), t.time_step));
      }
      if (!t.pixel_time_over_threshold.empty()) {
        ps.min_over = detail::steps_of(t.pixel_time_over_threshold[p], t.time_step);
      }
      std::uint8_t *bits = pixels.bits.data() + p * n_steps;
      pixels.fired[p] = detail::discriminator_pixel(t, ps, row, n_steps, level, bits) ? 1 : 0;
      if (!steps.logic && pixels.fired[p] != 0) {
        detail::shape_output(steps, bits, n_steps, pixels.scale[p],
                             pixels.out.data() + p * n_steps);
      }
    }
    out.pixel_fired = pixels.fired;
  }

  std::vector<std::int64_t> dsum;
  if (t.kind == TriggerKind::digital_sum) {
    digital_samples(t, m.pixels, m.electronics.sampling_rate, in, dsum);
  }

  std::vector<double> asum_rows, asum_sum;
  if (t.kind == TriggerKind::analog_sum) {
    analog_sum_rows(t, m.pixels, in, asum_rows);
  }
  for (std::size_t g = 0; g < n_groups; ++g) {
    const TriggerGroup &group = t.groups[g];
    double raw = 0.0;
    bool fired = false;
    switch (t.kind) {
    case TriggerKind::analog_sum:
      fired = analog_sum_group_rows(t, m.pixels, group, in, asum_rows, asum_sum, raw);
      break;
    case TriggerKind::majority:
      fired = detail::majority_group(steps, m.pixels, group, pixels, in, raw);
      break;
    case TriggerKind::digital_sum:
      fired = digital_sum_group(t, group, dsum.data(), in, raw);
      break;
    }
    if (!fired) {
      continue;
    }
    const double group_time = raw + t.delay;
    out.group_fired[g] = 1;
    out.group_time[g] = group_time;
    if (!out.triggered || group_time < out.time) {
      out.triggered = true;
      out.time = group_time;
      out.first_group = static_cast<std::uint32_t>(g);
    }
  }
}

} // namespace obdeect::camera
