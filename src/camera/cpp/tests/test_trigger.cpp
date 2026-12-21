#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/model.hpp"
#include "obdeect/camera/trigger.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace obdeect::camera;

// Expectations are hand-computed from the definitions in trigger.hpp. Steps are 0.25 ns (one
// discriminator sub-bin of a 1 GHz FADC sample, four sub-bins per sample), so a 1 ns gate is 4
// steps, a 0.5 ns output rise or fall is 2 steps, and a step k has time 0.25 k ns.

namespace {

constexpr std::size_t kPixels = 7;
constexpr std::size_t kSteps = 80; // 20 ns at dt = 0.25 ns
constexpr double kDt = 0.25;       // equals the hex7 fixture trigger.time_step

// Row-major [pixel][step] signal matrix, every sample initialised to `base`.
struct Signals {
  std::vector<double> data;
  explicit Signals(double base = 0.0) : data(kPixels * kSteps, base) {}
  void set(std::size_t pixel, std::size_t step, double value) {
    data[pixel * kSteps + step] = value;
  }
  // Sets `value` from `step` to the end of the record (a step change).
  void step_at(std::size_t pixel, std::size_t step, double value) {
    for (std::size_t k = step; k < kSteps; ++k) {
      set(pixel, k, value);
    }
  }
  [[nodiscard]] TriggerInput input(double pedestal = 0.0) const {
    TriggerInput in;
    in.signal = data.data();
    in.n_pixels = kPixels;
    in.n_steps = kSteps;
    in.t0 = 0.0;
    in.dt = kDt;
    in.pedestal = pedestal;
    return in;
  }
};

TriggerGroup group(std::vector<std::uint32_t> pixels, std::uint32_t multiplicity = 1) {
  TriggerGroup g;
  g.pixels = pixels;
  g.required.assign(pixels.size(), 0);
  g.multiplicity = multiplicity;
  return g;
}

CameraModel model(TriggerKind kind, std::vector<TriggerGroup> groups) {
  CameraModel m = camera_fixtures::hex7();
  m.trigger.kind = kind;
  m.trigger.groups = std::move(groups);
  return m;
}

// Majority model with the group of all seven pixels, multiplicity `multiplicity`, a 10 mV
// threshold and a 4 ns (16 step) non-strict gate, no hysteresis, logic output (no rise or fall).
CameraModel majority(std::uint32_t multiplicity = 2) {
  CameraModel m = model(TriggerKind::majority, {group({0, 1, 2, 3, 4, 5, 6}, multiplicity)});
  m.trigger.threshold = 10.0;
  m.trigger.gate_length = 4.0;
  m.trigger.hysteresis = 0.0;
  return m;
}

// Digital-sum model on FADC samples at 4 GHz (one sample per step, kDt = 0.25 ns).
CameraModel dsum(std::vector<TriggerGroup> groups) {
  CameraModel m = model(TriggerKind::digital_sum, std::move(groups));
  m.electronics.sampling_rate = 1.0 / kDt;
  m.trigger.threshold = 0.0;
  m.trigger.clipping = 0.0;
  return m;
}

TriggerResult run(const CameraModel &m, const Signals &s, double pedestal = 0.0) {
  TriggerResult out;
  evaluate_trigger(m, s.input(pedestal), out);
  return out;
}

} // namespace

int main() {
  return run_checks([] {
    // ---- analog_sum (strict threshold, sample times, shaping, then clipping) ----
    {
      // Two pixels step 0 -> 5 mV at step 20 (t = 5 ns): sum 10. The decision is strict (>).
      CameraModel m = model(TriggerKind::analog_sum, {group({0, 1})});
      m.trigger.threshold = 10.0;
      Signals s;
      s.step_at(0, 20, 5.0);
      s.step_at(1, 20, 5.0);
      CHECK(!run(m, s).triggered); // sum 10 is not above 10
      m.trigger.threshold = 9.5;
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 5.0, 1e-12);
      CHECK(r.first_group == 0);
      CHECK(r.group_fired.size() == 1 && r.group_fired[0] == 1);
      CHECK_NEAR(r.group_time[0], 5.0, 1e-12);
      m.trigger.threshold = 10.5;
      const TriggerResult below = run(m, s);
      CHECK(!below.triggered);
      CHECK(std::isnan(below.time));
      CHECK(below.group_fired[0] == 0);
      CHECK(std::isnan(below.group_time[0]));
    }
    {
      // Clipping at 5 mV caps one bright pixel: alone it cannot reach 8 mV, with a second
      // pixel it can. Without clipping the bright pixel triggers at the first sample.
      CameraModel m = model(TriggerKind::analog_sum, {group({0, 1})});
      m.trigger.threshold = 8.0;
      m.trigger.clipping = 5.0;
      Signals bright;
      bright.step_at(0, 0, 100.0);
      CHECK(!run(m, bright).triggered);

      Signals pair = bright;
      pair.step_at(1, 0, 100.0);
      const TriggerResult both = run(m, pair);
      CHECK(both.triggered);
      CHECK_NEAR(both.time, 0.0, 1e-12);

      m.trigger.clipping = 0.0;
      const TriggerResult unclipped = run(m, bright);
      CHECK(unclipped.triggered);
      CHECK_NEAR(unclipped.time, 0.0, 1e-12);
    }
    {
      // Linear ramp 2 mV per step: S(k) = 2k. Threshold 5: first k with 2k > 5 is k = 3, so the
      // sample time is 0.75 ns (no interpolation).
      CameraModel m = model(TriggerKind::analog_sum, {group({0})});
      m.trigger.threshold = 5.0;
      Signals s;
      for (std::size_t k = 0; k < kSteps; ++k) {
        s.set(0, k, 2.0 * static_cast<double>(k));
      }
      const TriggerInput in = s.input();
      double time = -1.0;
      std::vector<double> rows;
      std::vector<double> sum;
      analog_sum_rows(m.trigger, m.pixels, in, rows);
      CHECK(analog_sum_group_rows(m.trigger, m.pixels, m.trigger.groups[0], in, rows, sum, time));
      CHECK_NEAR(time, 0.75, 1e-12);
      const TriggerResult r = run(m, s);
      CHECK_NEAR(r.time, 0.75, 1e-12);

      // Threshold 6: 2k > 6 first at k = 4 (1.0 ns).
      m.trigger.threshold = 6.0;
      CHECK_NEAR(run(m, s).time, 1.0, 1e-12);
    }
    {
      // Masked pixel: its signal is treated as 0. Otherwise pixel 1 would dominate the sum.
      CameraModel m = model(TriggerKind::analog_sum, {group({0, 1, 2})});
      m.trigger.threshold = 9.0;
      m.pixels.enabled[1] = 0;
      Signals s;
      s.step_at(0, 8, 5.0);
      s.step_at(1, 8, 100.0);
      s.step_at(2, 8, 5.0);
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 2.0, 1e-12);
    }
    {
      // asum_offset 1 ns (4 steps): the shaped sample k takes the input at k + 4, so a 5 mV
      // step at step 20 (5 ns) crosses 4 mV at k = 16, i.e. 4.0 ns. A -1 ns offset gives k = 24.
      CameraModel m = model(TriggerKind::analog_sum, {group({0})});
      m.trigger.threshold = 4.0;
      m.trigger.asum_offset = 1.0;
      Signals s;
      s.step_at(0, 20, 5.0);
      CHECK_NEAR(run(m, s).time, 4.0, 1e-12);
      m.trigger.asum_offset = -1.0;
      CHECK_NEAR(run(m, s).time, 6.0, 1e-12);
    }
    {
      // Shaping {0.5, 0.5}: shaped[k] = 0.5 in[k] + 0.5 in[k-1]. A 10 mV step at step 20 gives
      // shaped[20] = 5 and shaped[21] = 10, so a 7 mV threshold fires at step 21 (5.25 ns).
      CameraModel m = model(TriggerKind::analog_sum, {group({0})});
      m.trigger.threshold = 7.0;
      m.trigger.asum_shape = {0.5, 0.5};
      Signals s;
      s.step_at(0, 20, 10.0);
      CHECK_NEAR(run(m, s).time, 5.25, 1e-12);
      // A 4.5 mV threshold is already exceeded at step 20 (shaped[20] = 5): 5.0 ns.
      m.trigger.threshold = 4.5;
      CHECK_NEAR(run(m, s).time, 5.0, 1e-12);
    }
    {
      // Clipping after shaping: a one-sample 10 mV spike at step 20 shapes to 5, 5 at steps 20
      // and 21. Clipped at 4 mV after shaping, the sum is 4 and exceeds 3.5 mV at step 20
      // (5.0 ns). Clipping the input before shaping would give 2 and never fire.
      CameraModel m = model(TriggerKind::analog_sum, {group({0})});
      m.trigger.threshold = 3.5;
      m.trigger.clipping = 4.0;
      m.trigger.asum_shape = {0.5, 0.5};
      Signals spike;
      spike.set(0, 20, 10.0);
      const TriggerResult r = run(m, spike);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 5.0, 1e-12);
    }

    {
      // Trigger grid origin (trigger_path_offset, electronics.hpp trigger_window_start): the caller
      // starts
      // the grid t0 = trace_start + trigger_path_offset. A 5 mV step at sample 20 with t0 = -24 ns
      // (trace start -20 ns, offset -4 ns) is at -24 + 5 = -19 ns; the sample times follow the
      // grid.
      CameraModel m = model(TriggerKind::analog_sum, {group({0})});
      m.trigger.threshold = 4.0;
      Signals s;
      s.step_at(0, 20, 5.0);
      TriggerInput in = s.input();
      in.t0 = -24.0;
      TriggerResult out;
      evaluate_trigger(m, in, out);
      CHECK(out.triggered);
      CHECK_NEAR(out.time, -19.0, 1e-12);
    }

    // ---- majority (discriminator, gate, time/sigsum over threshold, outputs) ----
    {
      // Pixel 1 crosses at 10 ns, pixel 2 at 12 ns: the gates (16 steps from each crossing) overlap
      // and the count reaches 2 at 12 ns.
      CameraModel m = majority();
      Signals s;
      s.step_at(1, 40, 10.0);
      s.step_at(2, 48, 10.0);
      TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 12.0, 1e-12);
      CHECK(r.first_group == 0);

      // Pixel 2 at 15 ns: pixel 1's gate (steps 40..55) has ended at 13.75 ns, so no coincidence.
      Signals apart;
      apart.set(1, 40, 10.0); // single-step pulses: pixel 1 is back below threshold at step 41
      apart.set(2, 60, 10.0);
      r = run(m, apart);
      CHECK(!r.triggered);
      CHECK(std::isnan(r.time));
      CHECK(r.group_fired[0] == 0);

      // Required member 3 does not fire: no trigger. With member 3 at 11 ns it fires at 11 ns.
      m.trigger.groups[0].required[3] = 1;
      CHECK(!run(m, s).triggered);
      Signals with3 = s;
      with3.step_at(3, 44, 10.0);
      r = run(m, with3);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 11.0, 1e-12);
    }
    {
      // Time over threshold 1 ns = 4 steps. Two pixels above threshold for 2 steps (0.5 ns) are
      // rejected: no discriminator fires. Above for 4 steps (steps 40..43), both fire at step 43
      // (10.75 ns), the end of the minimum duration, not its start.
      CameraModel m = majority();
      m.trigger.time_over_threshold = 1.0;
      Signals spike;
      for (const std::size_t p : {0, 1}) {
        spike.set(p, 40, 10.0);
        spike.set(p, 41, 10.0);
      }
      CHECK(!run(m, spike).triggered);

      Signals long_pulse;
      for (const std::size_t p : {0, 1}) {
        for (std::size_t k = 40; k <= 43; ++k) {
          long_pulse.set(p, k, 10.0);
        }
      }
      const TriggerResult r = run(m, long_pulse);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 10.75, 1e-12);
    }
    {
      // Sigsum over threshold 1 mV ns: the integral of (signal - 10 mV) must reach 1 mV ns, that is
      // 4 mV steps at 0.25 ns. One step at 12 mV gives 2 (no), two steps give 4 (fires at 41).
      CameraModel m = majority();
      m.trigger.sigsum_over_threshold = 1.0;
      Signals one;
      one.set(0, 40, 12.0);
      one.set(1, 40, 12.0);
      CHECK(!run(m, one).triggered);

      Signals two = one;
      two.set(0, 41, 12.0);
      two.set(1, 41, 12.0);
      const TriggerResult r = run(m, two);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 10.25, 1e-12);
    }
    {
      // Hysteresis 2 mV, time over threshold 0.75 ns (3 steps). Pixels at 11, 9.5, 11 mV (steps
      // 40..42): the episode stays over threshold through 9.5 mV (above 8 mV), the integral is
      // +1 - 0.5 + 1 = 1.5 mV steps, and the discriminator fires at step 42 (10.5 ns).
      CameraModel m = majority();
      m.trigger.time_over_threshold = 0.75;
      m.trigger.hysteresis = 2.0;
      Signals s;
      for (const std::size_t p : {0, 1}) {
        s.set(p, 40, 11.0);
        s.set(p, 41, 9.5);
        s.set(p, 42, 11.0);
      }
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 10.5, 1e-12);

      // Without hysteresis the dip resets the episode: no discriminator fires.
      m.trigger.hysteresis = 0.0;
      CHECK(!run(m, s).triggered);
    }
    {
      // Strict gate (negative gate_length): a pixel with pulses at 40 ns and 56 ns (10 ns and
      // 14 ns) sets one 16-step gate, steps 40..55, and the second pulse does not reopen it. The
      // second pixel at 70 (17.5 ns) then finds pixel 0 off. Non-strict: pixel 0's gate from
      // step 56 covers step 70, so the group fires at 17.5 ns.
      CameraModel m = majority();
      Signals s;
      s.set(0, 40, 10.0);
      s.set(0, 56, 10.0);
      s.set(1, 70, 10.0);
      CHECK(run(m, s).triggered);
      CHECK_NEAR(run(m, s).time, 17.5, 1e-12);

      m.trigger.gate_strict = true;
      CHECK(!run(m, s).triggered);
    }
    {
      // Minimum group time 0.5 ns = 2 steps. Both pixels above for steps 40 and 41: the group
      // count is 2 from step 40 (one step over the group threshold) and at step 41 (two steps).
      // The group fires at 41 (10.25 ns); without min_time it fires at 40 (10.0 ns).
      CameraModel m = majority();
      Signals s;
      for (const std::size_t p : {0, 1}) {
        s.set(p, 40, 10.0);
        s.set(p, 41, 10.0);
      }
      CHECK_NEAR(run(m, s).time, 10.0, 1e-12);
      m.trigger.min_time = 0.5;
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 10.25, 1e-12);
    }
    {
      // Minimum group integral 21 mV ns with output amplitude 42 mV: q_min = 21 / 42 / 0.25 = 2
      // pixel steps. Both pixels stay in their gates from step 40, so the integral grows by 0.5
      // per step (count 2 minus multiplicity 2, plus 0.5): 0.5, 1.0, 1.5, 2.0 at step 43 (10.75
      // ns).
      CameraModel m = majority();
      m.trigger.output_amplitude = 42.0;
      m.trigger.min_sigsum = 21.0;
      Signals s;
      s.set(0, 40, 10.0);
      s.set(1, 40, 10.0);
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 10.75, 1e-12);

      // Without an output amplitude the minimum integral is taken as zero.
      m.trigger.output_amplitude = 0.0;
      CHECK_NEAR(run(m, s).time, 10.0, 1e-12);
    }
    {
      // Output shaping with a 0.5 ns fall (2 steps), no rise, gate 0.5 ns (2 steps). Pixel 0
      // fires at 40 ns (step 40): gate steps 40, 41, fall ramp 50% at step 42. Pixel 1 fires at
      // step 42: gate 42, 43. Sum at step 41: 100 + 0 gives n = (100 + 50) / 100 = 1. At step 42:
      // 50 + 100 = 150 gives n = (150 + 50) / 100 = 2, so the group fires at 10.5 ns. In logic
      // mode (no rise or fall) the two gates never overlap and the group does not fire.
      CameraModel m = majority();
      m.trigger.gate_length = 0.5;
      m.trigger.output_fall_time = 0.5;
      Signals s;
      s.set(0, 40, 10.0);
      s.set(1, 42, 10.0);
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 10.5, 1e-12);

      m.trigger.output_fall_time = 0.0;
      CHECK(!run(m, s).triggered);
    }
    {
      // Output amplitude mode with two full pixels at step 40 (sum 200): (200 - offset) / 100 with
      // the default offset -50 gives 2, and fires at 10 ns. With multiplicity_offset +0.5
      // (offset +50 percent) it gives 1 and the group does not fire.
      CameraModel m = majority();
      m.trigger.output_fall_time = 0.5;
      m.trigger.gate_length = 0.5;
      Signals s;
      s.set(0, 40, 10.0);
      s.set(1, 40, 10.0);
      CHECK_NEAR(run(m, s).time, 10.0, 1e-12);
      m.trigger.multiplicity_offset = 0.5;
      CHECK(!run(m, s).triggered);
    }
    {
      // threshold_scale 1.5: the discriminator threshold is 15 mV, so two 12 mV pixels do not fire.
      CameraModel m = majority();
      Signals s;
      s.set(0, 40, 12.0);
      s.set(1, 40, 12.0);
      CHECK_NEAR(run(m, s).time, 10.0, 1e-12);
      m.trigger.threshold_scale = 1.5;
      CHECK(!run(m, s).triggered);
    }
    {
      // Realized per-pixel threshold offset (variations): pixel 0 at 15 mV, two 12 mV pixels. Only
      // pixel 1 fires, so multiplicity 2 is not reached. An empty array is the nominal case.
      CameraModel m = majority();
      Signals s;
      s.set(0, 40, 12.0);
      s.set(1, 40, 12.0);
      m.trigger.pixel_threshold_offset.assign(kPixels, 0.0);
      CHECK(run(m, s).triggered);
      m.trigger.pixel_threshold_offset[0] = 5.0;
      CHECK(!run(m, s).triggered);
    }
    {
      // Realized per-pixel gate: pixel 0 pulses at 40 ns (step 40), pixel 1 at step 42. With the
      // nominal 4 ns gate the gates overlap and the group fires at 10.5 ns. A 0.5 ns gate on
      // pixel 0 (steps 40, 41) has closed at step 42, so no coincidence. A 1 ns gate (steps
      // 40..43) covers step 42 again.
      CameraModel m = majority();
      Signals s;
      s.set(0, 40, 10.0);
      s.set(1, 42, 10.0);
      CHECK_NEAR(run(m, s).time, 10.5, 1e-12);
      m.trigger.pixel_gate_length.assign(kPixels, 4.0);
      m.trigger.pixel_gate_length[0] = 0.5;
      CHECK(!run(m, s).triggered);
      m.trigger.pixel_gate_length[0] = 1.0;
      CHECK_NEAR(run(m, s).time, 10.5, 1e-12);
    }
    {
      // Realized per-pixel time over threshold: pixel 0 needs 1 ns (4 steps), so its 2-step pulse
      // does not fire; pixel 1 fires alone and multiplicity 2 is not reached.
      CameraModel m = majority();
      Signals s;
      for (const std::size_t p : {0, 1}) {
        s.set(p, 40, 12.0);
        s.set(p, 41, 12.0);
      }
      CHECK(run(m, s).triggered);
      m.trigger.pixel_time_over_threshold.assign(kPixels, 0.0);
      m.trigger.pixel_time_over_threshold[0] = 1.0;
      CHECK(!run(m, s).triggered);
    }
    {
      // Masked pixel 1: only pixel 2 fires, so multiplicity 2 is not reached.
      CameraModel m = majority();
      m.pixels.enabled[1] = 0;
      Signals s;
      s.step_at(1, 40, 10.0);
      s.step_at(2, 48, 10.0);
      CHECK(!run(m, s).triggered);
    }
    {
      // A majority trigger needs time_step = 1 / (4 x sampling_rate). Here the
      // step is 0.3 ns, which is not a sub-bin of the 1 ns FADC sample.
      CameraModel m = majority();
      m.trigger.time_step = 0.3;
      CHECK(throws_with([&] { m.validate(); }, "time_step = 1 / (4 x sampling_rate)"));
      // Eight sub-bins per sample is a whole number but not the 4 the discriminator onset uses.
      m.trigger.time_step = 0.125;
      CHECK(throws_with([&] { m.validate(); }, "time_step = 1 / (4 x sampling_rate)"));
    }

    // ---- digital_sum ----
    {
      // Base 100 counts (pedestal). Pixel 0 steps to 130 at sample 5: contribution 30 >= 15.
      // Without pedestal subtraction the sum would be 200 at sample 0.
      CameraModel m = model(TriggerKind::digital_sum, {group({0, 1})});
      m.trigger.threshold = 15.0;
      m.trigger.clipping = 0.0;
      Signals s(100.0);
      s.step_at(0, 5, 130.0);
      const TriggerResult r = run(m, s, 100.0);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 5.0 * kDt, 1e-12);
    }
    {
      // Clipping at 8 counts (dsum_clipping, after shaping; no shaping here): one bright pixel
      // gives 8 < 15; a second one gives 16.
      CameraModel m = model(TriggerKind::digital_sum, {group({0, 1})});
      m.trigger.threshold = 15.0;
      m.trigger.clipping = 8.0;
      Signals s(100.0);
      s.step_at(0, 5, 130.0);
      CHECK(!run(m, s, 100.0).triggered);
      s.step_at(1, 5, 130.0);
      const TriggerResult r = run(m, s, 100.0);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 5.0 * kDt, 1e-12);
    }
    {
      // The sum must exceed the threshold (strict '>'): exactly 30 counts at threshold 30
      // does not fire, threshold 29 does.
      CameraModel m = model(TriggerKind::digital_sum, {group({0, 1})});
      m.trigger.threshold = 30.0;
      m.trigger.clipping = 0.0;
      Signals s(100.0);
      s.step_at(0, 5, 130.0);
      CHECK(!run(m, s, 100.0).triggered);
      m.trigger.threshold = 29.0;
      CHECK(run(m, s, 100.0).triggered);
    }

    // ---- digital_sum: stages in order ----
    // Samples at 4 GHz: one FADC sample is one step (kDt = 0.25 ns), so sample k has time 0.25 k
    // ns.
    {
      // Pedestal: with pedsub (default) the pedestal 100 is removed; without it the raw 100 counts
      // of the pixel exceed the threshold at sample 0.
      CameraModel m = dsum({group({0})});
      m.trigger.threshold = 25.0;
      Signals s(0.0);
      s.set(0, 5, 130.0);
      CHECK_NEAR(run(m, s, 0.0).time, 5.0 * kDt, 1e-12); // pedestal 0: 130 > 25 at sample 5
      Signals base(100.0);
      base.set(0, 5, 130.0);
      const TriggerResult on = run(m, base, 100.0);
      CHECK(on.triggered);
      CHECK_NEAR(on.time, 5.0 * kDt, 1e-12); // z = 30 at sample 5 only
      m.trigger.dsum_pedsub = false;
      const TriggerResult off = run(m, base, 100.0);
      CHECK(off.triggered);
      CHECK_NEAR(off.time, 0.0, 1e-12); // 100 counts at sample 0
    }
    {
      // Shaping [1, 1, -1, -1] on a pedestal-subtracted bump z5 = 30. Shaped s5 = z5 + z4 - z3 - z2
      // = 30, s6 = z6 + z5 - z4 - z3 = 30, s7 = -30 (zero-clipped to 0). Threshold 30 is not
      // exceeded (strict); 29 fires at sample 5 (1.25 ns).
      CameraModel m = dsum({group({0, 1})});
      m.trigger.dsum_shape = {1, 1, -1, -1};
      m.trigger.dsum_zero_clip = 1;
      m.trigger.threshold = 30.0;
      Signals s(100.0);
      s.set(0, 5, 130.0);
      CHECK(!run(m, s, 100.0).triggered);
      m.trigger.threshold = 29.0;
      const TriggerResult r = run(m, s, 100.0);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 5.0 * kDt, 1e-12);
    }
    {
      // Shaping with constant extension before the start: shape {1, 1} on z0 = 10 at sample 0.
      // s0 = z0 + z[-1] = 10 + 10 = 20 (index -1 is taken as sample 0). A zero extension would give
      // 10. Threshold 15 fires at sample 0 only with the constant extension.
      CameraModel m = dsum({group({0})});
      m.trigger.dsum_pedsub = false;
      m.trigger.dsum_shape = {1, 1};
      m.trigger.threshold = 15.0;
      Signals s;
      s.set(0, 0, 10.0);
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 0.0, 1e-12);
    }
    {
      // Shape offset: dsum_offset -0.5 ns = -2 samples. Output s[j] = z[j - 2]: a 50-count bump at
      // sample 5 appears at sample 7 (1.75 ns). A +0.25 ns offset (+1 sample) with shape offset 1
      // gives a total shift of +2 samples: s[j] = z[j + 2], the bump appears at sample 3 (0.75 ns).
      CameraModel m = dsum({group({0})});
      m.trigger.dsum_pedsub = false;
      m.trigger.threshold = 40.0;
      m.trigger.dsum_offset = -0.5;
      Signals s;
      s.set(0, 5, 50.0);
      CHECK_NEAR(run(m, s).time, 7.0 * kDt, 1e-12);
      m.trigger.dsum_offset = 0.25;
      m.trigger.dsum_shape_offset = 1;
      CHECK_NEAR(run(m, s).time, 3.0 * kDt, 1e-12);
    }
    {
      // Pre-clipping before shaping (dsum_pre_clipping 8) versus clipping after shaping (clipping
      // 8). Pedestal 100, a two-sample step of 130 at samples 5 and 6 (z = 30, 30), shape {1, 1}.
      // Pre-clipped z = 8, 8: s5 = 8, s6 = 16, fires above 15 at 1.5 ns. Clipping after shaping
      // gives s6 = min(60, 8) = 8 and no trigger.
      CameraModel m = dsum({group({0})});
      m.trigger.dsum_shape = {1, 1};
      m.trigger.threshold = 15.0;
      Signals s(100.0);
      s.set(0, 5, 130.0);
      s.set(0, 6, 130.0);
      m.trigger.dsum_pre_clipping = 8;
      const TriggerResult pre = run(m, s, 100.0);
      CHECK(pre.triggered);
      CHECK_NEAR(pre.time, 6.0 * kDt, 1e-12);
      m.trigger.dsum_pre_clipping = 0;
      m.trigger.clipping = 8.0;
      CHECK(!run(m, s, 100.0).triggered);
    }
    {
      // Order after shaping: ignore-below, prescale, clipping. Samples -10, 50, 200, 7 (rest 0),
      // zero clip on: 0, 50, 200, 7; prescale 3/2 (truncated): 0, 75, 300, 10; clipping 100:
      // 0, 75, 100, 10. Clipping before prescale would give 150 at sample 2.
      CameraModel m = dsum({group({0})});
      m.trigger.dsum_pedsub = false;
      m.trigger.dsum_zero_clip = 1;
      m.trigger.dsum_prescale = {3, 2};
      m.trigger.clipping = 100.0;
      Signals s;
      s.set(0, 0, -10.0);
      s.set(0, 1, 50.0);
      s.set(0, 2, 200.0);
      s.set(0, 3, 7.0);
      m.trigger.threshold = 120.0;
      CHECK(!run(m, s).triggered);
      m.trigger.threshold = 80.0;
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 2.0 * kDt, 1e-12);

      // Ignore-below 60 replaces zero clipping: 50 is set to 0 (sample 1 does not fire at 40).
      // Without it sample 1 would fire at 0.25 ns.
      m.trigger.dsum_prescale = {1, 1};
      m.trigger.clipping = 0.0;
      m.trigger.dsum_ignore_below = 60;
      m.trigger.threshold = 40.0;
      CHECK_NEAR(run(m, s).time, 2.0 * kDt, 1e-12);
      m.trigger.dsum_ignore_below = 0;
      CHECK_NEAR(run(m, s).time, 1.0 * kDt, 1e-12);
    }
    {
      // Prescale division truncates toward zero: -3 / 2 = -1 (not -2). With threshold -2 the value
      // -1 exceeds it at sample 0 (time 0). A floor division would give -2 and no fire at sample 0.
      CameraModel m = dsum({group({0})});
      m.trigger.dsum_pedsub = false;
      m.trigger.dsum_prescale = {1, 2};
      m.trigger.threshold = -2.0;
      Signals s;
      s.set(0, 0, -3.0);
      CHECK_NEAR(run(m, s).time, 0.0, 1e-12);
    }
    {
      // Presum: member 0 is pixel 0 with pixel 1 added: patch 41 + 51 = 92; shift 1 gives 46
      // (individual pixel shifts would give 20 + 25 = 45). Threshold 45 fires at sample 3 (0.75
      // ns).
      CameraModel m = dsum({group({0})});
      m.trigger.dsum_pedsub = false;
      m.trigger.dsum_presum_shift = 1;
      TriggerGroup &g = m.trigger.groups[0];
      g.presum_from = {{1}};
      m.trigger.threshold = 45.0;
      Signals s;
      s.set(0, 3, 41.0);
      s.set(1, 3, 51.0);
      CHECK_NEAR(run(m, s).time, 3.0 * kDt, 1e-12);
      m.trigger.threshold = 46.0;
      CHECK(!run(m, s).triggered);

      // Patch limit 64 (dsum_presum_max) before the shift: min(92, 64) >> 1 = 32.
      m.trigger.threshold = 31.0;
      m.trigger.dsum_presum_max = 64;
      CHECK_NEAR(run(m, s).time, 3.0 * kDt, 1e-12);
      m.trigger.threshold = 32.0;
      CHECK(!run(m, s).triggered);

      // Without pre-summation the members are the pixels themselves: 41 >> 1 + 51 >> 1 = 20 + 25.
      TriggerGroup plain = group({0, 1});
      m.trigger.groups = {plain};
      m.trigger.dsum_presum_max = 0;
      m.trigger.threshold = 44.0;
      CHECK_NEAR(run(m, s).time, 3.0 * kDt, 1e-12);
      m.trigger.threshold = 45.0;
      CHECK(!run(m, s).triggered);
    }
    {
      // Negative patch sums with dsum_zero_clip < 0 (presum path): member 0 = pixel 0 (-20) plus
      // pixel 1 (0) is clamped to 0; member 1 = pixel 2 (30). Sum 30 > 20 fires at sample 3.
      // Without the clamp the sum is -20 + 30 = 10.
      CameraModel m = dsum({group({0, 2})});
      m.trigger.dsum_pedsub = false;
      m.trigger.dsum_zero_clip = -1;
      TriggerGroup &g = m.trigger.groups[0];
      g.presum_from = {{1}, {}};
      m.trigger.threshold = 20.0;
      Signals s;
      s.set(0, 3, -20.0);
      s.set(2, 3, 30.0);
      CHECK_NEAR(run(m, s).time, 3.0 * kDt, 1e-12);
      m.trigger.dsum_zero_clip = 0;
      CHECK(!run(m, s).triggered);
    }
    {
      // Full FlashCam-like chain: baseline 100, bumps of 140 at sample 10 in pixels 0 and 1, shape
      // [1, 1, -1, -1], zero clip, prescale 42/256 (40 -> 1680 / 256 = 6), clipping 85, presum
      // 0 + 1 with shift 1 and limit 127. Shaped 40, 40 at samples 10, 11 and 0 elsewhere.
      // Pre-summed patch 6 + 6 = 12, shifted to 6. Threshold 5 fires at sample 10 (2.5 ns);
      // threshold 6 does not fire.
      CameraModel m = dsum({group({0})});
      m.trigger.dsum_pedsub = false;
      m.trigger.dsum_shape = {1, 1, -1, -1};
      m.trigger.dsum_zero_clip = 1;
      m.trigger.dsum_prescale = {42, 256};
      m.trigger.clipping = 85.0;
      m.trigger.dsum_presum_shift = 1;
      m.trigger.dsum_presum_max = 127;
      m.trigger.groups[0].presum_from = {{1}};
      Signals s(100.0);
      s.set(0, 10, 140.0);
      s.set(1, 10, 140.0);
      m.trigger.threshold = 6.0;
      CHECK(!run(m, s).triggered);
      m.trigger.threshold = 5.0;
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 10.0 * kDt, 1e-12);
    }
    {
      // Time: sample time t0 + k dt plus delay (trigger_delay_compensation enters as -comp[2]).
      // Bump at sample 4 with t0 = 2 ns and delay -0.5 ns: 2 + 1 - 0.5 = 2.5 ns.
      CameraModel m = dsum({group({0})});
      m.trigger.threshold = 10.0;
      m.trigger.delay = -0.5;
      Signals s;
      s.set(0, 4, 50.0);
      TriggerInput in = s.input();
      in.t0 = 2.0;
      TriggerResult out;
      evaluate_trigger(m, in, out);
      CHECK(out.triggered);
      CHECK_NEAR(out.time, 2.5, 1e-12);
    }
    {
      // Non-integer FADC counts are rejected.
      CameraModel m = dsum({group({0})});
      Signals s;
      s.set(0, 0, 1.5);
      CHECK(throws_with([&] { run(m, s); }, "integer"));
    }

    // ---- per-pixel trigger mask and output amplitude ----
    {
      // Trigger-disabled pixel 0 still contributes to a digital sum (the sums do not
      // check the flag): 130 - 100 = 30 > 15 either way.
      CameraModel m = dsum({group({0, 1})});
      m.trigger.threshold = 15.0;
      m.trigger.pixel_trigger_disabled.assign(kPixels, 0);
      Signals s(100.0);
      s.set(0, 5, 130.0);
      CHECK(run(m, s, 100.0).triggered);
      m.trigger.pixel_trigger_disabled[0] = 1;
      CHECK(run(m, s, 100.0).triggered);
    }
    {
      // Trigger-disabled pixel 0 still contributes to an analog sum (5 + 5 = 10 > 9.5).
      CameraModel m = model(TriggerKind::analog_sum, {group({0, 1})});
      m.trigger.threshold = 9.5;
      m.trigger.pixel_trigger_disabled.assign(kPixels, 0);
      Signals s;
      s.step_at(0, 20, 5.0);
      s.step_at(1, 20, 5.0);
      CHECK(run(m, s).triggered);
      m.trigger.pixel_trigger_disabled[0] = 1;
      CHECK(run(m, s).triggered);
    }
    {
      // Trigger-disabled pixel 0 never fires its discriminator: the pair at 40 ns no longer makes
      // multiplicity 2.
      CameraModel m = majority();
      m.trigger.pixel_trigger_disabled.assign(kPixels, 0);
      Signals s;
      s.step_at(0, 40, 10.0);
      s.step_at(1, 40, 10.0);
      CHECK(run(m, s).triggered);
      m.trigger.pixel_trigger_disabled[0] = 1;
      CHECK(!run(m, s).triggered);
    }
    {
      // Majority output amplitude per pixel: pixel 0 has output 50 mV of a 100 mV nominal (scale 50
      // percent), pixel 1 nominal. Output shaping: fall 2 steps, gates 2 steps. Pixel 0 gate 40,
      // 41, fall at 42 gives 50 x 1 / 2 = 25; pixel 1 gate from 42. Sum at 42: 25 + 100 = 125, n =
      // (125 + 50) / 100 = 1: no trigger. With nominal output the sum is 150, n = 2 at 10.5 ns.
      CameraModel m = majority();
      m.trigger.gate_length = 0.5;
      m.trigger.output_fall_time = 0.5;
      m.trigger.output_amplitude = 100.0;
      Signals s;
      s.set(0, 40, 10.0);
      s.set(1, 42, 10.0);
      CHECK_NEAR(run(m, s).time, 10.5, 1e-12);
      m.trigger.pixel_output_amplitude.assign(kPixels, 100.0);
      m.trigger.pixel_output_amplitude[0] = 50.0;
      CHECK(!run(m, s).triggered);
    }

    // ---- validation of the digital sum and the per-pixel vectors ----
    {
      CameraModel m = model(TriggerKind::digital_sum, {group({0, 1})});
      m.trigger.threshold = 15.5;
      CHECK(throws_with([&] { m.validate(); }, "integer FADC counts"));
      m.trigger.threshold = 15.0;
      m.trigger.dsum_prescale = {1, 0};
      CHECK(throws_with([&] { m.validate(); }, "prescale"));
      m.trigger.dsum_prescale = {1, 1};
      m.trigger.dsum_presum_shift = -1;
      CHECK(throws_with([&] { m.validate(); }, "presum_shift"));
      m.trigger.dsum_presum_shift = 0;
      m.trigger.groups[0].presum_from = {{2}};
      CHECK(throws_with([&] { m.validate(); }, "one pre-summation list per member"));
    }
    {
      CameraModel m = model(TriggerKind::analog_sum, {group({0, 1})});
      m.trigger.dsum_shape = {1};
      CHECK(throws_with([&] { m.validate(); }, "not digital_sum"));
      m.trigger.dsum_shape.clear();
      m.trigger.groups[0].presum_from = {{2}, {}};
      CHECK(throws_with([&] { m.validate(); }, "pre-summation"));
    }
    {
      CameraModel m = majority();
      m.trigger.pixel_output_amplitude.assign(kPixels, 50.0);
      CHECK(throws_with([&] { m.validate(); }, "output_amplitude > 0"));
      m.trigger.output_amplitude = 100.0;
      m.trigger.pixel_output_amplitude.assign(kPixels - 1, 50.0);
      CHECK(throws_with([&] { m.validate(); }, "one value per pixel"));
      m.trigger.pixel_output_amplitude.clear();
      m.trigger.pixel_trigger_disabled.assign(kPixels, 2);
      CHECK(throws_with([&] { m.validate(); }, "0 or 1"));
    }

    // ---- multiple groups ----
    {
      // Groups A {0,1} at 5 ns, B {2,3} at 3 ns, C {4,5} at 3 ns (tie with B), D {6} never
      // (9 mV is not above 9.5 mV). Delay 1.5 ns: group times 6.5, 4.5, 4.5, NaN; B wins as lowest
      // index.
      CameraModel m =
          model(TriggerKind::analog_sum, {group({0, 1}), group({2, 3}), group({4, 5}), group({6})});
      m.trigger.threshold = 9.5;
      m.trigger.delay = 1.5;
      Signals s;
      s.step_at(0, 20, 5.0);
      s.step_at(1, 20, 5.0);
      s.step_at(2, 12, 5.0);
      s.step_at(3, 12, 5.0);
      s.step_at(4, 12, 5.0);
      s.step_at(5, 12, 5.0);
      s.step_at(6, 0, 9.0);
      const TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK(r.first_group == 1);
      CHECK_NEAR(r.time, 4.5, 1e-12);
      CHECK(r.group_fired.size() == 4);
      CHECK(r.group_fired[0] == 1 && r.group_fired[1] == 1 && r.group_fired[2] == 1 &&
            r.group_fired[3] == 0);
      CHECK_NEAR(r.group_time[0], 6.5, 1e-12);
      CHECK_NEAR(r.group_time[1], 4.5, 1e-12);
      CHECK_NEAR(r.group_time[2], 4.5, 1e-12);
      CHECK(std::isnan(r.group_time[3]));
    }

    // ---- input validation ----
    {
      const CameraModel m = model(TriggerKind::analog_sum, {group({0, 1})});
      const Signals s;
      TriggerResult out;
      TriggerInput in = s.input();

      TriggerInput wrong_pixels = in;
      wrong_pixels.n_pixels = kPixels - 1;
      CHECK(throws_with([&] { evaluate_trigger(m, wrong_pixels, out); }, "pixels"));

      TriggerInput wrong_dt = in;
      wrong_dt.dt = 0.5;
      CHECK(throws_with([&] { evaluate_trigger(m, wrong_dt, out); }, "time step"));

      TriggerInput null_signal = in;
      null_signal.signal = nullptr;
      CHECK(throws_with([&] { evaluate_trigger(m, null_signal, out); }, "null"));

      // A null matrix without samples is accepted (nothing to evaluate, no trigger).
      TriggerInput empty = in;
      empty.signal = nullptr;
      empty.n_steps = 0;
      evaluate_trigger(m, empty, out);
      CHECK(!out.triggered);
    }

    // ---- majority pre-summation ----
    {
      // Head pixel 0 (6 mV from 10 ns) with sources 1 and 2 (5 mV each, from 10 ns). The head's
      // discriminator input is the sum of the three rows: 16 mV above the 15 mV threshold at
      // 10 ns. The head alone (6 mV) and head plus one source (11 mV) do not reach it.
      CameraModel m = model(TriggerKind::majority, {group({0})});
      m.trigger.threshold = 15.0;
      m.trigger.gate_length = 4.0;
      m.trigger.hysteresis = 0.0;
      m.trigger.groups[0].presum_from = {{1, 2}};
      m.validate();
      Signals s;
      s.step_at(0, 40, 6.0);
      s.step_at(1, 40, 5.0);
      s.step_at(2, 40, 5.0);
      TriggerResult r = run(m, s);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 10.0, 1e-12);
      CHECK(r.first_group == 0);

      Signals one_source = s;
      one_source.step_at(2, 40, 0.0);
      CHECK(!run(m, one_source).triggered);

      CameraModel plain = m;
      plain.trigger.groups[0].presum_from.clear();
      CHECK(!run(plain, s).triggered);

      // A source has no discriminator of its own: with the head masked, the sources (12 mV) do
      // not fire anything, and a masked source contributes nothing to the head.
      CameraModel masked = m;
      masked.pixels.enabled[0] = 0;
      Signals loud;
      loud.step_at(1, 40, 12.0);
      CHECK(!run(masked, loud).triggered);
      CameraModel masked_source = m;
      masked_source.pixels.enabled[2] = 0;
      CHECK(!run(masked_source, s).triggered);
      // Trigger-disabled sources still contribute (sums do not check the flag).
      CameraModel disabled_source = m;
      disabled_source.trigger.pixel_trigger_disabled.assign(kPixels, 0);
      disabled_source.trigger.pixel_trigger_disabled[1] = 1;
      CHECK(run(disabled_source, s).triggered);
    }
    {
      // Analog-sum pre-summation is not a valid trigger (rejected by validation).
      CameraModel m = model(TriggerKind::analog_sum, {group({0, 1})});
      m.trigger.groups[0].presum_from = {{2}, {}};
      CHECK(throws_with([&] { m.validate(); }, "majority and digital sum"));

      // A pixel that is a member cannot also be a source, and a source feeds one head only.
      CameraModel chained = model(TriggerKind::majority, {group({0}), group({1})});
      chained.trigger.groups[0].presum_from = {{1}};
      CHECK(throws_with([&] { chained.validate(); }, "is a member and a pre-summed pixel"));
      CameraModel two_heads = model(TriggerKind::majority, {group({0, 3})});
      two_heads.trigger.groups[0].presum_from = {{1}, {1}};
      CHECK(throws_with([&] { two_heads.validate(); }, "two member pixels"));
      CameraModel self = model(TriggerKind::majority, {group({0})});
      self.trigger.groups[0].presum_from = {{0}};
      CHECK(throws_with([&] { self.validate(); }, "into itself"));
      // The same source listed in two groups of the same head is one assignment.
      CameraModel shared = model(TriggerKind::majority, {group({0}), group({0, 3})});
      shared.trigger.groups[0].presum_from = {{1}};
      shared.trigger.groups[1].presum_from = {{1}, {}};
      shared.validate();
    }
    // ---- digital sum: per-pixel pedestal ----
    {
      // Counts 100 everywhere. With per-pixel pedestals 100 (pixel 0) and 60 (pixel 1), pixel 1
      // gives 40 > 15 at the first sample. The common pedestal 100 would give 0 for both.
      CameraModel m = dsum({group({0, 1})});
      m.trigger.threshold = 15.0;
      Signals s(100.0);
      TriggerInput in = s.input(100.0);
      const std::vector<double> pedestals(kPixels, 100.0);
      std::vector<double> per_pixel = pedestals;
      per_pixel[1] = 60.0;
      in.pixel_pedestal = per_pixel.data();
      TriggerResult r;
      evaluate_trigger(m, in, r);
      CHECK(r.triggered);
      CHECK_NEAR(r.time, 0.0, 0.0);
      in.pixel_pedestal = pedestals.data();
      evaluate_trigger(m, in, r);
      CHECK(!r.triggered);
      std::vector<double> bad_pedestal = pedestals;
      bad_pedestal[3] = std::nan("");
      in.pixel_pedestal = bad_pedestal.data();
      CHECK(throws_with([&] { evaluate_trigger(m, in, r); }, "pixel pedestal must be finite"));
    }

    CHECK(check_failures == 0);
  });
}
