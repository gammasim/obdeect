// Contract tests of the local trigger: time bookkeeping of the three kinds, the majority
// discriminator and its output shaping in amplitude mode, and independent reference
// implementations of the analog-sum shaping and the digital sum. Expectations follow the
// definitions in obdeect/camera/trigger.hpp; the step is dt = 1 / (4 x sampling_rate).

#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/model.hpp"
#include "obdeect/camera/trigger.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace obdeect::camera;

namespace {

constexpr std::size_t n_pix = 7;
constexpr std::size_t n_steps = 80;

// Deterministic 64-bit LCG (Knuth MMIX constants), uniform in [0, 1).
class Lcg {
public:
  explicit Lcg(std::uint64_t seed) : state_(seed) {}
  double next() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state_ >> 11) * 0x1.0p-53;
  }
  int integer(int low, int high) { return low + static_cast<int>(next() * (high - low + 1)); }

private:
  std::uint64_t state_;
};

struct Signals {
  std::vector<double> data = std::vector<double>(n_pix * n_steps, 0.0);
  void set(std::size_t pixel, std::size_t step, double value) {
    data[pixel * n_steps + step] = value;
  }
  void from(std::size_t pixel, std::size_t first, double value, std::size_t last = n_steps) {
    for (std::size_t k = first; k < last; ++k)
      set(pixel, k, value);
  }
};

TriggerGroup group(std::vector<std::uint32_t> pixels, std::uint32_t multiplicity = 1) {
  TriggerGroup g;
  g.pixels = pixels;
  g.required.assign(pixels.size(), 0);
  g.multiplicity = multiplicity;
  return g;
}

// A model at the given FADC sampling rate (GHz): the step is 1 / (4 rate) ns.
CameraModel model_at(TriggerKind kind, std::vector<TriggerGroup> groups, double rate = 1.0) {
  CameraModel m = camera_fixtures::hex7();
  m.electronics.sampling_rate = rate;
  m.electronics.trace_length = 120.0;
  m.electronics.n_samples = 40;
  m.trigger.kind = kind;
  m.trigger.groups = std::move(groups);
  m.trigger.time_step = 0.25 / rate;
  m.trigger.threshold = 10.0;
  m.trigger.gate_length = 4.0;
  m.trigger.hysteresis = 0.0;
  return m;
}

TriggerResult run(const CameraModel &m, const Signals &s, double t0 = 0.0,
                  double report_offset = 0.0, double pedestal = 0.0) {
  TriggerInput in;
  in.signal = s.data.data();
  in.n_pixels = n_pix;
  in.n_steps = n_steps;
  in.t0 = t0;
  in.dt = m.trigger.time_step;
  in.pedestal = pedestal;
  in.report_offset = report_offset;
  TriggerResult out;
  evaluate_trigger(m, in, out);
  return out;
}

// The reported time is t0 + k dt + report_offset, plus the delay of the trigger, for every kind.
void time_bookkeeping() {
  for (const TriggerKind kind :
       {TriggerKind::analog_sum, TriggerKind::majority, TriggerKind::digital_sum}) {
    CameraModel m = model_at(kind, {group({0, 1}, 1)});
    m.trigger.delay = 0.75;
    if (kind == TriggerKind::digital_sum) {
      m.trigger.threshold = 5.0;
      m.trigger.clipping = 0.0;
    }
    Signals s;
    s.from(0, 20, 12.0);
    const TriggerResult r = run(m, s, 2.0, 1.5);
    CHECK(r.triggered);
    CHECK_NEAR(r.time, 2.0 + 20 * 0.25 + 1.5 + 0.75, 1e-12);
    CHECK_NEAR(r.group_time[0], r.time, 0.0);
    const TriggerResult plain = run(m, s);
    CHECK_NEAR(plain.time, 20 * 0.25 + 0.75, 1e-12);
  }
}

// The step must equal the model's time step to a relative 1e-9; a digital sum needs a finite
// pedestal, the other kinds do not read it.
void input_checks() {
  CameraModel m = model_at(TriggerKind::analog_sum, {group({0})});
  Signals s;
  TriggerInput in;
  in.signal = s.data.data();
  in.n_pixels = n_pix;
  in.n_steps = n_steps;
  TriggerResult out;
  in.dt = 0.25 * (1.0 + 5e-10);
  evaluate_trigger(m, in, out);
  in.dt = 0.25 + 5e-10; // relative 2e-9
  CHECK(throws_with([&] { evaluate_trigger(m, in, out); }, "time step"));
  in.dt = 0.25 - 5e-10;
  CHECK(throws_with([&] { evaluate_trigger(m, in, out); }, "time step"));
  in.dt = 0.25;
  in.pedestal = std::numeric_limits<double>::quiet_NaN();
  evaluate_trigger(m, in, out); // not read by an analog sum
  CameraModel d = model_at(TriggerKind::digital_sum, {group({0})});
  CHECK(throws_with([&] { evaluate_trigger(d, in, out); }, "pedestal must be finite"));
  in.pedestal = 0.0;
  evaluate_trigger(d, in, out);
}

// The hysteresis lowers the level only while an episode lasts: a signal between level and
// level - hysteresis does not start an episode, but it keeps one alive.
void hysteresis_starts_no_episode() {
  CameraModel m = model_at(TriggerKind::majority, {group({0})});
  m.trigger.threshold = 10.0;
  m.trigger.hysteresis = 4.0;
  Signals s;
  s.from(0, 0, 8.0); // between 6 and 10: no episode
  CHECK(!run(m, s).triggered);
  s.from(0, 12, 12.0); // starts the episode
  CHECK_NEAR(run(m, s).time, 12 * 0.25, 1e-12);
  // Kept alive at 8, ended below 6: the discriminator then starts a new episode only at 10.
  Signals t;
  t.from(0, 5, 12.0, 6);
  t.from(0, 6, 8.0, 10);
  t.from(0, 10, 5.0, 12);
  t.from(0, 12, 8.0, 20);
  m.trigger.gate_length = 0.25; // one step per gate
  m.trigger.groups = {group({0}, 1)};
  const TriggerResult r = run(m, t);
  CHECK(r.triggered && r.pixel_fired[0] == 1);
  CHECK_NEAR(r.time, 5 * 0.25, 1e-12);
  // Multiplicity-2 view: only the first episode produces a gate (the second never reaches 10).
  m.trigger.groups = {group({0, 1}, 1)};
  Signals u = t;
  u.from(1, 0, 0.0);
  CHECK_NEAR(run(m, u).time, 5 * 0.25, 1e-12);
}

// A strict gate opens one gate per episode; a new gate can start only once an episode has ended
// after the previous gate was closed (an episode ending inside the gate does not reopen it).
void strict_gate() {
  const auto strict_model = [](bool strict) {
    CameraModel m = model_at(TriggerKind::majority, {group({0, 1}, 2)});
    m.trigger.gate_length = 1.0; // 4 steps
    m.trigger.gate_strict = strict;
    return m;
  };
  // A long episode of pixel 0 keeps one gate (strict) or a continuous output (not strict); pixel 1
  // joins at step 10.
  Signals a;
  a.from(0, 0, 20.0);
  a.from(1, 10, 20.0);
  CHECK(!run(strict_model(true), a).triggered);
  CHECK_NEAR(run(strict_model(false), a).time, 10 * 0.25, 1e-12);
  // Episode 1 of pixel 0 on steps 0-3 (gate 0-3), a gap at step 4 (after the gate), episode 2 from
  // step 5 opens a second gate (5-8): pixel 1 from step 6 meets it.
  Signals b;
  b.from(0, 0, 20.0, 4);
  b.from(0, 5, 20.0);
  b.from(1, 6, 20.0);
  const TriggerResult after = run(strict_model(true), b);
  CHECK(after.triggered);
  CHECK_NEAR(after.time, 6 * 0.25, 1e-12);
  CHECK(after.pixel_fired[0] == 1 && after.pixel_fired[1] == 1);
  // A gap at step 2 inside the gate (0-3): the second episode cannot open a gate, so pixel 1 from
  // step 4 never meets a gate of pixel 0.
  Signals c;
  c.from(0, 0, 20.0, 2);
  c.from(0, 3, 20.0);
  c.from(1, 4, 20.0);
  CHECK(!run(strict_model(true), c).triggered);
}

// Amplitude mode (a rise or fall time is given): the output of each pixel is its full output level
// in the gate; the group is over threshold when (sum - offset) / 100 reaches the multiplicity.
// The multiplicity offset is rounded to whole percent, half up.
void multiplicity_offset_rounding() {
  for (const double offset : {-0.5, -0.126, 0.0, 0.005, 0.126, 0.2, 0.5}) {
    const long long off = static_cast<long long>(std::floor(100.0 * offset + 0.5));
    CameraModel m = model_at(TriggerKind::majority, {group({0, 1}, 2)});
    m.trigger.output_rise_time = 0.3; // amplitude mode, a rise of one step: no ramp
    m.trigger.output_amplitude = 1.0;
    m.trigger.multiplicity_offset = offset;
    Signals s;
    s.from(0, 8, 20.0);
    s.from(1, 8, 20.0);
    // Pixel 1 contributes nothing: the sum is the full output of pixel 0 (s0 percent).
    const auto fires = [&](long long s0) {
      m.trigger.pixel_output_amplitude = {
          static_cast<double>(s0) / 100.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0};
      m.validate();
      const TriggerResult r = run(m, s);
      CHECK(!r.triggered || std::abs(r.time - 8 * 0.25) < 1e-12);
      return r.triggered;
    };
    CHECK(fires(200 + off));
    CHECK(!fires(200 + off - 1));
  }
}

// Binary logic needs a rise and a fall time of zero; with either one given the output is an
// amplitude and the multiplicity offset applies. At 2 GHz the step is 0.125 ns.
void logic_and_amplitude_modes() {
  const auto single = [](double rate, double rise, double fall, double offset) {
    CameraModel m = model_at(TriggerKind::majority, {group({0}, 1)}, rate);
    m.trigger.output_rise_time = rise;
    m.trigger.output_fall_time = fall;
    m.trigger.multiplicity_offset = offset;
    m.trigger.output_amplitude = 1.0;
    Signals s;
    s.from(0, 10, 20.0);
    return run(m, s).triggered;
  };
  for (const double rate : {1.0, 2.0}) {
    CHECK(single(rate, 0.0, 0.0, 0.5));  // logic: one gate is one count
    CHECK(!single(rate, 0.3, 0.0, 0.5)); // amplitude: (100 - 50) / 100 = 0 < 1
    CHECK(!single(rate, 0.0, 0.3, 0.5));
    CHECK(single(rate, 0.3, 0.3, -0.5));
  }
}

// The output of one pixel in percent: full in the gate, a linear rise before and fall after it,
// in integer arithmetic. Each ramp step counts for a group at or above 50 % (multiplicity 1,
// offset -50 %), so the length of the over-threshold stretch (min_time) tells the ramp values.
void output_ramps() {
  const auto fires_at = [](double rate, double rise, double fall, double min_time, double scale,
                           std::size_t pulse_step) {
    CameraModel m = model_at(TriggerKind::majority, {group({0}, 1)}, rate);
    m.trigger.gate_length = 1.0;
    m.trigger.output_rise_time = rise;
    m.trigger.output_fall_time = fall;
    m.trigger.output_amplitude = 1.0;
    m.trigger.min_time = min_time;
    m.trigger.pixel_output_amplitude = {scale, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    m.validate();
    Signals s;
    s.set(0, pulse_step, 20.0); // one step above threshold: one gate
    const TriggerResult r = run(m, s);
    return r.triggered ? r.time : -1.0;
  };
  // 1 GHz (0.25 ns steps): a rise or fall of 1 ns is 4 steps, values 75, 50, 25 %. The stretch
  // over 50 % is 2 rise steps + 4 gate steps + 2 fall steps = 8 steps, ending on step 25.
  CHECK_NEAR(fires_at(1.0, 1.0, 1.0, 0.0, 1.0, 20), 18 * 0.25, 1e-12);
  CHECK_NEAR(fires_at(1.0, 1.0, 1.0, 0.5, 1.0, 20), 19 * 0.25, 1e-12);
  CHECK_NEAR(fires_at(1.0, 1.0, 1.0, 2.0, 1.0, 20), 25 * 0.25, 1e-12);
  CHECK(fires_at(1.0, 1.0, 1.0, 2.25, 1.0, 20) < 0.0);
  // A fall of 0.5 ns is 2 steps (one ramp value, 50 %): 2 + 4 + 1 = 7 steps, ending on step 24.
  CHECK_NEAR(fires_at(1.0, 1.0, 0.5, 1.75, 1.0, 20), 24 * 0.25, 1e-12);
  CHECK(fires_at(1.0, 1.0, 0.5, 2.0, 1.0, 20) < 0.0);
  // A rise of 0.5 ns is 2 steps (one ramp value, 50 %): 1 + 4 + 2 = 7 steps, ending on step 25.
  CHECK_NEAR(fires_at(1.0, 0.5, 1.0, 1.75, 1.0, 20), 25 * 0.25, 1e-12);
  CHECK(fires_at(1.0, 0.5, 1.0, 2.0, 1.0, 20) < 0.0);
  // A rise or fall shorter than two steps gives no ramp (4 gate steps only).
  CHECK_NEAR(fires_at(1.0, 0.3, 0.3, 0.0, 1.0, 20), 20 * 0.25, 1e-12);
  CHECK_NEAR(fires_at(1.0, 0.3, 0.3, 0.75, 1.0, 20), 22 * 0.25, 1e-12);
  CHECK_NEAR(fires_at(1.0, 0.3, 0.3, 1.0, 1.0, 20), 23 * 0.25, 1e-12);
  CHECK(fires_at(1.0, 0.3, 0.3, 1.25, 1.0, 20) < 0.0);
  // The ramp scales with the full output of the pixel: at 30 % (integer arithmetic 30 x 3 / 4 = 22,
  // x 2 / 4 = 15, x 1 / 4 = 7), nothing reaches 50 % of the nominal, so with a lower
  // multiplicity offset (below) the same pulse gives only the gate.
  CHECK(fires_at(1.0, 1.0, 1.0, 0.0, 0.3, 20) <
        0.0); // gate 30 % + 50 % offset: (30 + 50) / 100 = 0
  // 150 %: the ramp values are 112, 75, 37 (truncated); the stretch over 50 % is 2 + 4 + 2.
  CHECK_NEAR(fires_at(1.0, 1.0, 1.0, 2.0, 1.5, 20), 25 * 0.25, 1e-12);
  CHECK(fires_at(1.0, 1.0, 1.0, 2.25, 1.5, 20) < 0.0);
  // At 2 GHz (0.125 ns steps) the ramp length is (rise x 4 + 0.5) / (1 / rate) steps: 0.5 ns gives
  // 5 steps (values 80, 60, 40, 20 %): the stretch over 50 % is 2 + 8 + 2 = 12 steps from step 38.
  CHECK_NEAR(fires_at(2.0, 0.5, 0.5, 0.0, 1.0, 40), 38 * 0.125, 1e-12);
  CHECK_NEAR(fires_at(2.0, 0.5, 0.5, 1.5, 1.0, 40), 49 * 0.125, 1e-12);
  CHECK(fires_at(2.0, 0.5, 0.5, 1.625, 1.0, 40) < 0.0);
}

// A required member must be at its full output: on a ramp it does not count as full.
void required_member_in_amplitude_mode() {
  CameraModel m = model_at(TriggerKind::majority, {group({1, 2}, 1)});
  m.trigger.groups[0].required = {0, 1}; // pixel 2 is required
  m.trigger.gate_length = 1.0;
  m.trigger.output_rise_time = 1.0;
  m.trigger.output_fall_time = 1.0;
  m.trigger.output_amplitude = 1.0;
  Signals s;
  s.from(1, 5, 20.0, 6); // pixel 1 keeps the group over threshold from step 5
  s.set(2, 20, 20.0);    // the required pixel: ramp from step 18, full output from step 20
  const TriggerResult r = run(m, s);
  CHECK(r.triggered);
  CHECK_NEAR(r.time, 20 * 0.25, 1e-12);
  // Its realized full output of 150 % is also reached in the gate.
  m.trigger.pixel_output_amplitude = {1.0, 1.0, 1.5, 1.0, 1.0, 1.0, 1.0};
  m.validate();
  CHECK_NEAR(run(m, s).time, 20 * 0.25, 1e-12);
  // In logic mode the gate is the full output.
  CameraModel logic = model_at(TriggerKind::majority, {group({1, 2}, 1)});
  logic.trigger.groups[0].required = {0, 1};
  logic.trigger.gate_length = 1.0;
  CHECK_NEAR(run(logic, s).time, 20 * 0.25, 1e-12);
}

// The ramp length is (rise x 4 + 0.5) / (FADC interval) steps, an expression kept from the
// reference simulation: at 2 GHz a rise of 1 ns is 9 steps of 0.125 ns. A full output of 200 %
// with a multiplicity offset of +30 % puts the level of the group at 130 %: the ramp values
// 200 (9 - j) / 9 reach it for j <= 3 (j <= 2 for the 8 steps of a different expression).
void ramp_length_at_two_gigahertz() {
  CameraModel m = model_at(TriggerKind::majority, {group({0}, 1)}, 2.0);
  m.trigger.gate_length = 1.0;
  m.trigger.output_rise_time = 1.0;
  m.trigger.output_fall_time = 1.0;
  m.trigger.output_amplitude = 1.0;
  m.trigger.multiplicity_offset = 0.3;
  m.trigger.pixel_output_amplitude = {2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
  m.validate();
  Signals s;
  s.set(0, 40, 20.0);
  const TriggerResult r = run(m, s);
  CHECK(r.triggered);
  CHECK_NEAR(r.time, 37 * 0.125, 1e-12);
}

// The integral of the excess over the group threshold (pixel steps): at multiplicity 2 and
// offset -50 % two full pixels give 0.5 per step; the group fires once it reaches the minimum.
void excess_integral() {
  CameraModel m = model_at(TriggerKind::majority, {group({0, 1}, 2)});
  m.trigger.output_rise_time = 0.3; // amplitude mode
  m.trigger.output_amplitude = 1.0;
  Signals s;
  s.from(0, 8, 20.0);
  s.from(1, 8, 20.0);
  // min_sigsum / output_amplitude / step = excess needed: 0.12 / 0.25 = 0.48 (first step 0.5).
  m.trigger.min_sigsum = 0.12;
  CHECK_NEAR(run(m, s).time, 8 * 0.25, 1e-12);
  m.trigger.min_sigsum = 0.14; // 0.56: reached after the second step (1.0)
  CHECK_NEAR(run(m, s).time, 9 * 0.25, 1e-12);
  m.trigger.min_sigsum = 0.26; // 1.04: after the third step
  CHECK_NEAR(run(m, s).time, 10 * 0.25, 1e-12);
}

// A pixel pre-summed into a head has no discriminator of its own: the head fires on the sum of
// its rows (a source that is masked does not contribute), also for head pixel 0.
void presummed_sources() {
  CameraModel m = model_at(TriggerKind::majority, {group({0, 2}, 1)});
  m.trigger.groups[0].presum_from = {{1}, {}};
  m.validate();
  Signals s;
  s.from(1, 12, 12.0);
  const TriggerResult r = run(m, s);
  CHECK(r.triggered);
  CHECK(r.pixel_fired[0] == 1 && r.pixel_fired[1] == 0);
  CHECK_NEAR(r.time, 12 * 0.25, 1e-12);
  CameraModel masked = m;
  masked.pixels.enabled[1] = 0;
  CHECK(!run(masked, s).triggered);
  // Two sources add up: neither alone is over the threshold.
  CameraModel two = model_at(TriggerKind::majority, {group({0, 3}, 1)});
  two.trigger.groups[0].presum_from = {{1, 2}, {}};
  two.validate();
  Signals t;
  t.from(1, 6, 6.0);
  t.from(2, 6, 6.0);
  const TriggerResult u = run(two, t);
  CHECK(u.triggered && u.pixel_fired[1] == 0 && u.pixel_fired[2] == 0);
  CHECK_NEAR(u.time, 6 * 0.25, 1e-12);
}

// Analog sum against an independent implementation: shaped by asum_shape with an offset in whole
// steps (truncated), clipped per pixel, summed over the enabled members (trigger-disabled pixels
// still count), the first step strictly above the threshold.
void analog_sum_reference() {
  Lcg rng(31);
  int fired = 0;
  const int configs = 400;
  for (int c = 0; c < configs; ++c) {
    CameraModel m = model_at(TriggerKind::analog_sum, {});
    std::vector<std::uint32_t> a, b;
    for (std::uint32_t p = 0; p < n_pix; ++p) {
      if (rng.next() < 0.6)
        a.push_back(p);
      if (rng.next() < 0.5)
        b.push_back(p);
    }
    if (a.empty())
      a.push_back(0);
    if (b.empty())
      b.push_back(6);
    m.trigger.groups = {group(a), group(b)};
    const int taps = rng.integer(0, 4);
    for (int i = 0; i < taps; ++i)
      m.trigger.asum_shape.push_back(rng.next() * 2.0 - 0.4);
    m.trigger.asum_offset = 0.25 * (rng.integer(-5, 5) + 0.6 * rng.next());
    m.trigger.clipping = rng.next() < 0.5 ? 0.0 : 2.0 + 4.0 * rng.next();
    m.trigger.threshold = 3.0 + 10.0 * rng.next();
    m.trigger.delay = rng.next() < 0.5 ? 0.0 : 0.3;
    for (std::size_t p = 0; p < n_pix; ++p)
      m.pixels.enabled[p] = rng.next() < 0.8 ? 1 : 0;
    if (rng.next() < 0.5)
      m.trigger.pixel_trigger_disabled = {0, 1, 0, 0, 1, 0, 0};
    Signals s;
    for (std::size_t p = 0; p < n_pix; ++p) {
      const double burst = rng.next() < 0.5 ? 0.0 : 5.0 * rng.next();
      const std::size_t start = static_cast<std::size_t>(rng.integer(0, 60));
      for (std::size_t k = 0; k < n_steps; ++k)
        s.set(p, k, rng.next() * 0.8 + (k >= start && k < start + 8 ? burst : 0.0));
    }
    const TriggerResult r = run(m, s, 1.0, 0.5);
    // Reference.
    const auto offset = static_cast<long long>(m.trigger.asum_offset / m.trigger.time_step);
    const std::vector<double> shape =
        m.trigger.asum_shape.empty() ? std::vector<double>{1.0} : m.trigger.asum_shape;
    const auto shaped = [&](std::size_t p, long long k) {
      double v = 0.0;
      for (std::size_t i = 0; i < shape.size(); ++i) {
        const long long idx = k + offset - static_cast<long long>(i);
        if (idx >= 0 && idx < static_cast<long long>(n_steps))
          v += s.data[p * n_steps + static_cast<std::size_t>(idx)] * shape[i];
      }
      if (m.trigger.clipping > 0.0 && v > m.trigger.clipping)
        v = m.trigger.clipping;
      return v;
    };
    for (std::size_t g = 0; g < 2; ++g) {
      double expected = std::numeric_limits<double>::quiet_NaN();
      for (long long k = 0; k < static_cast<long long>(n_steps) && std::isnan(expected); ++k) {
        double sum = 0.0;
        for (const std::uint32_t p : m.trigger.groups[g].pixels)
          if (m.pixels.enabled[p] != 0)
            sum += shaped(p, k);
        if (sum > m.trigger.threshold)
          expected = 1.0 + static_cast<double>(k) * 0.25 + 0.5 + m.trigger.delay;
      }
      CHECK(r.group_fired[g] == (std::isnan(expected) ? 0 : 1));
      if (!std::isnan(expected)) {
        CHECK_NEAR(r.group_time[g], expected, 1e-9);
        ++fired;
      }
    }
  }
  CHECK(fired > configs / 4 && fired < configs * 2 - configs / 4); // both outcomes are common
}

// Digital sum against an independent implementation of the documented steps: pedestal
// subtraction (truncated), pre-clipping, shaping with clamped indices, ignore-below or zero clip,
// prescale, clipping, then the group sum with the pre-summation patch path or a per-pixel shift.
void digital_sum_reference() {
  Lcg rng(77);
  int fired = 0;
  const int configs = 600;
  for (int c = 0; c < configs; ++c) {
    CameraModel m = model_at(TriggerKind::digital_sum, {}, 1.0);
    Trigger &t = m.trigger;
    std::vector<std::uint32_t> a, b;
    for (std::uint32_t p = 0; p < n_pix; ++p) {
      if (rng.next() < 0.6)
        a.push_back(p);
      if (rng.next() < 0.4)
        b.push_back(p);
    }
    if (a.empty())
      a.push_back(1);
    if (b.size() < 2)
      b = {0, 5};
    t.groups = {group(a), group(b)};
    if (rng.next() < 0.5) { // pre-summation in the second group
      t.groups[1].presum_from.assign(b.size(), {});
      t.groups[1].presum_from[0] = {static_cast<std::uint32_t>(rng.integer(0, 6))};
      t.groups[1].presum_from[1] = {static_cast<std::uint32_t>(rng.integer(0, 6)),
                                    static_cast<std::uint32_t>(rng.integer(0, 6))};
    }
    t.dsum_pedsub = rng.next() < 0.7;
    t.dsum_pre_clipping = rng.next() < 0.4 ? rng.integer(15, 60) : 0;
    const int taps = rng.integer(0, 4);
    for (int i = 0; i < taps; ++i)
      t.dsum_shape.push_back(rng.integer(-2, 3));
    t.dsum_shape_offset = rng.integer(-2, 2);
    t.dsum_offset = rng.next() < 0.5 ? 0.0 : rng.integer(-2, 3) + 0.5 * rng.next();
    t.dsum_ignore_below = rng.next() < 0.3 ? rng.integer(1, 20) : 0;
    t.dsum_zero_clip = rng.next() < 0.6 ? 0 : (rng.next() < 0.5 ? 1 : -1);
    const std::int64_t prescales[4][2] = {{1, 1}, {3, 2}, {1, 2}, {5, 3}};
    const auto &ps = prescales[rng.integer(0, 3)];
    t.dsum_prescale = {ps[0], ps[1]};
    t.clipping = rng.next() < 0.4 ? rng.integer(10, 80) : 0.0;
    t.dsum_presum_shift = rng.next() < 0.5 ? 0 : rng.integer(1, 2);
    t.dsum_presum_max = rng.next() < 0.5 ? 0 : rng.integer(20, 90);
    t.threshold = rng.integer(5, 120);
    t.delay = 0.25;
    for (std::size_t p = 0; p < n_pix; ++p)
      m.pixels.enabled[p] = rng.next() < 0.85 ? 1 : 0;
    const double pedestal = rng.next() < 0.5 ? 10.0 : 10.9;
    Signals s;
    for (std::size_t p = 0; p < n_pix; ++p) {
      const int start = rng.integer(0, 60);
      const int height = rng.integer(0, 40);
      for (std::size_t k = 0; k < n_steps; ++k) {
        const int bump =
            (static_cast<int>(k) >= start && static_cast<int>(k) < start + 6) ? height : 0;
        s.set(p, k, 10 + bump + rng.integer(0, 3));
      }
    }
    const TriggerResult r = run(m, s, 0.0, 0.0, pedestal);

    // Reference.
    const long long n = static_cast<long long>(n_steps);
    const std::vector<std::int64_t> shape =
        t.dsum_shape.empty() ? std::vector<std::int64_t>{1} : t.dsum_shape;
    const long long ks = t.dsum_shape_offset + static_cast<long long>(t.dsum_offset / 1.0);
    std::vector<std::vector<std::int64_t>> sample(n_pix, std::vector<std::int64_t>(n_steps, 0));
    for (std::size_t p = 0; p < n_pix; ++p) {
      if (m.pixels.enabled[p] == 0)
        continue;
      std::vector<std::int64_t> z(n_steps);
      for (std::size_t k = 0; k < n_steps; ++k) {
        z[k] = static_cast<std::int64_t>(s.data[p * n_steps + k]) -
               (t.dsum_pedsub ? static_cast<std::int64_t>(pedestal) : 0);
        if (t.dsum_pre_clipping > 0)
          z[k] = std::min<std::int64_t>(z[k], t.dsum_pre_clipping);
      }
      for (long long j = 0; j < n; ++j) {
        std::int64_t acc = 0;
        for (std::size_t i = 0; i < shape.size(); ++i) {
          const long long idx = std::min(std::max(j - static_cast<long long>(i) + ks, 0LL), n - 1);
          acc += shape[i] * z[static_cast<std::size_t>(idx)];
        }
        std::int64_t v = acc;
        if (t.dsum_ignore_below > 0) {
          if (v < t.dsum_ignore_below)
            v = 0;
        } else if (t.dsum_zero_clip > 0 && v < 0) {
          v = 0;
        }
        if (t.dsum_prescale[0] != t.dsum_prescale[1])
          v = v * t.dsum_prescale[0] / t.dsum_prescale[1];
        if (t.clipping > 0.0 && v > static_cast<std::int64_t>(t.clipping))
          v = static_cast<std::int64_t>(t.clipping);
        sample[p][static_cast<std::size_t>(j)] = v;
      }
    }
    const std::int64_t unlimited = (std::int64_t{1} << 24) - 1;
    const std::int64_t limit = t.dsum_presum_max > 0 ? t.dsum_presum_max : unlimited;
    const bool patch_path = t.dsum_presum_shift > 0 || limit < unlimited || t.dsum_zero_clip < 0;
    for (std::size_t g = 0; g < 2; ++g) {
      const TriggerGroup &grp = t.groups[g];
      double expected = std::numeric_limits<double>::quiet_NaN();
      for (std::size_t k = 0; k < n_steps && std::isnan(expected); ++k) {
        std::int64_t sum = 0;
        for (std::size_t j = 0; j < grp.pixels.size(); ++j) {
          std::int64_t v = sample[grp.pixels[j]][k];
          if (!grp.presum_from.empty()) {
            for (const std::uint32_t q : grp.presum_from[j])
              v += sample[q][k];
            if (patch_path) {
              v = std::min(std::max<std::int64_t>(v, 0), limit);
              v = v >> t.dsum_presum_shift;
            }
          } else {
            v = v >> t.dsum_presum_shift;
          }
          sum += v;
        }
        if (static_cast<double>(sum) > t.threshold)
          expected = static_cast<double>(k) * 0.25 + t.delay;
      }
      CHECK(r.group_fired[g] == (std::isnan(expected) ? 0 : 1));
      if (!std::isnan(expected)) {
        CHECK_NEAR(r.group_time[g], expected, 1e-12);
        ++fired;
      }
    }
  }
  CHECK(fired > configs / 4 && fired < configs * 2 - configs / 4);
}

// The two ignore/zero-clip rules and their precedence, with exact edge values on one pixel.
void digital_sum_edges() {
  CameraModel m = model_at(TriggerKind::digital_sum, {group({0}, 1)});
  m.trigger.threshold = 0.0;
  m.trigger.clipping = 0.0;
  Signals s;
  s.set(0, 10, 7.0);
  m.trigger.dsum_ignore_below = 7; // a sample equal to the limit is kept
  CHECK(run(m, s).triggered);
  m.trigger.dsum_ignore_below = 8; // below the limit gives 0
  CHECK(!run(m, s).triggered);
}

} // namespace

int main() {
  return run_checks([] {
    time_bookkeeping();
    input_checks();
    hysteresis_starts_no_episode();
    strict_gate();
    multiplicity_offset_rounding();
    logic_and_amplitude_modes();
    output_ramps();
    required_member_in_amplitude_mode();
    ramp_length_at_two_gigahertz();
    excess_integral();
    presummed_sources();
    analog_sum_reference();
    digital_sum_reference();
    digital_sum_edges();
  });
}
