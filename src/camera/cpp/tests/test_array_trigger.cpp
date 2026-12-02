#include "check.hpp"

#include "obdeect/camera/array_trigger.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

using namespace obdeect::camera;

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double c_m_per_ns = 0.299792458;

TelescopeSummary hit(std::uint32_t id, double trigger_time, bool mono = false) {
  TelescopeSummary s;
  s.telescope = id;
  s.triggered = true;
  s.trigger_time = trigger_time;
  s.mono = mono;
  return s;
}

TelescopeSummary quiet(std::uint32_t id, TelescopeStatus status = TelescopeStatus::completed) {
  TelescopeSummary s;
  s.telescope = id;
  s.status = status;
  return s;
}

bool same_value(double a, double b) { return (std::isnan(a) && std::isnan(b)) || a == b; }

bool same(const ArrayDecision &a, const ArrayDecision &b) {
  if (a.accepted != b.accepted || a.readout != b.readout || a.in_coincidence != b.in_coincidence ||
      a.missing != b.missing || a.central_time.size() != b.central_time.size()) {
    return false;
  }
  for (std::size_t i = 0; i < a.central_time.size(); ++i) {
    if (!same_value(a.central_time[i], b.central_time[i])) {
      return false;
    }
  }
  return true;
}

// Four telescopes on a square of 50 m: ids 0..3 at (0,0), (50,0), (0,50), (50,50).
ArrayTriggerConfig square_array() {
  ArrayTriggerConfig config;
  config.telescopes = {
      {0, 0.0, 0.0, 0.0}, {1, 50.0, 0.0, 0.0}, {2, 0.0, 50.0, 0.0}, {3, 50.0, 50.0, 0.0}};
  return config;
}

} // namespace

int main() {
  return run_checks([] {
    {
      ArrayTriggerConfig config = square_array();
      config.groups = {{{0, 1}, 2, 10.0}};
      auto first = hit(0, 20.0);
      auto second = hit(1, 30.0);
      first.time_origin = second.time_origin = 1e18;
      const auto decision = decide(config, {second, first});
      CHECK(!decision.accepted);
      CHECK_NEAR(decision.central_time[1], 10.0, 1e-12);
      second.trigger_time = 29.0;
      CHECK(decide(config, {first, second}).accepted);
      first.time_origin = second.time_origin = std::numeric_limits<double>::max();
      first.trigger_time = std::numeric_limits<double>::max();
      first.delay = std::numeric_limits<double>::max();
      CHECK(throws_with([&] { (void)decide(config, {first, second}); }, "central time"));
    }
    // Two telescopes at zenith pointing: triggers 5 ns apart are accepted, 15 ns apart are not.
    ArrayTriggerConfig pair;
    pair.telescopes = {{0, 0.0, 0.0, 0.0}, {1, 50.0, 0.0, 0.0}};
    pair.groups = {{{0, 1}, 2, 10.0}};
    {
      const ArrayDecision d = decide(pair, {hit(0, 20.0), hit(1, 25.0)});
      CHECK(d.accepted);
      CHECK(d.readout == (std::vector<std::uint8_t>{1, 1}));
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{1, 1}));
      CHECK(d.missing.empty());
      CHECK_NEAR(d.central_time[1] - d.central_time[0], 5.0, 1e-12);
      // Reported central times are relative to the earliest triggered telescope.
      CHECK_NEAR(d.central_time[0], 0.0, 1e-12);
    }
    {
      const ArrayDecision d = decide(pair, {hit(0, 20.0), hit(1, 35.0)});
      CHECK(!d.accepted);
      CHECK(d.readout == (std::vector<std::uint8_t>{0, 0}));
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{0, 0}));
    }
    {
      // The window is half-open: a separation equal to the window is outside it.
      const ArrayDecision d = decide(pair, {hit(0, 20.0), hit(1, 30.0)});
      CHECK(!d.accepted);
    }

    // Source-derived reference: sim_telarray common/sim_signal.c, revision
    // 37bf9f2040f1f29c42b2c51bd776666eef0a8420, group coincidence loop.
    // Its lower edge permits 0.1 ns of rounding, while the upper edge is strict.
    // These are analytic inputs evaluated against that loop, not a simulator run.
    {
      ArrayTriggerConfig config = square_array();
      config.groups = {{{0, 1, 2}, 3, 10.0}};
      std::vector<TelescopeSummary> rounded = {hit(0, 0.0), hit(1, 0.05), hit(2, 10.02)};
      do {
        CHECK(decide(config, rounded).accepted);
      } while (
          std::next_permutation(rounded.begin(), rounded.end(), [](const auto &a, const auto &b) {
            return a.telescope < b.telescope;
          }));
      CHECK(!decide(config, {hit(0, 0.0), hit(1, 0.11), hit(2, 10.10)}).accepted);
      CHECK(!decide(config, {hit(0, 0.0), hit(1, 0.05), hit(2, 10.05)}).accepted);
    }

    // Off-zenith wavefront: 100 m along the pointing azimuth at zenith 40 deg. Local trigger
    // times are earlier by the geometric delay (s . r) / c, so central times must agree.
    const double zen = 40.0 * pi / 180.0;
    const double az = 30.0 * pi / 180.0;
    ArrayTriggerConfig tilted;
    tilted.pointing_azimuth = az;
    tilted.pointing_zenith = zen;
    tilted.telescopes = {{0, 0.0, 0.0, 0.0},
                         {1, 100.0 * std::cos(az), -100.0 * std::sin(az), 0.0},
                         {2, -20.0, 40.0, 10.0}};
    tilted.groups = {{{0, 1, 2}, 3, 1.0}};
    const double s[3] = {std::sin(zen) * std::cos(az), -std::sin(zen) * std::sin(az),
                         std::cos(zen)};
    const double origin[3] = {3.0, 7.0, -2.5};
    const double delay[3] = {1.5, 0.0, 4.0};
    std::vector<TelescopeSummary> wavefront;
    for (std::size_t i = 0; i < 3; ++i) {
      const ArrayTelescope &t = tilted.telescopes[i];
      const double along = s[0] * t.x + s[1] * t.y + s[2] * t.z;
      TelescopeSummary summary = hit(t.telescope, 40.0 - origin[i] - delay[i] - along / c_m_per_ns);
      summary.time_origin = origin[i];
      summary.delay = delay[i];
      wavefront.push_back(summary);
      CHECK_NEAR(central_time(summary, t, tilted), 40.0, 1e-9);
    }
    {
      const ArrayDecision d = decide(tilted, wavefront);
      CHECK(d.accepted);
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{1, 1, 1}));
      // All three share one central time (40 ns absolute), so relative to the earliest: 0 ns.
      CHECK_NEAR(d.central_time[0], 0.0, 1e-9);
      CHECK_NEAR(d.central_time[1], 0.0, 1e-9);
      CHECK_NEAR(d.central_time[2], 0.0, 1e-9);
    }

    // Missing (no summary or failed) versus untriggered and skipped.
    ArrayTriggerConfig five;
    five.telescopes = {{0, 0.0, 0.0, 0.0},
                       {1, 50.0, 0.0, 0.0},
                       {2, 0.0, 50.0, 0.0},
                       {3, 50.0, 50.0, 0.0},
                       {4, 100.0, 0.0, 0.0}};
    five.groups = {{{0, 1, 2, 3, 4}, 2, 10.0}};
    {
      TelescopeSummary untriggered = quiet(1);
      TelescopeSummary failed = hit(3, 21.0);
      failed.status = TelescopeStatus::failed;
      const ArrayDecision d =
          decide(five, {hit(0, 20.0), untriggered, quiet(2, TelescopeStatus::skipped), failed});
      CHECK(!d.accepted);
      CHECK(d.missing == (std::vector<std::uint32_t>{3, 4}));
      CHECK(std::isnan(d.central_time[1]));
      CHECK(std::isnan(d.central_time[2]));
      CHECK(std::isnan(d.central_time[3]));
      CHECK(std::isfinite(d.central_time[0]));
      CHECK(d.readout == (std::vector<std::uint8_t>{0, 0, 0, 0, 0}));
    }

    // Permutation invariance: all orders of four summaries give the same decision.
    {
      ArrayTriggerConfig config = square_array();
      config.telescopes.push_back({4, 100.0, 0.0, 0.0}); // expected but missing
      config.groups = {{{0, 1, 2, 3}, 2, 10.0}};
      const std::vector<TelescopeSummary> base = {hit(0, 20.0), hit(1, 25.0), hit(2, 300.0),
                                                  hit(3, 22.0)};
      const ArrayDecision reference = decide(config, base);
      CHECK(reference.accepted);
      CHECK(reference.missing == (std::vector<std::uint32_t>{4}));
      // Every triggered member of a satisfied group is in coincidence.
      CHECK(reference.in_coincidence == (std::vector<std::uint8_t>{1, 1, 1, 1, 0}));
      std::vector<std::size_t> order = {0, 1, 2, 3};
      std::size_t permutations = 0;
      do {
        std::vector<TelescopeSummary> permuted;
        for (const std::size_t k : order) {
          permuted.push_back(base[k]);
        }
        ++permutations;
        CHECK(same(decide(config, permuted), reference));
      } while (std::next_permutation(order.begin(), order.end()));
      CHECK(permutations == 24);
    }

    // Duplicate summaries, unknown telescope ids and invalid configurations throw.
    CHECK(throws_with([&] { (void)decide(pair, {hit(0, 20.0), hit(0, 21.0)}); }, "duplicate"));
    CHECK(throws_with([&] { (void)decide(pair, {hit(9, 20.0)}); }, "unknown"));
    CHECK(throws_with(
        [&] {
          ArrayTriggerConfig c = pair;
          c.groups.clear();
          (void)decide(c, {});
        },
        "no coincidence group"));
    CHECK(throws_with(
        [&] {
          ArrayTriggerConfig c = pair;
          c.groups[0].telescopes.push_back(7);
          (void)decide(c, {});
        },
        "unknown telescope 7"));
    CHECK(throws_with(
        [&] {
          ArrayTriggerConfig c = pair;
          c.groups[0].multiplicity = 3;
          (void)decide(c, {});
        },
        "multiplicity"));
    CHECK(throws_with(
        [&] { (void)decide(pair, {hit(0, std::numeric_limits<double>::quiet_NaN())}); }, "finite"));

    // Multiplicity 3 with a sliding window over four telescopes.
    ArrayTriggerConfig trio = square_array();
    trio.groups = {{{0, 1, 2, 3}, 3, 10.0}};
    {
      const ArrayDecision d = decide(trio, {hit(0, 0.0), hit(1, 4.0), hit(2, 8.0), hit(3, 20.0)});
      CHECK(d.accepted);
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{1, 1, 1, 1}));
    }
    {
      // Pairs within 10 ns, but no window with three members.
      const ArrayDecision d = decide(trio, {hit(0, 0.0), hit(1, 6.0), hit(2, 12.0)});
      CHECK(!d.accepted);
    }
    {
      const ArrayDecision d = decide(trio, {hit(0, 0.0), hit(1, 6.0), hit(2, 12.0), hit(3, 13.0)});
      CHECK(d.accepted);
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{1, 1, 1, 1}));
    }

    // Mono fallback: a single triggered mono telescope outside any group is accepted and read
    // out alone, with or without hard stereo.
    ArrayTriggerConfig four = square_array();
    four.groups = {{{0, 1}, 2, 10.0}};
    for (const bool hard : {false, true}) {
      four.groups[0].hard_stereo = hard;
      const ArrayDecision d = decide(four, {hit(2, 30.0, true)});
      CHECK(d.accepted);
      CHECK(d.readout == (std::vector<std::uint8_t>{0, 0, 1, 0}));
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{0, 0, 0, 0}));
    }
    {
      // A single triggered telescope without mono flag is not an accepted event.
      four.groups[0].hard_stereo = false;
      const ArrayDecision d = decide(four, {hit(2, 30.0)});
      CHECK(!d.accepted);
      CHECK(d.readout == (std::vector<std::uint8_t>{0, 0, 0, 0}));
    }

    // Stereo: telescopes 0 and 1 coincide; telescope 3 triggers outside the coincidence.
    // Without hard stereo it is read out. With hard stereo (readout_ok), a telescope
    // of an unsatisfied hard group is not read out, unless it is a mono telescope; a telescope in
    // no hard group is read out.
    const std::vector<TelescopeSummary> stereo = {hit(0, 20.0), hit(1, 22.0), hit(3, 25.0)};
    four.groups = {{{0, 1}, 2, 10.0}};
    {
      const ArrayDecision d = decide(four, stereo);
      CHECK(d.accepted);
      CHECK(d.readout == (std::vector<std::uint8_t>{1, 1, 0, 1}));
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{1, 1, 0, 0}));
    }
    four.groups = {{{0, 1}, 2, 10.0, true}, {{2, 3}, 2, 10.0, true}};
    {
      const ArrayDecision d = decide(four, stereo);
      CHECK(d.accepted);
      CHECK(d.readout == (std::vector<std::uint8_t>{1, 1, 0, 0}));
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{1, 1, 0, 0}));
    }
    {
      const ArrayDecision d = decide(four, {hit(0, 20.0), hit(1, 22.0), hit(3, 25.0, true)});
      CHECK(d.readout == (std::vector<std::uint8_t>{1, 1, 0, 1}));
    }
    four.groups = {{{0, 1}, 2, 10.0, true}};
    {
      const ArrayDecision d = decide(four, stereo);
      CHECK(d.readout == (std::vector<std::uint8_t>{1, 1, 0, 1}));
    }

    // Minimum separation (min_separation): two members 10 m
    // apart with multiplicity 2 pass only if the separation is at most 10 m (>= test) and the
    // nearest telescope is isolated beyond min_separation.
    ArrayTriggerConfig close;
    close.telescopes = {{0, 0.0, 0.0, 0.0}, {1, 10.0, 0.0, 0.0}};
    close.groups = {{{0, 1}, 2, 10.0, false, 40.0}};
    {
      const ArrayDecision d = decide(close, {hit(0, 20.0), hit(1, 20.0)});
      CHECK(!d.accepted);
      CHECK(d.readout == (std::vector<std::uint8_t>{0, 0}));
    }
    close.groups = {{{0, 1}, 2, 10.0, false, 5.0}};
    {
      const ArrayDecision d = decide(close, {hit(0, 20.0), hit(1, 20.0)});
      CHECK(d.accepted);
      CHECK(d.in_coincidence == (std::vector<std::uint8_t>{1, 1}));
    }
    close.groups = {{{0, 1}, 2, 10.0, false, 10.0}};
    {
      const ArrayDecision d = decide(close, {hit(0, 20.0), hit(1, 20.0)});
      CHECK(d.accepted);
    }
    {
      // Telescopes beyond min_separation (50 m apart) are always separated.
      ArrayTriggerConfig far;
      far.telescopes = {{0, 0.0, 0.0, 0.0}, {1, 50.0, 0.0, 0.0}};
      far.groups = {{{0, 1}, 2, 10.0, false, 40.0}};
      CHECK(decide(far, {hit(0, 20.0), hit(1, 20.0)}).accepted);
    }
    {
      // Multiplicity 1 and hard-stereo groups do not apply min_separation .
      ArrayTriggerConfig single = close;
      single.groups = {{{0, 1}, 1, 10.0, false, 40.0}};
      CHECK(decide(single, {hit(0, 20.0)}).accepted);
      ArrayTriggerConfig hard = close;
      hard.groups = {{{0, 1}, 2, 10.0, true, 40.0}};
      CHECK(decide(hard, {hit(0, 20.0), hit(1, 20.0)}).accepted);
    }
    {
      // Three members: 0 and 1 are 10 m apart, 2 is 60 m away from both. Member 2 is isolated
      // beyond 40 m and members 0 and 1 each have 2 at a separation of 60 m (and 50 m): all count.
      ArrayTriggerConfig three;
      three.telescopes = {{0, 0.0, 0.0, 0.0}, {1, 10.0, 0.0, 0.0}, {2, 60.0, 0.0, 0.0}};
      three.groups = {{{0, 1, 2}, 2, 10.0, false, 40.0}};
      CHECK(decide(three, {hit(0, 20.0), hit(1, 20.0), hit(2, 20.0)}).accepted);
      // Three within 20 m of each other: no member is separated, so the group fails.
      ArrayTriggerConfig crowd;
      crowd.telescopes = {{0, 0.0, 0.0, 0.0}, {1, 10.0, 0.0, 0.0}, {2, 20.0, 0.0, 0.0}};
      crowd.groups = {{{0, 1, 2}, 2, 10.0, false, 40.0}};
      CHECK(!decide(crowd, {hit(0, 20.0), hit(1, 20.0), hit(2, 20.0)}).accepted);
    }
    {
      ArrayTriggerConfig bad = close;
      bad.groups = {{{0, 1}, 2, 10.0, false, -1.0}};
      CHECK(throws_with([&] { (void)decide(bad, {hit(0, 20.0)}); }, "min_separation"));
    }
  });
}
