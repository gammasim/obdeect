#include "camera_fixtures.hpp"
#include "check.hpp"
#include "obdeect/camera/trigger.hpp"

#include <cstddef>
#include <vector>

int main() {
  return run_checks([] {
    using namespace obdeect::camera;
    CameraModel model = camera_fixtures::hex7();
    model.trigger.kind = TriggerKind::analog_sum;
    TriggerGroup group;
    group.pixels = {0, 1};
    group.required = {0, 0};
    group.multiplicity = 1;
    model.trigger.groups = {group};
    constexpr std::size_t steps = 80;
    std::vector<double> signal(7 * steps, 0.0);
    for (std::size_t k = 0; k < steps; ++k) {
      signal[k] = static_cast<double>(k);
      signal[steps + k] = static_cast<double>(k);
    }
    TriggerInput input;
    input.signal = signal.data();
    input.n_pixels = 7;
    input.n_steps = steps;
    input.dt = 0.25;
    input.t0 = 0.0;
    // Two equal ramps give 2*k mV at step k. The threshold is strict,
    // including equality at the last available sample.
    for (int threshold = 0; threshold <= 160; ++threshold) {
      model.trigger.threshold = threshold;
      TriggerResult result;
      evaluate_trigger(model, input, result);
      CHECK(result.triggered == (threshold < 158));
      if (!result.triggered)
        continue;
      CHECK_NEAR(result.time, 0.25 * (threshold / 2 + 1), 1e-12);
    }
  });
}
