#include "check.hpp"
#include "obdeect/camera/electronics.hpp"

#include <vector>

int main() {
  return run_checks([] {
    using namespace obdeect::camera;
    const Curve shape{.x = {-1.0, 0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.5, 0.0}};
    CHECK_NEAR(pulse_area(shape), 1.5, 1e-12);
    for (int scale = 1; scale <= 10; ++scale) {
      Curve scaled = shape;
      for (double &value : scaled.y) {
        value *= scale;
      }
      CHECK_NEAR(pulse_area(scaled), scale * pulse_area(shape), 1e-12);
    }
    PixelPulses pulses;
    pulses.offsets = {0, 3};
    pulses.time = {-0.3, 1.1, 4.0};
    pulses.amplitude = {0.5, 1.0, 2.0};
    constexpr std::size_t n = 64;
    std::vector<double> reference(n), scaled_samples(n);
    accumulate_fadc_pulses(pulses, 0, shape, 1.0, 0.0, 0.5, 0.0, n, reference.data());
    // Sample 7 ends at 4 ns. The isolated pulse is placed at the centre of
    // the first 1/40-sample phase bin after 4 ns, on a unit-slope rising edge.
    constexpr double phase_offset_ns = 0.5 / (2 * 40);
    CHECK_NEAR(reference[7], 2. * (1. - phase_offset_ns), 1e-12);
    for (double gain : {0.25, 0.75, 2., 4.}) {
      accumulate_fadc_pulses(pulses, 0, shape, gain, 0.0, 0.5, 0.0, n, scaled_samples.data());
      for (std::size_t i = 0; i < n; ++i)
        CHECK_NEAR(scaled_samples[i], gain * reference[i], 1e-12);
    }
  });
}
