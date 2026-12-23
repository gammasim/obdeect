#include "check.hpp"

#include "camera_fixtures.hpp"
#include "obdeect/camera/curve.hpp"
#include "obdeect/camera/electronics.hpp"
#include "obdeect/camera/model.hpp"

#include <algorithm>
#include <cstdint>
#include <vector>

using namespace obdeect::camera;

namespace {

// Triangle pulse (peak 1 at 2 ns, zero outside 0..4 ns) on the 0.5 ns grid of the fixtures.
Curve triangle() { return Curve{.x = {0.0, 2.0, 4.0}, .y = {0.0, 1.0, 0.0}}; }

// Gain with a linear triangle pulse and two templates: 50 x triangle at 100 p.e. and 80 x
// triangle at 1000 p.e. (synthetic values, complete pulse in nominal single-p.e. peaks).
GainChannel templated_gain() {
  GainChannel g{.pulse_shape = triangle(), .amplitude = 10.0};
  g.intensity_templates = {
      IntensityTemplate{.intensity = 100.0,
                        .pulse_shape = Curve{.x = {0.0, 2.0, 4.0}, .y = {0.0, 50.0, 0.0}}},
      IntensityTemplate{.intensity = 1000.0,
                        .pulse_shape = Curve{.x = {0.0, 2.0, 4.0}, .y = {0.0, 80.0, 0.0}}}};
  return g;
}

// n photoelectrons of amplitude `a` each, all at the same nominal time `t` (one pixel, no NSB).
PixelPulses same_time_pulses(std::size_t n, double t, double a) {
  PixelPulses p;
  p.offsets = {0, static_cast<std::uint32_t>(n)};
  p.time.assign(n, t);
  p.nominal_time.assign(n, t);
  p.amplitude.assign(n, a);
  p.is_nsb.assign(n, 0);
  return p;
}

// Digitized pulses of a pixel: the template path, evaluated at the FADC sample k = 1 (bin end 2 ns
// for interval 1 ns, origin and t0 = 0).
double sample_with_templates(const PixelPulses &p, const GainChannel &g, double *out, std::size_t n,
                             bool *applied) {
  const IntensityReference ref = intensity_reference(g, 0.0, 1.0 / fadc_phases);
  IntensityHistogram scratch;
  *applied = accumulate_template_pulses(p, 0, g, ref, 0.0, 1.0, 0.0, n, out, scratch);
  return out[1];
}

} // namespace

int main() {
  return run_checks([] {
    const GainChannel g = templated_gain();
    const std::size_t n = 4;
    std::vector<double> out(n, 0.0);

    // Intensity reference without jitter: the linear pulse, peak 1, same area.
    const IntensityReference plain = intensity_reference(g, 0.0, 0.025);
    CHECK_NEAR(*std::max_element(plain.response.begin(), plain.response.end()), 1.0, 1e-12);
    double area = 0.0;
    for (double v : plain.response) {
      area += v * 0.025;
    }
    CHECK_NEAR(area, pulse_area(g.pulse_shape), 1e-3);

    // Jitter smears the reference: peak 1 again, wider (area of the pulse is kept).
    const IntensityReference smeared = intensity_reference(g, 0.5, 0.025);
    CHECK_NEAR(*std::max_element(smeared.response.begin(), smeared.response.end()), 1.0, 1e-12);
    double smeared_area = 0.0;
    std::size_t above_half = 0;
    for (double v : smeared.response) {
      smeared_area += v * 0.025;
      above_half += v >= 0.5 ? 1 : 0;
    }
    // The reference is normalised to its (lower) smeared peak, so its area grows; it is not the
    // unit-area pulse of the jitter convolution.
    CHECK(smeared_area > area);
    CHECK(above_half * 0.025 > 2.0); // FWHM of the triangle is 2 ns

    // Effective intensity: two photoelectrons 10 ns apart do not add up; the peak is one of them.
    PixelPulses apart = same_time_pulses(2, 0.0, 150.0);
    apart.nominal_time[1] = apart.time[1] = 10.0;
    IntensityHistogram scratch;
    CHECK_NEAR(effective_intensity(apart, 0, plain, scratch), 150.0, 1e-9);
    // Triangles offset by 1 ns overlap at 1.5 times the individual peak.
    apart.nominal_time[1] = 1.0;
    CHECK_NEAR(effective_intensity(apart, 0, plain, scratch), 225.0, 1e-9);
    apart.nominal_time[1] = 1.0e6;
    CHECK_NEAR(effective_intensity(apart, 0, plain, scratch), 150.0, 1e-9);
    CHECK(scratch.size() == 2);
    apart.nominal_time[1] = 1.0e30;
    bool rejected = false;
    try {
      (void)effective_intensity(apart, 0, plain, scratch);
    } catch (const std::invalid_argument &) {
      rejected = true;
    }
    CHECK(rejected);
    // Photoelectrons at the same time add up; the reference peak is 1.
    CHECK_NEAR(effective_intensity(same_time_pulses(300, 0.0, 1.0), 0, plain, scratch), 300.0,
               1e-9);

    // Below the lowest template (100 p.e.): the linear path applies.
    bool applied = true;
    sample_with_templates(same_time_pulses(50, 0.0, 1.0), g, out.data(), n, &applied);
    CHECK(!applied);

    // Between the templates: linear weight w = (300 - 100) / 900 = 2/9.
    // Sample 1 ends at 2 ns; the PE time is on the 1/40 phase grid (fadc_phase_time), so the
    // templates are evaluated at rel = 2 - fadc_phase_time(0) = 1.9875 ns.
    const double rel = 2.0 - fadc_phase_time(0.0, 0.0, 1.0);
    const double w = 2.0 / 9.0;
    const double lo_value =
        50.0 * rel / 2.0; // triangle template at 100 p.e., rel on its rising edge
    const double hi_value = 80.0 * rel / 2.0; // template at 1000 p.e.
    const double mid =
        sample_with_templates(same_time_pulses(300, 0.0, 1.0), g, out.data(), n, &applied);
    CHECK(applied);
    CHECK_NEAR(mid, 10.0 * ((1.0 - w) * lo_value + w * hi_value), 1e-9);

    // Above the highest template (1000 p.e.): the last template is held, no extrapolation.
    const double high =
        sample_with_templates(same_time_pulses(5000, 0.0, 1.0), g, out.data(), n, &applied);
    CHECK(applied);
    CHECK_NEAR(high, 10.0 * hi_value, 1e-9);

    // The result does not depend on the order of the photoelectrons.
    PixelPulses forward = same_time_pulses(3, 0.0, 1.0);
    forward.time = forward.nominal_time = {0.0, 0.5, 1.5};
    forward.amplitude = {100.0, 200.0, 300.0};
    PixelPulses backward = forward;
    backward.time = backward.nominal_time = {1.5, 0.5, 0.0};
    backward.amplitude = {300.0, 200.0, 100.0};
    std::vector<double> a(n), b(n);
    const IntensityReference ref = intensity_reference(g, 0.0, 0.025);
    CHECK(accumulate_template_pulses(forward, 0, g, ref, 0.0, 1.0, 0.0, n, a.data(), scratch));
    CHECK(accumulate_template_pulses(backward, 0, g, ref, 0.0, 1.0, 0.0, n, b.data(), scratch));
    for (std::size_t k = 0; k < n; ++k) {
      CHECK_NEAR(a[k], b[k], 1e-12);
    }

    // Model checks: at least two templates, intensities >= 1 p.e. and strictly increasing.
    CameraModel m;
    camera_fixtures::add_pixel(m, 0.0, 0.0);
    camera_fixtures::set_common(m);
    GainChannel with_limits = g;
    with_limits.pedestal = 400.0;
    with_limits.max_signal = 4095.0;
    m.electronics.gains = {with_limits};
    m.pixel_shape = PixelShape::circle;
    m.pixel_size = 0.05;
    m.validate();
    const CameraModel &base = m;
    CameraModel one = base;
    one.electronics.gains[0].intensity_templates.pop_back();
    CHECK(throws_with([&] { one.validate(); }, "at least two templates"));
    CameraModel descending = m;
    std::swap(descending.electronics.gains[0].intensity_templates[0].intensity,
              descending.electronics.gains[0].intensity_templates[1].intensity);
    CHECK(throws_with([&] { descending.validate(); }, "strictly increasing"));
    CameraModel below_one = m;
    below_one.electronics.gains[0].intensity_templates[0].intensity = 0.5;
    CHECK(throws_with([&] { below_one.validate(); }, ">= 1 p.e."));
  });
}
