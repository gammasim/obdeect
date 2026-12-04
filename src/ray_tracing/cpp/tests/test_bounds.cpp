// The response bound of an optical model against traced weights.
#include "check.hpp"

#include "obdeect/ray_tracing/bounds.hpp"
#include "obdeect/ray_tracing/trace.hpp"

#include <algorithm>
#include <vector>

using namespace obdeect::ray_tracing;

namespace {

// One spherical facet of focal length f; focal plane at z = f.
OpticalModel single_facet(double f, double half_width) {
  OpticalModel m;
  m.primary.facets.push_back({1,
                              {0, 0, 0},
                              {0, 0, 1},
                              {1, 0, 0},
                              {0, 1, 0},
                              {1, 0, 0},
                              {0, 1, 0},
                              half_width,
                              2 * f,
                              Aperture::circle});
  m.primary.grid = FacetGrid(m.primary.facets);
  m.focal_surface = {2, f, std::nullopt};
  return m;
}

// Paraboloid primary, flat secondary folding the focus to z = 0.
OpticalModel folded_paraboloid() {
  OpticalModel m;
  m.primary.asphere = Asphere{.id = 1,
                              .vertex_z = 0.0,
                              .inner_radius = 1.0,
                              .outer_radius = 6.0,
                              .scale = 1.0,
                              .coefficients = {0.0, 1.0 / 40.0}};
  Mirror secondary;
  secondary.asphere = Asphere{.id = 2,
                              .vertex_z = 5.0,
                              .inner_radius = 0.0,
                              .outer_radius = 3.0,
                              .scale = 1.0,
                              .coefficients = {0.0}};
  m.secondary = secondary;
  m.focal_surface = {3, 0.0,
                     Asphere{.id = 3,
                             .vertex_z = 0.0,
                             .inner_radius = 0.0,
                             .outer_radius = 0.5,
                             .scale = 1.0,
                             .coefficients = {0.0}}};
  return m;
}

// Wavelengths 250, 400, 550, 700 nm; incidence 0, p, 2p, 4p degrees. The
// response is flat up to p degrees and falls beyond, so photons near normal
// incidence reach the bound.
Response angle_response(double p) {
  const auto row = [](double v) { return std::vector<double>{v, v, 0.6 * v, 0.3 * v}; };
  Response r{.wavelength_min_nm = 250.0,
             .wavelength_step_nm = 150.0,
             .wavelength_count = 4,
             .incidence_deg = {0.0, p, 2 * p, 4 * p},
             .values = {}};
  for (const double v : {0.90, 0.95, 0.85, 0.70}) {
    const auto values = row(v);
    r.values.insert(r.values.end(), values.begin(), values.end());
  }
  return r;
}

// Map over [-half, half]^2: `hi` in the inner part, `lo` on the outer ring.
Map2D map(double lo, double hi, double half) {
  Map2D d;
  d.x_m = {-half, -0.5 * half, 0.5 * half, half};
  d.y_m = d.x_m;
  for (std::size_t i = 0; i < 4; ++i)
    for (std::size_t j = 0; j < 4; ++j)
      d.values.push_back(i == 0 || i == 3 || j == 0 || j == 3 ? lo : hi);
  d.zero_outside = true;
  return d;
}

// Photons over the dish (tilts up to 0.03 rad) at several wavelengths: no
// weight exceeds the bound, and some come close to it.
void check_model(const OpticalModel &m, double radius, std::uint64_t seed) {
  constexpr int n = 100000;
  for (const double lambda : {250.0, 300.0, 333.3, 400.0, 550.0, 700.0}) {
    const double bound = response_bound(m, lambda);
    double largest = 0.0;
    for (int i = 0; i < n; ++i) {
      const auto u = uniform4(seed, static_cast<std::uint64_t>(i), Stream::source);
      const double r = radius * std::sqrt(u[0]), phi = 6.283185307179586 * u[1];
      // Every fifth photon on axis, to reach the transmission maximum.
      const double tilt = i % 5 == 0 ? 0.0 : 0.03 * u[2];
      const double psi = 6.283185307179586 * u[3];
      const Vec3 direction = normalized({tilt * std::cos(psi), tilt * std::sin(psi), -1.0});
      const auto t = trace_photon(m, {{r * std::cos(phi), r * std::sin(phi), 30.0}, direction},
                                  lambda, 0.0, 1.0, static_cast<std::uint64_t>(i), seed);
      if (t.status != Status::detected)
        continue;
      // Bounded: a reflection on the primary and, for a dual mirror, on the secondary (see
      // response_bound). Other detections (none here) are not bounded.
      if (t.primary_surface == kNoSurface || (m.secondary && t.secondary_surface == kNoSurface))
        continue;
      CHECK(t.weight <= bound * 1.0);
      largest = std::max(largest, t.weight);
    }
    if (!(largest >= 0.9 * bound))
      std::fprintf(stderr, "bound loose at %g nm: largest weight %g, bound %g\n", lambda, largest,
                   bound);
    CHECK(largest >= 0.9 * bound);
  }
}

void bounds_single_mirror() {
  auto m = single_facet(10.0, 0.5);
  m.primary.reflectivity = angle_response(2.0);
  check_model(m, 0.45, 11);

  m.primary.degradation = map(0.8, 1.0, 0.6);
  check_model(m, 0.45, 12);

  m.telescope_transmission = TelescopeTransmission{.on_axis = 0.9,
                                                   .amplitude = 3.0,
                                                   .angular_scale_rad = 0.02,
                                                   .power = 2.0,
                                                   .outer_power = 1.5};
  check_model(m, 0.45, 13);
}

void bounds_camera_transmission() {
  auto m = single_facet(10.0, 0.5);
  m.primary.reflectivity = angle_response(2.0);
  m.camera_transmission = 0.8;
  check_model(m, 0.45, 14);
  m.telescope_transmission = TelescopeTransmission{.on_axis = 0.9,
                                                   .amplitude = 3.0,
                                                   .angular_scale_rad = 0.02,
                                                   .power = 2.0,
                                                   .outer_power = 1.5};
  check_model(m, 0.45, 15);
}

void bounds_window_and_camera_transmission() {
  auto m = single_facet(10.0, 0.5);
  Window window;
  window.internal_transmittance = Response{.wavelength_min_nm = 300.0,
                                           .wavelength_step_nm = 100.0,
                                           .wavelength_count = 1,
                                           .incidence_deg = {0.0},
                                           .values = {0.9}};
  m.camera_window = window;
  m.camera_transmission = 0.8;
  CHECK_NEAR(response_bound(m, 400.0), 0.9 * 0.8, 1e-11);
}

void bounds_dual_mirror() {
  auto m = folded_paraboloid();
  m.primary.reflectivity = angle_response(5.0);
  m.secondary->reflectivity = Response{.wavelength_min_nm = 250.0,
                                       .wavelength_step_nm = 150.0,
                                       .wavelength_count = 4,
                                       .incidence_deg = {0.0},
                                       .values = {0.9, 0.95, 0.92, 0.7}};
  check_model(m, 5.5, 21);

  m.secondary->degradation = map(0.85, 1.0, 3.0);
  m.telescope_transmission = TelescopeTransmission{.on_axis = 0.95,
                                                   .amplitude = 1.0,
                                                   .angular_scale_rad = 0.03,
                                                   .power = 2.0,
                                                   .outer_power = 1.0};
  check_model(m, 5.5, 22);
}

void bounds_exact_and_errors() {
  // No responses at all: the bound is 1 (within the rounding margin).
  const auto plain = single_facet(10.0, 0.5);
  CHECK_NEAR(response_bound(plain, 400.0), 1.0, 1e-11);
  // Wavelength-only table: exact interpolated value, edge values outside.
  auto m = single_facet(10.0, 0.5);
  m.primary.reflectivity = Response{.wavelength_min_nm = 300.0,
                                    .wavelength_step_nm = 100.0,
                                    .wavelength_count = 3,
                                    .incidence_deg = {0.0},
                                    .values = {0.9, 0.8, 0.7}};
  CHECK_NEAR(response_bound(m, 350.0), 0.85, 1e-11);
  CHECK_NEAR(response_bound(m, 100.0), 0.9, 1e-11);
  CHECK_NEAR(response_bound(m, 900.0), 0.7, 1e-11);
  m.primary.facets[0].optics.reflectivity = Response{.wavelength_min_nm = 300.0,
                                                     .wavelength_step_nm = 100.0,
                                                     .wavelength_count = 1,
                                                     .incidence_deg = {0.0},
                                                     .values = {0.98}};
  CHECK_NEAR(response_bound(m, 400.0), 0.98, 1e-11);
  // A transmission whose maximum is unknown is rejected.
  for (const auto &t : {TelescopeTransmission{.on_axis = 1.0,
                                              .amplitude = -1.0,
                                              .angular_scale_rad = 0.1,
                                              .power = 2.0,
                                              .outer_power = 1.0},
                        TelescopeTransmission{.on_axis = 1.0,
                                              .amplitude = 1.0,
                                              .angular_scale_rad = 0.0,
                                              .power = 2.0,
                                              .outer_power = 1.0},
                        TelescopeTransmission{.on_axis = 1.0,
                                              .amplitude = 1.0,
                                              .angular_scale_rad = 0.1,
                                              .power = 0.0,
                                              .outer_power = 1.0},
                        TelescopeTransmission{.on_axis = 1.0,
                                              .amplitude = 1.0,
                                              .angular_scale_rad = 0.1,
                                              .power = 2.0,
                                              .outer_power = -1.0}}) {
    m.telescope_transmission = t;
    bool threw = false;
    try {
      (void)response_bound(m, 400.0);
    } catch (const ModelError &) {
      threw = true;
    }
    CHECK(threw);
    threw = false;
    try {
      validate_bound_support(m);
    } catch (const ModelError &) {
      threw = true;
    }
    CHECK(threw);
  }
  m.telescope_transmission = TelescopeTransmission{
      .on_axis = 1.0, .amplitude = 1.0, .angular_scale_rad = 0.1, .power = 2.0, .outer_power = 1.0};
  validate_bound_support(m); // A valid transmission does not throw.
  validate_bound_support(plain);
}

// ResponseBound (the degradation maxima computed once) gives exactly response_bound.
void bounds_cached_maxima() {
  auto m = folded_paraboloid();
  m.primary.reflectivity = angle_response(5.0);
  m.primary.degradation = map(0.85, 1.0, 3.0);
  m.secondary->reflectivity = Response{.wavelength_min_nm = 250.0,
                                       .wavelength_step_nm = 150.0,
                                       .wavelength_count = 4,
                                       .incidence_deg = {0.0},
                                       .values = {0.9, 0.95, 0.92, 0.7}};
  m.secondary->degradation = map(0.7, 0.9, 2.0);
  m.telescope_transmission = TelescopeTransmission{.on_axis = 0.95,
                                                   .amplitude = 1.0,
                                                   .angular_scale_rad = 0.03,
                                                   .power = 2.0,
                                                   .outer_power = 1.0};
  const ResponseBound cached(m);
  for (double lambda = 200.0; lambda <= 700.0; lambda += 7.3)
    CHECK(cached.at(lambda) == response_bound(m, lambda));
}

} // namespace

void all_tests() {
  bounds_exact_and_errors();
  bounds_single_mirror();
  bounds_camera_transmission();
  bounds_window_and_camera_transmission();
  bounds_dual_mirror();
  bounds_cached_maxima();
}

int main() { return run_checks(all_tests); }
