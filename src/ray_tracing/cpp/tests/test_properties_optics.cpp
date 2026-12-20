#include "check.hpp"
#include "obdeect/ray_tracing/trace.hpp"
#include <cmath>
using namespace obdeect::ray_tracing;

namespace {
void spherical_facet() {
  const Facet facet{3,         {0, 0, 0}, {0, 0, 1}, {1, 0, 0}, {0, 1, 0},
                    {1, 0, 0}, {0, 1, 0}, 2,         20,        Aperture::circle};
  const Response response{.wavelength_min_nm = 400,
                          .wavelength_step_nm = 100,
                          .wavelength_count = 2,
                          .incidence_deg = {0, 60},
                          .values = {0.2, 0.4, 0.6, 0.8}};
  for (int i = 0; i <= 100; ++i) {
    const double x = (i - 50) / 50.0;
    const Ray ray{{x, 0, 10}, {0, 0, -1}};
    const auto hit = facet.intersect(ray, kMinDistanceM);
    CHECK(hit);
    if (!hit)
      continue;
    CHECK_NEAR(norm(hit->point - ray.at(hit->t)), 0, 1e-13);
    CHECK_NEAR(norm(hit->point - Vec3{0, 0, 20}), 20, 1e-12);
    CHECK_NEAR(norm(hit->normal), 1, 1e-14);
    const Vec3 out = reflect(ray.direction, hit->normal);
    CHECK_NEAR(norm(reflect(out, hit->normal) - ray.direction), 0, 1e-14);
    CHECK_NEAR(norm(out), 1, 1e-14);
    CHECK_NEAR(dot(out, hit->normal), -dot(ray.direction, hit->normal), 1e-14);
    const double t = i / 100.0;
    CHECK_NEAR(response.at(400 + 100 * t, 60 * t), 0.2 + 0.6 * t, 1e-14);
  }
}

void parallel_window() {
  OpticalModel model;
  model.focal_surface = {1, 1.0, std::nullopt};
  const Response index{300, 1, 1, {0}, {1.5}};
  const Response transmission{300, 1, 1, {0}, {0.9}};
  model.camera_window = Window{2, Window::Shape::flat, 0, 1, 0, 0.1, 10, 11, index, transmission};
  auto clear = model;
  clear.camera_window.reset();
  for (int i = 0; i <= 50; ++i) {
    const double theta = i * 0.01;
    const Ray ray{{0, 0, -1}, {std::sin(theta), 0, std::cos(theta)}};
    const auto hit =
        trace_photon(model, ray, 400, 0, 1, 0, 1, {.apply_responses = true, .direct = true});
    const auto reference =
        trace_photon(clear, ray, 400, 0, 1, 0, 1, {.apply_responses = true, .direct = true});
    CHECK(hit.status == Status::detected);
    CHECK(reference.status == Status::detected);
    // Parallel interfaces restore the incident direction. The lateral shift
    // follows from Snell's law inside the 0.1 m plate.
    CHECK_NEAR(norm(hit.direction - ray.direction), 0, 1e-14);
    const double shift =
        0.1 * (std::tan(theta) -
               std::sin(theta) / std::sqrt(1.5 * 1.5 - std::sin(theta) * std::sin(theta)));
    CHECK_NEAR(reference.position.x - hit.position.x, shift, 1e-12);
    CHECK(hit.weight > 0 && hit.weight <= 0.9);
  }
}
} // namespace

int main() {
  return run_checks([] {
    spherical_facet();
    parallel_window();
  });
}
