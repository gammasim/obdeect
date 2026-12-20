// Camera-window geometry, group delay, and optical-model loading.
#include "check.hpp"

#include "obdeect/ray_tracing/model_hash.hpp"
#include "obdeect/ray_tracing/model_json.hpp"
#include "obdeect/ray_tracing/trace.hpp"

#include <cmath>
#include <string>

using namespace obdeect::ray_tracing;

namespace {

Response constant(double value) { return {300.0, 1.0, 1, {0.0}, {value}}; }

OpticalModel direct_model(double z = 0.0, double thickness = 0.1, double n = 1.5,
                          double tau = 0.9) {
  OpticalModel model;
  model.focal_surface = {1, 1.0, std::nullopt};
  // Exercise the positional aggregate initializer that predates opaque_rim.
  model.camera_window =
      Window{2, Window::Shape::flat, z, 1, 0.0, thickness, 1.0, 2.0, constant(n), constant(tau)};
  return model;
}

Obscurer screen(std::uint32_t id, double x, double z, double half_width = 0.002) {
  Obscurer obscurer;
  obscurer.id = id;
  obscurer.legs = Leg::after_primary;
  obscurer.kind = Obscurer::Kind::plate;
  obscurer.centre = {x, 0.0, z};
  obscurer.normal = {0.0, 0.0, 1.0};
  obscurer.u = {1.0, 0.0, 0.0};
  obscurer.v = {0.0, 1.0, 0.0};
  obscurer.half_width = half_width;
  obscurer.shape = Aperture::square;
  obscurer.bound_a = obscurer.centre;
  obscurer.bound_b = obscurer.centre;
  obscurer.bound_radius = half_width * std::sqrt(2.0);
  return obscurer;
}

double fresnel_transmission(double n1, double n2, double cos_i) {
  const double sin2_t = (n1 / n2) * (n1 / n2) * (1.0 - cos_i * cos_i);
  const double cos_t = std::sqrt(1.0 - sin2_t);
  const double rs = (n1 * cos_i - n2 * cos_t) / (n1 * cos_i + n2 * cos_t);
  const double rp = (n2 * cos_i - n1 * cos_t) / (n2 * cos_i + n1 * cos_t);
  return 1.0 - 0.5 * (rs * rs + rp * rp);
}

void flat_plate_shift_and_weight() {
  constexpr double theta = 0.3;
  constexpr double n = 1.5;
  constexpr double thickness = 0.1;
  constexpr double tau = 0.9;
  auto with_window = direct_model(0.0, thickness, n, tau);
  auto without_window = with_window;
  without_window.camera_window.reset();
  const Ray ray{.origin = {0.0, 0.0, -1.0}, .direction = {std::sin(theta), 0.0, std::cos(theta)}};
  const auto actual = trace_photon(with_window, ray, 400.0, 0.0, 1.0, 0, 1,
                                   {.apply_responses = true, .direct = true});
  const auto reference = trace_photon(without_window, ray, 400.0, 0.0, 1.0, 0, 1,
                                      {.apply_responses = true, .direct = true});
  CHECK(actual.status == Status::detected);
  const double perpendicular_shift =
      std::abs(actual.position.x - reference.position.x) * std::cos(theta);
  const double expected_shift =
      thickness * std::sin(theta) *
      (1.0 - std::cos(theta) / std::sqrt(n * n - std::sin(theta) * std::sin(theta)));
  CHECK_NEAR(perpendicular_shift, expected_shift, 1e-12);

  const auto normal = trace_photon(with_window, {{0, 0, -1}, {0, 0, 1}}, 400, 0, 1, 0, 1,
                                   {.apply_responses = true, .direct = true});
  const double t0 = (1.0 - std::pow((n - 1.0) / (n + 1.0), 2));
  CHECK_NEAR(normal.weight, t0 * t0 * tau, 1e-12);
  CHECK_NEAR(normal.time_ns - 2.0 / kSpeedOfLightMPerNs,
             (n - 1.0) * thickness / kSpeedOfLightMPerNs, 1e-12);

  const auto diagnostic =
      trace_photon(with_window, ray, 400, 0, 1, 0, 1,
                   {.apply_responses = false, .direct = true, .window_transmission = true});
  const auto geometry_only =
      trace_photon(with_window, ray, 400, 0, 1, 0, 1, {.apply_responses = false, .direct = true});
  CHECK(geometry_only.status == Status::detected);
  CHECK_NEAR(diagnostic.window_transmission, actual.weight, 1e-12);
  CHECK_NEAR(geometry_only.weight, 1.0, 1e-12);
  CHECK_NEAR(geometry_only.position.x, actual.position.x, 1e-12);
  CHECK_NEAR(geometry_only.time_ns, actual.time_ns, 1e-12);
  CHECK(std::isnan(geometry_only.window_transmission));
}

void fresnel_at_sixty_degrees_and_total_reflection() {
  constexpr double theta = 1.04719755119659774615;
  constexpr double n = 1.5;
  constexpr double tau = 0.9;
  auto model = direct_model(0, 0.1, n, tau);
  model.camera_window->aperture_radius = 10.0;
  model.camera_window->outer_radius = 11.0;
  const auto result = trace_photon(model, {{0, 0, -1}, {std::sin(theta), 0, std::cos(theta)}}, 400,
                                   0, 1, 0, 1, {.apply_responses = true, .direct = true});
  const double sin_t = std::sin(theta) / n;
  const double cos_t = std::sqrt(1.0 - sin_t * sin_t);
  const double t0 = fresnel_transmission(1.0, n, std::cos(theta));
  const double t1 = fresnel_transmission(n, 1.0, cos_t);
  CHECK(result.status == Status::detected);
  CHECK_NEAR(result.weight, t0 * t1 * std::pow(tau, 1.0 / cos_t), 1e-12);

  auto tir = direct_model(0, 0.1, 0.5, tau);
  tir.camera_window->aperture_radius = 10.0;
  tir.camera_window->outer_radius = 11.0;
  const auto lost = trace_photon(tir, {{0, 0, -1}, {std::sin(theta), 0, std::cos(theta)}}, 400, 0,
                                 1, 0, 1, {.apply_responses = true, .direct = true});
  CHECK(lost.status == Status::camera_window_total_reflection);
}

void negative_z_window_transport() {
  auto model = direct_model(1.2);
  model.focal_surface.plane_z = 1.0;
  model.camera_window->axis_direction = -1;
  const auto result = trace_photon(model, {{0, 0, 2}, {0, 0, -1}}, 400, 0, 1, 0, 1,
                                   {.apply_responses = true, .direct = true});
  CHECK(result.status == Status::detected);
  CHECK_NEAR(result.position.z, 1.0, 1e-12);
  CHECK(result.weight > 0.0 && result.weight < 1.0);
}

void obscurers_are_retested_on_each_side_of_the_window() {
  constexpr double theta = 0.6;
  constexpr double n = 1.5;
  const Ray ray{.origin = {0.0, 0.0, -1.0}, .direction = {std::sin(theta), 0.0, std::cos(theta)}};
  const double unbent_x = std::tan(theta) * 1.5;
  const double refracted_x =
      std::tan(theta) + std::tan(std::asin(std::sin(theta) / n)) * 0.1 + std::tan(theta) * 0.4;

  auto before = direct_model();
  before.obscurers = Obscurers({screen(3, std::tan(theta) * 0.5, -0.5)}, {});
  const auto blocked_before =
      trace_photon(before, ray, 400, 0, 1, 0, 1, {.apply_responses = true, .direct = true});
  CHECK(blocked_before.status == Status::blocked);
  CHECK(blocked_before.terminal_surface == 3);

  auto unbent_only = direct_model();
  unbent_only.obscurers = Obscurers({screen(4, unbent_x, 0.5)}, {});
  const auto clear_after_refraction =
      trace_photon(unbent_only, ray, 400, 0, 1, 0, 1, {.apply_responses = true, .direct = true});
  CHECK(clear_after_refraction.status == Status::detected);

  auto refracted_only = direct_model();
  refracted_only.obscurers = Obscurers({screen(5, refracted_x, 0.5)}, {});
  const auto blocked_after_refraction =
      trace_photon(refracted_only, ray, 400, 0, 1, 0, 1, {.apply_responses = true, .direct = true});
  CHECK(blocked_after_refraction.status == Status::blocked);
  CHECK(blocked_after_refraction.terminal_surface == 5);
}

void dispersive_window_uses_group_index_for_timing() {
  auto model = direct_model(0.0, 0.1, 1.5);
  model.camera_window->refractive_index = {300.0, 100.0, 3, {0.0}, {1.50, 1.48, 1.46}};
  const auto result = trace_photon(model, {{0.0, 0.0, -1.0}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0,
                                   1, {.apply_responses = true, .direct = true});
  const double group_index = 1.48 - 400.0 * (1.46 - 1.48) / 100.0;
  CHECK(result.status == Status::detected);
  CHECK(result.weight > 0.0 && result.weight < 1.0);
  CHECK_NEAR(result.time_ns, (2.0 + 0.1 * (group_index - 1.0)) / kSpeedOfLightMPerNs, 1e-12);
}

void rim_and_concentric_sphere() {
  auto flat = direct_model();
  const auto rim = trace_photon(flat, {{1.5, 0, -1}, {0, 0, 1}}, 400, 0, 1, 0, 1,
                                {.apply_responses = true, .direct = true});
  CHECK(rim.status == Status::blocked_camera_window);
  CHECK(rim.terminal_surface == flat.camera_window->id);
  // Enters inside the aperture (r = 0.99 m), leaves outside it (r = 1.01 m).
  const auto exit_rim =
      trace_photon(flat, {{0.99 - std::tan(0.3), 0, -1}, {std::sin(0.3), 0, std::cos(0.3)}}, 400, 0,
                   1, 0, 1, {.apply_responses = true, .direct = true});
  CHECK(exit_rim.status == Status::blocked_camera_window);
  CHECK(exit_rim.position.x > 1.0);
  flat.camera_window->opaque_rim = false;
  const auto transparent = trace_photon(flat, {{1.5, 0, -1}, {0, 0, 1}}, 400, 0, 1, 0, 1,
                                        {.apply_responses = true, .direct = true});
  CHECK(transparent.status == Status::detected);
  const auto transparent_exit =
      trace_photon(flat, {{0.99 - std::tan(0.3), 0, -1}, {std::sin(0.3), 0, std::cos(0.3)}}, 400, 0,
                   1, 0, 1, {.apply_responses = true, .direct = true});
  CHECK(transparent_exit.status == Status::detected);

  auto sphere = direct_model(-0.2, 0.1, 1.5);
  sphere.camera_window->shape = Window::Shape::sphere;
  sphere.camera_window->radius_of_curvature = 3.5;
  const auto blocked_sphere = trace_photon(sphere, {{1.5, 0, -1}, {0, 0, 1}}, 400, 0, 1, 0, 1,
                                           {.apply_responses = true, .direct = true});
  CHECK(blocked_sphere.status == Status::blocked_camera_window);
  sphere.camera_window->opaque_rim = false;
  const auto transparent_sphere = trace_photon(sphere, {{1.5, 0, -1}, {0, 0, 1}}, 400, 0, 1, 0, 1,
                                               {.apply_responses = true, .direct = true});
  CHECK(transparent_sphere.status == Status::detected);
  CHECK(transparent_sphere.weight > 0.0 && transparent_sphere.weight < 1.0);
  CHECK(std::abs(transparent_sphere.direction.x) > 0.0);
  const auto radial = trace_photon(sphere, {{0, 0, -1}, {0, 0, 1}}, 400, 0, 1, 0, 1,
                                   {.apply_responses = true, .direct = true});
  CHECK(radial.status == Status::detected);
  CHECK_NEAR(radial.position.x, 0.0, 1e-12);
  CHECK_NEAR(radial.position.y, 0.0, 1e-12);
  CHECK_NEAR(radial.direction.x, 0.0, 1e-12);
  CHECK_NEAR(radial.direction.z, 1.0, 1e-12);
}

// LST-like camera window: spherical outer surface (R = 3.5 m, 5 mm glass, n = 1.5, tau = 1),
// focal plane at z = 28 m, 20 mm flange between the window apex and the focal plane.
OpticalModel lst_like_model() {
  constexpr double radius = 3.5;
  constexpr double aperture = 1.17575;
  constexpr double focal_z = 28.0;
  constexpr double flange = 0.02;
  const double sag = radius - std::sqrt(radius * radius - aperture * aperture);
  auto model = direct_model(focal_z - flange - sag, 0.005, 1.5);
  model.focal_surface = {1, focal_z, std::nullopt};
  Window &window = *model.camera_window;
  window.shape = Window::Shape::sphere;
  window.radius_of_curvature = radius;
  window.aperture_radius = aperture;
  window.outer_radius = 1.2517;
  return model;
}

// A photon between the window and the focal plane is inside the outer sphere. Its first
// window root is behind it (the far side of the sphere), so it must not be refracted there.
void photon_behind_window_is_not_refracted() {
  const auto model = lst_like_model();
  const auto behind = trace_photon(model, {{0.1, 0.0, 27.95}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0,
                                   1, {.apply_responses = true, .direct = true});
  CHECK(behind.status == Status::detected);
  CHECK_NEAR(behind.position.z, 28.0, 1e-12);
  CHECK_NEAR(behind.position.x, 0.1, 1e-12);
  CHECK_NEAR(behind.weight, 1.0, 1e-12);

  // The same direction from in front of the window crosses it and loses transmission.
  const auto front = trace_photon(model, {{0.1, 0.0, 27.0}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0, 1,
                                  {.apply_responses = true, .direct = true});
  CHECK(front.status == Status::detected);
  CHECK(front.weight > 0.0 && front.weight < 1.0);
}

// Flat rim: the ring between aperture and outer radius is a transparent flat plate at the
// cap-edge height, so it keeps directions (parallel plate) and passes light unlike an opaque rim.
void flat_rim_is_a_transparent_plate() {
  auto model = lst_like_model();
  Window &window = *model.camera_window;
  window.opaque_rim = false;
  window.flat_rim = true;
  const auto options = TraceOptions{.apply_responses = true, .direct = true};
  // Normal incidence in the ring: undeflected; two Fresnel losses (n = 1.5: T = 0.96 each).
  const auto ring =
      trace_photon(model, {{1.2, 0.0, 27.0}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0, 1, options);
  CHECK(ring.status == Status::detected);
  CHECK_NEAR(ring.position.x, 1.2, 1e-12);
  // Fresnel x tau^(path / thickness) for the ring's axial thickness (5.31 mm).
  const double ring_thickness = flat_rim_inner_depth(window) - flat_rim_depth(window);
  CHECK_NEAR(ring_thickness, 0.005309, 2e-6);
  CHECK_NEAR(ring.weight, 0.96 * 0.96 * std::pow(0.9, ring_thickness / 0.005), 1e-9);
  // Oblique incidence: a parallel plate leaves the direction unchanged.
  const double s = std::sin(0.3), c = std::cos(0.3);
  const auto oblique = trace_photon(model, {{1.2 - 0.98 * std::tan(0.3), 0.0, 27.0}, {s, 0.0, c}},
                                    400.0, 0.0, 1.0, 0, 1, options);
  CHECK(oblique.status == Status::detected);
  CHECK_NEAR(oblique.direction.x, s, 1e-12);
  CHECK_NEAR(oblique.direction.z, c, 1e-12);
  // Cap: refracts through the sphere (a radial photon at r = 1.0 is bent).
  const auto cap =
      trace_photon(model, {{1.0, 0.0, 27.0}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0, 1, options);
  CHECK(cap.status == Status::detected);
  CHECK(std::abs(cap.direction.x) > 1e-4);
  // Outside the outer radius: air, no loss.
  const auto outside =
      trace_photon(model, {{1.3, 0.0, 27.0}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0, 1, options);
  CHECK_NEAR(outside.weight, 1.0, 1e-12);
  // The ring is at the cap-edge height: continuous with the cap there.
  const auto at_edge =
      trace_photon(model, {{1.17574, 0.0, 27.0}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0, 1, options);
  const auto past_edge =
      trace_photon(model, {{1.17576, 0.0, 27.0}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0, 1, options);
  CHECK(at_edge.status == Status::detected && past_edge.status == Status::detected);
  CHECK_NEAR(at_edge.weight, past_edge.weight, 5e-3);
  // A flat rim that the user also marks opaque is ignored by the tracer (transparent ring).
  window.opaque_rim = true;
  const auto still_open =
      trace_photon(model, {{1.2, 0.0, 27.0}, {0.0, 0.0, 1.0}}, 400.0, 0.0, 1.0, 0, 1, options);
  CHECK(still_open.status == Status::detected);
}

// The flat-rim window is transparent everywhere: no photon that enters the window is blocked,
// lost at the cap/ring seam or reported as missing the focal surface, except one that leaves
// through the glass edge at the outer radius (reported as blocked_camera_window).
void flat_rim_window_is_transparent_everywhere() {
  auto model = lst_like_model();
  model.camera_window->opaque_rim = false;
  model.camera_window->flat_rim = true;
  const double aperture = model.camera_window->aperture_radius;
  const double outer = model.camera_window->outer_radius;
  const auto options = TraceOptions{.apply_responses = true, .direct = true};
  // The flat ring's outer face is at z = 27.98 and the window starts below it.
  const auto trace_at = [&](double r, double theta) {
    const double s = std::sin(theta), c = std::cos(theta);
    const Ray ray{{r - 0.98 * std::tan(theta), 0.0, 27.0}, {s, 0.0, c}};
    return trace_photon(model, ray, 400.0, 0.0, 1.0, 0, 1, options);
  };
  // Whole window, both oblique directions and normal incidence, up to 3 mm inside the outer edge.
  for (double r = 0.0; r < outer - 0.003; r += 0.0025)
    for (const double theta : {-0.25, 0.0, 0.25}) {
      const auto result = trace_at(r, theta);
      CHECK(result.status == Status::detected);
      CHECK(result.weight > 0.5 && result.weight < 1.0);
    }
  // Dense scan across the seam between the cap and the ring: the inner faces meet there.
  for (double r = aperture - 0.004; r < aperture + 0.004; r += 1e-5)
    for (const double theta : {-0.3, -0.1, 0.1, 0.3}) {
      const auto result = trace_at(r, theta);
      CHECK(result.status == Status::detected);
    }
  // Entering just inside the outer radius and leaving through the glass edge is a window loss.
  const auto edge = trace_at(outer - 0.001, 0.3);
  CHECK(edge.status == Status::blocked_camera_window);
  CHECK(edge.terminal_surface == model.camera_window->id);
  // It ends on the cylindrical edge, not on the inner face beyond it.
  CHECK_NEAR(std::hypot(edge.position.x, edge.position.y), outer, 1e-9);
  CHECK(edge.position.z <
        model.camera_window->outer_apex_z + flat_rim_inner_depth(*model.camera_window));
  // Outside the outer radius there is no glass.
  const auto air = trace_at(outer + 0.05, 0.0);
  CHECK(air.status == Status::detected);
  CHECK_NEAR(air.weight, 1.0, 1e-12);
}

// Flat plate: a parallel plate keeps the direction and shifts the axial crossing of the
// focus by dz = t * (1 - cos(theta) / sqrt(n^2 - sin^2(theta))).
void flat_plate_focus_shift() {
  constexpr double n = 1.5;
  constexpr double thickness = 0.005;
  auto model = direct_model(0.0, thickness, n);
  model.camera_window->aperture_radius = 10.0;
  model.camera_window->outer_radius = 11.0;
  const auto shift_at = [&model](double theta) {
    const double s = std::sin(theta);
    const double c = std::cos(theta);
    const Ray ray{.origin = {-2.0 * std::tan(theta), 0.0, -1.0}, .direction = {s, 0.0, c}};
    const auto result =
        trace_photon(model, ray, 400.0, 0.0, 1.0, 0, 1, {.apply_responses = true, .direct = true});
    CHECK(result.status == Status::detected);
    // Without the plate the ray would reach x = 0 on the focal plane (z = 1 m).
    return -result.position.x / std::tan(theta);
  };
  for (const double theta : {0.05, 0.2, 0.35}) {
    const double s = std::sin(theta);
    const double c = std::cos(theta);
    CHECK_NEAR(shift_at(theta), thickness * (1.0 - c / std::sqrt(n * n - s * s)), 1e-12);
  }
  CHECK_NEAR(shift_at(1e-4), thickness * (1.0 - 1.0 / n), 1e-9);
}

// Rays aimed at the focal point through the LST-like shell. Reference arrival x on the focal
// plane (m) from an independent numpy vector ray trace (sphere intersections and vector Snell,
// written separately from this code, 2026-11-24).
void curved_shell_focus_shift_lst_geometry() {
  const auto model = lst_like_model();
  constexpr double reference[][2] = {
      {0.05, -0.07327860303215673e-3},
      {0.2, -0.30159248778743875e-3},
      {0.35, -0.5619972912839222e-3},
  };
  for (const auto &[theta, expected_x] : reference) {
    const Ray ray{.origin = {-std::tan(theta), 0.0, 27.0},
                  .direction = {std::sin(theta), 0.0, std::cos(theta)}};
    const auto result =
        trace_photon(model, ray, 400.0, 0.0, 1.0, 0, 1, {.apply_responses = true, .direct = true});
    CHECK(result.status == Status::detected);
    CHECK_NEAR(result.position.z, 28.0, 1e-12);
    CHECK_NEAR(result.position.x, expected_x, 1e-12);
  }

  // A ray aimed at the common centre of curvature meets both surfaces at normal incidence.
  const double sag = 3.5 - std::sqrt(3.5 * 3.5 - 1.17575 * 1.17575);
  const double centre_z = 28.0 - 0.02 - sag + 3.5;
  const Vec3 origin{0.5, 0.0, 27.0};
  const Vec3 toward{0.0 - origin.x, 0.0, centre_z - origin.z};
  const double length = std::sqrt(dot(toward, toward));
  const Vec3 direction{toward.x / length, 0.0, toward.z / length};
  const auto radial = trace_photon(model, {origin, direction}, 400.0, 0.0, 1.0, 0, 1,
                                   {.apply_responses = true, .direct = true});
  CHECK(radial.status == Status::detected);
  CHECK_NEAR(radial.direction.x, direction.x, 1e-12);
  CHECK_NEAR(radial.direction.z, direction.z, 1e-12);
  CHECK_NEAR(radial.weight, 0.9 * 0.96 * 0.96, 1e-12);
}

// The document with its sha256 entry set to the hash of its content (load_model checks it).
std::string signed_document(std::string text) {
  const std::string placeholder = "\"sha256\":\"ignored\"";
  const auto at = text.find(placeholder);
  if (at != std::string::npos)
    text.replace(at, placeholder.size(), "\"sha256\":\"" + model_hash(text) + "\"");
  return text;
}

void json_window_round_trip() {
  const std::string doc =
      R"({"schema":"obdeect.optical-model","schema_version":"0.1.0","sha256":"ignored","sampling":{"disk_radius_m":1.2,"disk_z_m":0,"start_z_m":2},
    "provenance":{},"notes":[],"optics":{"propagation_group_index":1.0,
    "primary":{"facets":[{"id":0,"centre_m":[0,0,0],"normal":[0,0,1],
    "tangent":[1,0,0],"shape":"circle","diameter_m":1,"radius_of_curvature_m":0}]},
    "secondary":null,"secondary_blocks_incoming":false,"focal_surface":{"id":1,"plane_z_m":1},
    "camera_window":{"id":2,"shape":"sphere","outer_apex_z_m":0,"axis_direction":"negative_z",
    "radius_of_curvature_m":3.5,"thickness_m":0.005,"aperture_radius_m":1.17575,
    "outer_radius_m":1.2517,"refractive_index":{"wavelength_min_nm":300,
    "wavelength_step_nm":1,"incidence_deg":[0],"values":[[1.49],[1.5]]},"internal_transmittance":{"wavelength_min_nm":300,"wavelength_step_nm":1,"incidence_deg":[0],"values":[[0.9],[0.9]]}},"obscurers":[]}})";
  const auto model = load_model(signed_document(doc));
  CHECK(model.camera_window.has_value());
  CHECK(model.camera_window->shape == Window::Shape::sphere);
  CHECK(model.camera_window->axis_direction == -1);
  CHECK(model.camera_window->opaque_rim);
  auto transparent_doc = doc;
  transparent_doc.insert(transparent_doc.find("\"outer_radius_m\""), "\"opaque_rim\":false,");
  CHECK(!load_model(signed_document(transparent_doc)).camera_window->opaque_rim);
  auto flat_rim_doc = doc;
  flat_rim_doc.insert(flat_rim_doc.find("\"outer_radius_m\""), "\"flat_rim\":true,");
  const auto flat_rim_window = load_model(signed_document(flat_rim_doc)).camera_window;
  CHECK(flat_rim_window->flat_rim && !flat_rim_window->opaque_rim);
  CHECK_NEAR(model.camera_window->radius_of_curvature, 3.5, 1e-15);
  const auto window_alignment_rejected = [](const std::string &changed) {
    try {
      (void)load_model(signed_document(changed));
    } catch (const ModelError &error) {
      return std::string_view(error.what()).find("camera window cannot be combined") !=
             std::string_view::npos;
    }
    return false;
  };
  const auto rejects_moved_surface = [&](std::string changed, std::string_view needle,
                                         std::string_view replacement) {
    const auto at = changed.find(needle);
    CHECK(at != std::string::npos);
    if (at == std::string::npos)
      return;
    changed.replace(at, needle.size(), replacement);
    CHECK(window_alignment_rejected(changed));
  };
  rejects_moved_surface(
      doc, R"("primary":{"facets")",
      R"("primary":{"alignment":{"translation_m":[0,0,30],"rotation_xyz_deg":[0,0,0]},"facets")");
  rejects_moved_surface(
      doc, R"("secondary":null)",
      R"("secondary":{"asphere_id":3,"asphere":{"vertex_z_m":0,"inner_radius_m":0,"outer_radius_m":1,"radial_scale_m":1,"coefficients_m":[0]},"alignment":{"translation_m":[0,0,-30],"rotation_xyz_deg":[0,0,0]}})");
  auto moved_segment = doc;
  const auto primary_value =
      moved_segment.find(R"("primary":{)") + std::string(R"("primary":)").size();
  const auto primary_end = moved_segment.find("},\n    \"secondary\"", primary_value);
  CHECK(primary_value != std::string::npos && primary_end != std::string::npos);
  if (primary_value != std::string::npos && primary_end != std::string::npos)
    moved_segment.replace(
        primary_value, primary_end - primary_value + 1,
        R"({"asphere_id":0,"asphere":{"vertex_z_m":0,"inner_radius_m":0,"outer_radius_m":1,"radial_scale_m":1,"coefficients_m":[0]},"segments":[{"id":3,"shape":"circle","centre_xy_m":[0,0],"diameter_m":1,"rotation_deg":0,"alignment":{"translation_m":[0,0,30],"rotation_xyz_deg":[0,0,0]}}]})");
  CHECK(window_alignment_rejected(moved_segment));
  rejects_moved_surface(
      doc, R"("focal_surface":{"id":1,"plane_z_m":1)",
      R"("focal_surface":{"id":1,"plane_z_m":1,"alignment":{"translation_m":[0,0,-1],"rotation_xyz_deg":[0,0,0]})");
  auto nominal_alignments = doc;
  const auto primary_at = nominal_alignments.find(R"("primary":{"facets")");
  const auto focal_at = nominal_alignments.find(R"("focal_surface":{"id":1,"plane_z_m":1})");
  CHECK(primary_at != std::string::npos && focal_at != std::string::npos);
  if (primary_at != std::string::npos && focal_at != std::string::npos) {
    nominal_alignments.insert(
        primary_at + std::string(R"("primary":{)").size(),
        R"("alignment":{"translation_m":[0,0,0],"rotation_xyz_deg":[0,0,0]},)");
    const auto focal_at_after =
        nominal_alignments.find(R"("focal_surface":{"id":1,"plane_z_m":1})");
    nominal_alignments.insert(
        focal_at_after + std::string(R"("focal_surface":{"id":1,"plane_z_m":1)").size(),
        R"(,"alignment":{"translation_m":[0,0,0],"rotation_xyz_deg":[0,0,0]})");
    CHECK(load_model(signed_document(nominal_alignments)).camera_window.has_value());
  }
  auto beyond_inner_surface = doc;
  const auto outer = beyond_inner_surface.find("\"outer_radius_m\":1.2517");
  CHECK(outer != std::string::npos);
  beyond_inner_surface.replace(outer, std::string("\"outer_radius_m\":1.2517").size(),
                               "\"outer_radius_m\":3.499");
  bool rejected = false;
  try {
    (void)load_model(signed_document(beyond_inner_surface));
  } catch (const ModelError &) {
    rejected = true;
  }
  CHECK(rejected);
  // The tracer reads the window tables at normal incidence only; an angular table is rejected.
  const auto angular_rejected = [&](std::string_view needle, std::string_view replacement) {
    auto changed = doc;
    const auto at = changed.find(needle);
    CHECK(at != std::string::npos);
    if (at == std::string::npos)
      return false;
    changed.replace(at, needle.size(), replacement);
    try {
      (void)load_model(signed_document(changed));
    } catch (const ModelError &error) {
      return std::string_view(error.what()).find("must not vary with incidence angle") !=
             std::string_view::npos;
    }
    return false;
  };
  CHECK(angular_rejected(R"("incidence_deg":[0],"values":[[1.49],[1.5]])",
                         R"("incidence_deg":[0,30],"values":[[1.49,1.49],[1.5,1.5]])"));
  CHECK(angular_rejected(R"("incidence_deg":[0],"values":[[0.9],[0.9]])",
                         R"("incidence_deg":[0,30],"values":[[0.9,0.9],[0.9,0.9]])"));
  auto without_window = doc;
  const auto first = without_window.find("\"camera_window\":{");
  const auto preceding_comma = without_window.rfind(',', first);
  const auto following_comma = without_window.find(",\"obscurers\":[]", first);
  CHECK(first != std::string::npos && preceding_comma != std::string::npos &&
        following_comma != std::string::npos);
  without_window.erase(preceding_comma, following_comma - preceding_comma);
  CHECK(load_model(signed_document(without_window)).camera_window == std::nullopt);
  CHECK(model_hash(doc) != model_hash(without_window));
}

} // namespace

int main() {
  // run_checks reports CHECK failures in the exit status (and catches an escaping exception).
  return run_checks([] {
    flat_plate_shift_and_weight();
    fresnel_at_sixty_degrees_and_total_reflection();
    negative_z_window_transport();
    obscurers_are_retested_on_each_side_of_the_window();
    dispersive_window_uses_group_index_for_timing();
    rim_and_concentric_sphere();
    photon_behind_window_is_not_refracted();
    flat_rim_is_a_transparent_plate();
    flat_rim_window_is_transparent_everywhere();
    flat_plate_focus_shift();
    curved_shell_focus_shift_lst_geometry();
    json_window_round_trip();
  });
}
