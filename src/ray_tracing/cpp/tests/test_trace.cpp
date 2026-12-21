// End-to-end transport through analytic telescopes.
#include "check.hpp"

#include "obdeect/ray_tracing/bunches.hpp"
#include "obdeect/ray_tracing/model_json.hpp"
#include "obdeect/ray_tracing/source.hpp"
#include "obdeect/ray_tracing/trace.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace obdeect::ray_tracing;

namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();

// One large spherical facet of focal length f; focal plane at z = f.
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

// An asphere as the optical model compiles it (prepare() is what model_json calls).
Asphere prepared(Asphere a) {
  a.prepare();
  return a;
}

// Paraboloid primary (f = 10, hole 1 m), flat secondary at z = 5 folding the
// focus to the vertex plane z = 0, where an asphere focal surface sits.
OpticalModel folded_paraboloid() {
  OpticalModel m;
  m.primary.asphere = prepared(Asphere{.id = 1,
                                       .vertex_z = 0.0,
                                       .inner_radius = 1.0,
                                       .outer_radius = 6.0,
                                       .scale = 1.0,
                                       .coefficients = {0.0, 1.0 / 40.0}});
  Mirror secondary;
  secondary.asphere = prepared(Asphere{.id = 2,
                                       .vertex_z = 5.0,
                                       .inner_radius = 0.0,
                                       .outer_radius = 3.0,
                                       .scale = 1.0,
                                       .coefficients = {0.0}});
  m.secondary = secondary;
  m.focal_surface = {3, 0.0,
                     prepared(Asphere{.id = 3,
                                      .vertex_z = 0.0,
                                      .inner_radius = 0.0,
                                      .outer_radius = 0.5,
                                      .scale = 1.0,
                                      .coefficients = {0.0}})};
  return m;
}

// Flat dual mirror: a flat primary annulus (1 to 6 m) at z = 0 facing up, a flat secondary disc
// (r <= 3 m) at z = 5 facing down, and a focal asphere far below (never reached).
OpticalModel flat_dual() {
  OpticalModel m;
  m.primary.asphere = prepared(Asphere{.id = 1,
                                       .vertex_z = 0.0,
                                       .inner_radius = 1.0,
                                       .outer_radius = 6.0,
                                       .scale = 1.0,
                                       .coefficients = {0.0}});
  Mirror secondary;
  secondary.asphere = prepared(Asphere{.id = 2,
                                       .vertex_z = 5.0,
                                       .inner_radius = 0.0,
                                       .outer_radius = 3.0,
                                       .scale = 1.0,
                                       .coefficients = {0.0}});
  m.secondary = secondary;
  m.focal_surface = {3, 0.0,
                     prepared(Asphere{.id = 3,
                                      .vertex_z = -1000.0,
                                      .inner_radius = 50.0,
                                      .outer_radius = 60.0,
                                      .scale = 1.0,
                                      .coefficients = {0.0}})};
  return m;
}

// Two facing flat discs of radius 10 m: the primary at z = 0 facing up, the secondary at z = height
// facing down (a facet secondary: the C++ core accepts it; the JSON model requires an asphere).
OpticalModel facing_flats(double height) {
  OpticalModel m;
  m.primary.facets.push_back({1,
                              {0, 0, 0},
                              {0, 0, 1},
                              {1, 0, 0},
                              {0, 1, 0},
                              {1, 0, 0},
                              {0, 1, 0},
                              10.0,
                              0.0,
                              Aperture::circle});
  m.primary.grid = FacetGrid(m.primary.facets);
  Mirror secondary;
  secondary.facets.push_back({2,
                              {0, 0, height},
                              {0, 0, 1},
                              {1, 0, 0},
                              {0, 1, 0},
                              {1, 0, 0},
                              {0, 1, 0},
                              10.0,
                              0.0,
                              Aperture::circle});
  secondary.grid = FacetGrid(secondary.facets);
  m.secondary = secondary;
  m.focal_surface = {3, 0.0,
                     Asphere{.id = 3,
                             .vertex_z = -1000.0,
                             .inner_radius = 50.0,
                             .outer_radius = 60.0,
                             .scale = 1.0,
                             .coefficients = {0.0}}};
  return m;
}

TraceResult shoot(const OpticalModel &m, Vec3 origin, Vec3 direction, std::uint64_t id = 0,
                  bool responses = true) {
  return trace_photon(m, {origin, normalized(direction)}, 400.0, 0.0, 1.0, id, 1,
                      {.apply_responses = responses});
}

void spherical_mirror() {
  const auto m = single_facet(10.0, 0.5);
  // Paraxial on-axis rays focus at the axis (spherical aberration ~ h^2/(4R)).
  const auto r = shoot(m, {0.05, 0.0, 30.0}, {0, 0, -1});
  CHECK(r.status == Status::detected);
  CHECK(std::abs(r.position.x) < 1e-5 && std::abs(r.position.y) < 1e-12);
  CHECK_NEAR(r.position.z, 10.0, 1e-12);
  CHECK(r.primary_surface == 1 && r.terminal_surface == 2);
  CHECK_NEAR(r.primary_incidence_deg, std::asin(0.05 / 20.0) * 57.29577951308232, 1e-9);
  CHECK(shoot(m, {2.0, 0.0, 30.0}, {0, 0, -1}).status == Status::missed_primary);
  // Off-axis plane wave: the image centroid moves by f tan(theta).
  const double theta = 0.01;
  double x = 0.0;
  int n = 0;
  for (std::uint64_t i = 0; i < 2000; ++i) {
    const auto u = uniform4(2, i, Stream::source);
    const Vec3 start{0.4 * (u[0] - 0.5) + 30 * std::tan(theta), 0.4 * (u[1] - 0.5), 30.0};
    const auto hit = shoot(m, start, {-std::sin(theta), 0.0, -std::cos(theta)});
    if (hit.status == Status::detected) {
      x += hit.position.x;
      ++n;
    }
  }
  CHECK(n > 1500);
  CHECK_NEAR(x / n, -10.0 * std::tan(theta), 2e-5);
}

void folded_dual_mirror() {
  auto m = folded_paraboloid();
  // A paraboloid images an on-axis plane wave perfectly.
  for (const double r0 : {1.5, 3.0, 5.5}) {
    const auto r = shoot(m, {r0, 0.3, 30.0}, {0, 0, -1});
    CHECK(r.status == Status::detected);
    CHECK(std::hypot(r.position.x, r.position.y) < 1e-9);
    CHECK_NEAR(r.position.z, 0.0, 1e-12);
    CHECK_NEAR(r.secondary_point.z, 5.0, 1e-12);
    CHECK(r.terminal_surface == 3);
    // A point on the paraboloid lies sag + f from the focus, and the flat
    // fold preserves that distance: 30 - sag down, then sag + 10.
    CHECK_NEAR(r.path_length_m, 40.0, 1e-9);
  }
  // Through the hole, outside the focal asphere's extent (r <= 0.5): nothing is met. Inside the
  // extent the focal asphere, on its receiving side (from above here), is hit directly.
  CHECK(shoot(m, {0.7, 0.0, 30.0}, {0, 0, -1}).status == Status::missed_primary);
  const auto direct_hit = shoot(m, {0.2, 0.0, 30.0}, {0, 0, -1});
  CHECK(direct_hit.status == Status::detected && direct_hit.terminal_surface == 3);
  CHECK_NEAR(direct_hit.position.z, 0.0, 1e-12);
  // The back of the secondary blocks light from the sky when required.
  m.secondary_blocks_incoming = true;
  const auto blocked = shoot(m, {2.0, 0.0, 30.0}, {0, 0, -1});
  CHECK(blocked.status == Status::blocked && blocked.terminal_surface == 2);
  CHECK(shoot(m, {4.0, 0.0, 30.0}, {0, 0, -1}).status == Status::detected);
  CHECK(shoot(m, {0.2, 0.0, 30.0}, {0.05, 0, -1}).status == Status::blocked);
}

void obscurer_legs() {
  auto m = single_facet(10.0, 0.5);
  Obscurer rod;
  rod.kind = Obscurer::Kind::cylinder;
  rod.id = 9;
  rod.a = {-1, 0.2, 5};
  rod.b = {1, 0.2, 5};
  rod.radius_a = 0.05;
  rod.bound_a = rod.a;
  rod.bound_b = rod.b;
  rod.bound_radius = rod.radius_a;
  rod.legs = Leg::incoming;
  m.obscurers = Obscurers({rod}, {});
  // On the way in the ray passes the rod at y = 0.2; after reflection it
  // passes near the axis at z = 5, well clear of the rod.
  auto r = shoot(m, {0.0, 0.2, 30.0}, {0, 0, -1});
  CHECK(r.status == Status::blocked && r.terminal_surface == 9);
  CHECK_NEAR(r.position.z, 5.05, 1e-12);
  CHECK(r.weight == 0.0);
  // A ray at y = -0.4 reflects towards the focus and crosses y = -0.2 at
  // z = 5: a rod there absorbs it only on the after-primary leg.
  rod.a = {-1, -0.2, 5};
  rod.b = {1, -0.2, 5};
  rod.bound_a = rod.a;
  rod.bound_b = rod.b;
  rod.legs = Leg::after_primary;
  m.obscurers = Obscurers({rod}, {});
  r = shoot(m, {0.0, -0.4, 30.0}, {0, 0, -1});
  CHECK(r.status == Status::blocked); // Reflected ray passes y = -0.2 at z = 5.
  rod.legs = Leg::incoming;
  m.obscurers = Obscurers({rod}, {});
  CHECK(shoot(m, {0.0, -0.4, 30.0}, {0, 0, -1}).status == Status::detected);
}

// Photons from inside the telescope (a flasher) go straight to the focal
// surface: no mirror and no telescope transmission, only the obscurers of
// the leg to the focal surface.
void direct_photons() {
  auto m = single_facet(10.0, 0.5);
  m.telescope_transmission = TelescopeTransmission{
      .on_axis = 0.5, .amplitude = 0.0, .angular_scale_rad = 1.0, .power = 2.0, .outer_power = 1.0};
  m.primary.reflectivity = Response{.wavelength_min_nm = 300.0,
                                    .wavelength_step_nm = 100.0,
                                    .wavelength_count = 3,
                                    .incidence_deg = {0.0},
                                    .values = {0.9, 0.8, 0.7}};
  const auto flash = [&m](double y) {
    return trace_photon(m, {{0.0, y, 0.5}, {0.0, 0.0, 1.0}}, 400.0, 1.0, 1.0, 0, 1,
                        {.direct = true});
  };
  auto r = flash(0.1);
  CHECK(r.status == Status::detected);
  CHECK_NEAR(r.position.z, 10.0, 1e-12);
  CHECK_NEAR(r.path_length_m, 9.5, 1e-12);
  CHECK_NEAR(r.weight, 1.0, 0.0);
  CHECK(r.primary_surface == kNoSurface);
  Obscurer rod;
  rod.kind = Obscurer::Kind::cylinder;
  rod.id = 9;
  rod.a = {-1, 0.1, 5};
  rod.b = {1, 0.1, 5};
  rod.radius_a = 0.05;
  rod.bound_a = rod.a;
  rod.bound_b = rod.b;
  rod.bound_radius = rod.radius_a;
  rod.legs = Leg::after_primary;
  m.obscurers = Obscurers({rod}, {});
  CHECK(flash(0.1).status == Status::blocked);
  CHECK(flash(0.3).status == Status::detected);
  rod.legs = Leg::incoming;
  m.obscurers = Obscurers({rod}, {});
  CHECK(flash(0.1).status == Status::detected);
  // Direct light moving up begins on the final leg, not below the whole telescope.
  const auto upward = [&m]() {
    return trace_photon(m, {{0.0, 0.1, 0.5}, {0.0, 0.0, 1.0}}, 400.0, 1.0, 1.0, 0, 1,
                        {.direct = true, .from_below = true});
  };
  CHECK(upward().status == Status::detected);
  rod.legs = Leg::after_primary;
  m.obscurers = Obscurers({rod}, {});
  CHECK(upward().status == Status::blocked);
  // Dual mirror: from between the mirrors down to the focal surface at z = 0.
  r = trace_photon(folded_paraboloid(), {{0.1, 0.0, 2.0}, {0.0, 0.0, -1.0}}, 400.0, 0.0, 1.0, 0, 1,
                   {.direct = true});
  CHECK(r.status == Status::detected && r.terminal_surface == 3);
  CHECK_NEAR(r.position.z, 0.0, 1e-9);
}

// Upward photons from z = 0.5 (above the dish vertex, below the focal plane at z = 10) across a
// rod at z = 5, one leg at a time. The leg rules decide the outcome, for every combination of the
// direct and from_below flags:
//  - direct light (a flasher inside the telescope) starts on the final leg (after_primary of a
//    single mirror), so only an after_primary obscurer blocks it, and from_below has no effect;
//  - sky light from below (not direct, from_below) meets the obscurers of every leg, and the
//    rod, nearer than the focal plane, always blocks it;
//  - without the rod, an upward ray that reaches the focal plane from below is direct_focal
//    (a loss), with or without the flag.
void from_below_direct_matrix() {
  const auto base = single_facet(10.0, 0.5);
  const Vec3 origin{0.0, 0.2, 0.5};
  const Vec3 up{0.0, 0.0, 1.0};
  // Start point and rod: a photon at y = 0.2 meets the rod's lower surface at z = 4.95.
  constexpr double rod_bottom_z = 4.95;
  constexpr std::uint32_t rod_id = 9;
  const auto with_rod = [&base](std::optional<Leg> leg) {
    OpticalModel m = base;
    if (leg) {
      Obscurer rod;
      rod.kind = Obscurer::Kind::cylinder;
      rod.id = rod_id;
      rod.a = {-1, 0.2, 5};
      rod.b = {1, 0.2, 5};
      rod.radius_a = 0.05;
      rod.bound_a = rod.a;
      rod.bound_b = rod.b;
      rod.bound_radius = rod.radius_a;
      rod.legs = *leg;
      m.obscurers = Obscurers({rod}, {});
    }
    return m;
  };
  const auto trace = [&](const OpticalModel &m, bool direct, bool from_below) {
    return trace_photon(m, {origin, up}, 400.0, 0.0, 1.0, 0, 1,
                        {.direct = direct, .from_below = from_below});
  };

  // Without an obscurer: direct light reaches the focal plane (no mirror); sky light from below
  // reaches it from below, a loss, with or without the flag.
  const auto free = with_rod(std::nullopt);
  auto r = trace(free, true, true);
  CHECK(r.status == Status::detected && r.terminal_surface == 2);
  CHECK_NEAR(r.position.z, 10.0, 1e-12);
  CHECK(r.primary_surface == kNoSurface);
  CHECK(trace(free, true, false).status == Status::detected);
  for (const bool from_below : {false, true}) {
    r = trace(free, false, from_below);
    CHECK(r.status == Status::direct_focal && r.terminal_surface == 2);
    CHECK(r.weight == 0.0);
  }

  for (const Leg leg : {Leg::incoming, Leg::after_primary, Leg::after_secondary}) {
    const auto m = with_rod(leg);
    const bool on_final = leg == Leg::after_primary;
    // Direct light, with or without the from_below flag.
    for (const bool from_below : {false, true}) {
      r = trace(m, true, from_below);
      if (on_final) {
        CHECK(r.status == Status::blocked && r.terminal_surface == rod_id);
        CHECK_NEAR(r.position.z, rod_bottom_z, 1e-9);
        CHECK(r.weight == 0.0);
      } else {
        CHECK(r.status == Status::detected && r.terminal_surface == 2);
        CHECK_NEAR(r.position.z, 10.0, 1e-12);
      }
    }
    // Sky light from below: the rod blocks it on every leg.
    r = trace(m, false, true);
    CHECK(r.status == Status::blocked && r.terminal_surface == rod_id);
    CHECK_NEAR(r.position.z, rod_bottom_z, 1e-9);
    // Upward ray without the flag: only the incoming leg is tested, so the rod blocks it there;
    // on any other leg the ray reaches the focal plane from below.
    r = trace(m, false, false);
    if (leg == Leg::incoming) {
      CHECK(r.status == Status::blocked && r.terminal_surface == rod_id);
      CHECK_NEAR(r.position.z, rod_bottom_z, 1e-9);
    } else {
      CHECK(r.status == Status::direct_focal && r.terminal_surface == 2);
    }
  }
}

// Without loss classification a photon that misses the primary is reported as
// missed_primary, also where it would be blocked on the incoming leg first.
// Every other photon, and every detected one, is the same with either setting.
void classify_losses_option() {
  auto m = single_facet(10.0, 0.5);
  Obscurer rod;
  rod.kind = Obscurer::Kind::cylinder;
  rod.id = 9;
  rod.a = {-1, 0.2, 5};
  rod.b = {1, 0.2, 5};
  rod.radius_a = 0.05;
  rod.bound_a = rod.a;
  rod.bound_b = rod.b;
  rod.bound_radius = rod.radius_a;
  rod.legs = Leg::incoming;
  m.obscurers = Obscurers({rod}, {});

  const auto same_double = [](double a, double b) {
    return a == b || (std::isnan(a) && std::isnan(b));
  };
  const auto same_vec = [&](const Vec3 &a, const Vec3 &b) {
    return same_double(a.x, b.x) && same_double(a.y, b.y) && same_double(a.z, b.z);
  };
  const auto same = [&](const TraceResult &a, const TraceResult &b) {
    return a.status == b.status && a.terminal_surface == b.terminal_surface &&
           a.primary_surface == b.primary_surface && a.secondary_surface == b.secondary_surface &&
           same_vec(a.position, b.position) && same_vec(a.direction, b.direction) &&
           same_vec(a.primary_point, b.primary_point) &&
           same_vec(a.secondary_point, b.secondary_point) &&
           same_double(a.path_length_m, b.path_length_m) && same_double(a.time_ns, b.time_ns) &&
           same_double(a.weight, b.weight) &&
           same_double(a.primary_incidence_deg, b.primary_incidence_deg) &&
           same_double(a.secondary_incidence_deg, b.secondary_incidence_deg) &&
           same_double(a.focal_incidence_deg, b.focal_incidence_deg);
  };

  // Photons across the dish and the rod (|x| < 1 is the rod, |x| > 0.5 misses the dish).
  std::vector<Ray> rays;
  for (int ix = 0; ix <= 48; ++ix)
    for (int iy = 0; iy <= 8; ++iy)
      for (const double tilt : {0.0, 0.03})
        rays.push_back(
            {{-1.2 + 0.05 * ix, -0.4 + 0.1 * iy, 30.0}, normalized(Vec3{tilt, 0.0, -1.0})});
  std::size_t detected = 0, differing = 0, all_differ_as_expected = 0;
  std::vector<Status> fast_status(rays.size());
  for (std::size_t i = 0; i < rays.size(); ++i) {
    const auto full = trace_photon(m, rays[i], 400.0, 0.0, 1.0, i, 1, {.apply_responses = false});
    const auto fast = trace_photon(m, rays[i], 400.0, 0.0, 1.0, i, 1,
                                   {.apply_responses = false, .classify_losses = false});
    fast_status[i] = fast.status;
    if (full.status == fast.status) {
      CHECK(same(full, fast));
    } else {
      ++differing;
      if (full.status == Status::blocked && fast.status == Status::missed_primary)
        ++all_differ_as_expected;
    }
    detected += full.status == Status::detected;
  }
  CHECK(differing > 0 && detected > 0 && rays.size() == 2 * 49 * 9);
  CHECK(all_differ_as_expected == differing);

  // The block tracer passes the option on, with one and with a pool.
  const std::size_t n = rays.size();
  std::vector<double> position(3 * n), direction(3 * n), wavelength(n, 400.0), time(n, 0.0),
      weight(n, 1.0);
  std::vector<std::uint64_t> id(n);
  for (std::size_t i = 0; i < n; ++i) {
    id[i] = i;
    position[3 * i] = rays[i].origin.x;
    position[3 * i + 1] = rays[i].origin.y;
    position[3 * i + 2] = rays[i].origin.z;
    direction[3 * i] = rays[i].direction.x;
    direction[3 * i + 1] = rays[i].direction.y;
    direction[3 * i + 2] = rays[i].direction.z;
  }
  const PhotonBlock in{.position = position.data(),
                       .direction = direction.data(),
                       .wavelength_nm = wavelength.data(),
                       .time_ns = time.data(),
                       .weight = weight.data(),
                       .photon_id = id.data(),
                       .size = n};
  std::vector<std::uint8_t> status(n);
  ResultBlock out{};
  out.status = status.data();
  const auto check_statuses = [&] {
    for (std::size_t i = 0; i < n; ++i)
      CHECK(status[i] == static_cast<std::uint8_t>(fast_status[i]));
  };
  CHECK(trace_block(m, in, out, 1, false, 2, false, false, false) == n);
  check_statuses();
  ThreadPool pool(2);
  CHECK(trace_block(m, in, out, 1, false, pool, false, false, false) == n);
  check_statuses();
}

void responses_and_timing() {
  auto m = single_facet(10.0, 0.5);
  m.primary.reflectivity = Response{.wavelength_min_nm = 300.0,
                                    .wavelength_step_nm = 100.0,
                                    .wavelength_count = 3,
                                    .incidence_deg = {0.0},
                                    .values = {0.9, 0.8, 0.7}};
  m.telescope_transmission = TelescopeTransmission{
      .on_axis = 0.5, .amplitude = 0.0, .angular_scale_rad = 1.0, .power = 2.0, .outer_power = 1.0};
  m.propagation_group_index = 1.0003;
  const auto r = shoot(m, {0.1, 0.0, 30.0}, {0, 0, -1});
  CHECK_NEAR(r.weight, 0.5 * 0.8, 1e-12); // 400 nm on the 300/400/500 nm grid.
  CHECK_NEAR(r.time_ns, r.path_length_m * 1.0003 / kSpeedOfLightMPerNs, 1e-9);
  CHECK_NEAR(shoot(m, {0.1, 0.0, 30.0}, {0, 0, -1}, 0, false).weight, 1.0, 0.0);
  CHECK(trace_photon(m, {{0, 0, 30}, {0, 0, -1}}, 0.0, 0.0, 1.0, 0, 1).status ==
        Status::invalid_input);
  CHECK(trace_photon(m, {{0, 0, 30}, {0, 0, -1}}, kInfinity, 0.0, 1.0, 0, 1).status ==
        Status::invalid_input);
  CHECK(trace_photon(m, {{0, 0, 30}, {0, 0, -1}}, 400.0, 0.0, kInfinity, 0, 1).status ==
        Status::invalid_input);
  CHECK(trace_photon(m, {{0, 0, 30}, {0, 0, -1.1}}, 400.0, 0.0, 1.0, 0, 1).status ==
        Status::invalid_input);
}

// The camera transmission multiplies the weight of every photon whose responses are applied,
// direct photons included; without responses it does not act. It is independent of the telescope
// transmission, which direct photons do not see.
void camera_transmission_factor() {
  auto m = single_facet(10.0, 0.5);
  m.camera_transmission = 0.8;
  CHECK_NEAR(shoot(m, {0.1, 0.0, 30.0}, {0, 0, -1}).weight, 0.8, 1e-12);
  CHECK_NEAR(shoot(m, {0.1, 0.0, 30.0}, {0, 0, -1}, 0, false).weight, 1.0, 0.0);
  m.telescope_transmission = TelescopeTransmission{
      .on_axis = 0.5, .amplitude = 0.0, .angular_scale_rad = 1.0, .power = 2.0, .outer_power = 1.0};
  CHECK_NEAR(shoot(m, {0.1, 0.0, 30.0}, {0, 0, -1}).weight, 0.4, 1e-12);
  const auto flash =
      trace_photon(m, {{0.0, 0.1, 0.5}, {0.0, 0.0, 1.0}}, 400.0, 1.0, 1.0, 0, 1, {.direct = true});
  CHECK(flash.status == Status::detected);
  CHECK_NEAR(flash.weight, 0.8, 1e-12);
}

// RMS deviation of reflected rays from a flat mirror per axis equals sigma.
void per_element_optics() {
  OpticalModel m = single_facet(10.0, 1.0);
  m.primary.scatter =
      Scatter{.sigma1_rad = 0.0, .fraction2 = 0.0, .sigma2_rad = 0.0, .surface_slopes = false};
  m.primary.reflectivity = Response{.wavelength_min_nm = 300.0,
                                    .wavelength_step_nm = 100.0,
                                    .wavelength_count = 1,
                                    .incidence_deg = {0.0},
                                    .values = {0.9}};
  m.primary.facets[0].optics.scatter =
      Scatter{.sigma1_rad = 0.002, .fraction2 = 0.0, .sigma2_rad = 0.0, .surface_slopes = false};
  m.primary.facets[0].optics.reflectivity = Response{.wavelength_min_nm = 300.0,
                                                     .wavelength_step_nm = 100.0,
                                                     .wavelength_count = 1,
                                                     .incidence_deg = {0.0},
                                                     .values = {0.4}};
  bool failed = false;
  const auto hit = detail::intersect_mirror(
      m.primary, Ray{.origin = {0, 0, 10}, .direction = {0, 0, -1}}, failed);
  CHECK(hit.has_value() && !failed);
  if (!hit)
    return;
  const auto reflected = detail::reflect_at(m.primary, *hit, {0, 0, -1}, 42, RandomKey{1, 2, 3},
                                            Stream::primary_scatter);
  m.primary.scatter = m.primary.facets[0].optics.scatter;
  m.primary.facets[0].optics.scatter.reset();
  const auto inherited = detail::reflect_at(m.primary, *hit, {0, 0, -1}, 42, RandomKey{1, 2, 3},
                                            Stream::primary_scatter);
  CHECK(reflected.x == inherited.x && reflected.y == inherited.y && reflected.z == inherited.z);
  CHECK(detail::mirror_response(m.primary, *hit, 400.0, 0.0) == 0.4);
  Mirror segmented;
  segmented.asphere = prepared(Asphere{.id = 3,
                                       .vertex_z = 0.0,
                                       .inner_radius = 0.0,
                                       .outer_radius = 5.0,
                                       .scale = 1.0,
                                       .coefficients = {0.0}});
  Segment sector;
  sector.shape = Segment::Shape::annular_sector;
  sector.inner_radius = 1.0;
  sector.outer_radius = 3.0;
  sector.start = 0.0;
  sector.span = obdeect::stream::pi;
  const Vec3 sector_pivot = sector.alignment_pivot(*segmented.asphere);
  CHECK_NEAR(sector_pivot.x, 0.0, 1e-14);
  CHECK_NEAR(sector_pivot.y, 2.0, 1e-14);
  for (int i = 0; i < 2; ++i) {
    Segment segment;
    segment.id = static_cast<std::uint32_t>(10 - i);
    segment.shape = Segment::Shape::circle;
    segment.centre_x = i == 0 ? -1.0 : 1.0;
    segment.half_width = 0.5;
    if (i == 0)
      segment.figure_error_m[0] = 1e-6;
    segment.optics.reflectivity = Response{.wavelength_min_nm = 300.0,
                                           .wavelength_step_nm = 100.0,
                                           .wavelength_count = 1,
                                           .incidence_deg = {0.0},
                                           .values = {0.2 + 0.5 * i}};
    segmented.segments.push_back(segment);
    segmented.segment_frames.push_back(segment.tangent_frame(*segmented.asphere));
  }
  segmented.segment_grid =
      SegmentGrid(segmented.segments, segmented.segment_frames, *segmented.asphere);
  for (int i = 0; i < 2; ++i) {
    const auto segment_hit = detail::intersect_mirror(
        segmented, Ray{.origin = {i == 0 ? -1.0 : 1.0, 0.0, 5.0}, .direction = {0, 0, -1}}, failed);
    CHECK(segment_hit.has_value() && !failed);
    if (segment_hit) {
      CHECK_NEAR(detail::mirror_response(segmented, *segment_hit, 400.0, 0.0), 0.2 + 0.5 * i,
                 1e-14);
      CHECK_NEAR(segment_hit->hit.point.z, i == 0 ? -std::sqrt(3.0) * 1e-6 : 0.0, 1e-12);
    }
  }
  segmented.segments[0].alignment.enabled = true;
  segmented.segments[0].alignment.translation = {0.0, 0.0, 0.1};
  segmented.segment_grid =
      SegmentGrid(segmented.segments, segmented.segment_frames, *segmented.asphere);
  for (int i = 0; i < 2; ++i) {
    const auto segment_hit = detail::intersect_mirror(
        segmented, Ray{.origin = {i == 0 ? -1.0 : 1.0, 0.0, 5.0}, .direction = {0, 0, -1}}, failed);
    CHECK(segment_hit.has_value() && !failed);
    if (segment_hit) {
      CHECK_NEAR(detail::mirror_response(segmented, *segment_hit, 400.0, 0.0), 0.2 + 0.5 * i,
                 1e-14);
      CHECK_NEAR(segment_hit->hit.point.z, i == 0 ? 0.1 - std::sqrt(3.0) * 1e-6 : 0.0, 1e-12);
    }
  }
}

void scatter_widths() {
  for (const bool slopes : {false, true}) {
    OpticalModel m;
    if (slopes) {
      m.primary.asphere = Asphere{.id = 1,
                                  .vertex_z = 0.0,
                                  .inner_radius = 0.0,
                                  .outer_radius = 10.0,
                                  .scale = 1.0,
                                  .coefficients = {0.0}};
    } else {
      m.primary.facets.push_back({1,
                                  {0, 0, 0},
                                  {0, 0, 1},
                                  {1, 0, 0},
                                  {0, 1, 0},
                                  {1, 0, 0},
                                  {0, 1, 0},
                                  10.0,
                                  0.0,
                                  Aperture::circle});
      m.primary.grid = FacetGrid(m.primary.facets);
    }
    m.primary.scatter =
        Scatter{.sigma1_rad = 0.002, .fraction2 = 0.0, .sigma2_rad = 0.0, .surface_slopes = slopes};
    m.focal_surface = {2, 10.0, std::nullopt};
    double sxx = 0.0;
    const int n = 50000;
    for (int i = 0; i < n; ++i) {
      const auto r = shoot(m, {0.0, 0.0, 30.0}, {0, 0, -1}, static_cast<std::uint64_t>(i));
      sxx += (r.direction.x / r.direction.z) * (r.direction.x / r.direction.z);
    }
    CHECK_NEAR(std::sqrt(sxx / n), 0.002, 0.00004);
  }
}

// Shape of the scatter: the angle r between the reflected and the specular ray of a flat
// mirror is Rayleigh distributed for a Gaussian scatter (sigma per axis): P(r <= x) =
// 1 - exp(-x^2 / (2 sigma^2)). A double Gaussian with mixture fraction f (second width s2) has
// the CDF (1 - f) R(sigma1) + f R(s2). Kolmogorov-Smirnov test at p = 1e-4: the critical value
// is sqrt(-ln(p / 2) / 2) / sqrt(n) = 2.2252 / sqrt(n).
constexpr double kolmogorov_limit_1e4 = 2.2252;

template <class Cdf> double ks_statistic(std::vector<double> x, Cdf cdf) {
  std::sort(x.begin(), x.end());
  const double n = static_cast<double>(x.size());
  double d = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    const double f = cdf(x[i]);
    d = std::max({d, (static_cast<double>(i) + 1.0) / n - f, f - static_cast<double>(i) / n});
  }
  return d;
}

double rayleigh_cdf(double x, double sigma) {
  return 1.0 - std::exp(-x * x / (2.0 * sigma * sigma));
}

// Angles between the reflected rays and the specular ray (up, +z) of a flat mirror.
std::vector<double> scatter_angles(const Scatter &scatter, int n) {
  OpticalModel m;
  m.primary.facets.push_back({1,
                              {0, 0, 0},
                              {0, 0, 1},
                              {1, 0, 0},
                              {0, 1, 0},
                              {1, 0, 0},
                              {0, 1, 0},
                              10.0,
                              0.0,
                              Aperture::circle});
  m.primary.grid = FacetGrid(m.primary.facets);
  m.primary.scatter = scatter;
  m.focal_surface = {2, 10.0, std::nullopt};
  std::vector<double> angles;
  angles.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const auto r = shoot(m, {0.0, 0.0, 30.0}, {0, 0, -1}, static_cast<std::uint64_t>(i));
    if (r.status != Status::detected)
      return {};
    angles.push_back(std::atan2(std::hypot(r.direction.x, r.direction.y), std::abs(r.direction.z)));
  }
  return angles;
}

void scatter_shape() {
  constexpr int n = 100000;
  constexpr double sigma = 0.002;
  const double critical = kolmogorov_limit_1e4 / std::sqrt(static_cast<double>(n));
  const auto single = scatter_angles(
      Scatter{.sigma1_rad = sigma, .fraction2 = 0.0, .sigma2_rad = 0.0, .surface_slopes = false},
      n);
  CHECK(single.size() == static_cast<std::size_t>(n));
  const auto gaussian_cdf = [&](double x) { return rayleigh_cdf(x, sigma); };
  CHECK(ks_statistic(single, gaussian_cdf) < critical);

  // Double Gaussian: a fraction 0.3 of the reflections uses the wider width.
  constexpr double sigma1 = 0.001, fraction2 = 0.3, sigma2 = 0.004;
  const auto mixture = scatter_angles(Scatter{.sigma1_rad = sigma1,
                                              .fraction2 = fraction2,
                                              .sigma2_rad = sigma2,
                                              .surface_slopes = false},
                                      n);
  CHECK(mixture.size() == static_cast<std::size_t>(n));
  const auto mixture_cdf = [&](double x) {
    return (1.0 - fraction2) * rayleigh_cdf(x, sigma1) + fraction2 * rayleigh_cdf(x, sigma2);
  };
  CHECK(ks_statistic(mixture, mixture_cdf) < critical);
  // The test has power: the narrow Gaussian alone, or another fraction, is rejected.
  CHECK(ks_statistic(mixture, [&](double x) { return rayleigh_cdf(x, sigma1); }) > 2.0 * critical);
  const auto wrong_fraction_cdf = [&](double x) {
    return 0.5 * rayleigh_cdf(x, sigma1) + 0.5 * rayleigh_cdf(x, sigma2);
  };
  CHECK(ks_statistic(mixture, wrong_fraction_cdf) > 2.0 * critical);
}

// On a strongly curved facet the tangent at the vertex is far from perpendicular to
// the normal at the hit point (here 24 deg); the two scatter rotations must still be
// about orthonormal axes. The rotation about the in-plane axis moves the ray by
// sigma sin(angle to that axis) = sigma cos(incidence), so the mean squared
// deviation is sigma^2 (1 + cos^2(incidence)).
void scatter_on_curved_facet() {
  const double radius = 0.5, x = 0.2, sigma = 0.002;
  Mirror mirror;
  mirror.facets.push_back({1,
                           {0, 0, 0},
                           {0, 0, 1},
                           {1, 0, 0},
                           {0, 1, 0},
                           {1, 0, 0},
                           {0, 1, 0},
                           0.3,
                           radius,
                           Aperture::circle});
  mirror.scatter =
      Scatter{.sigma1_rad = sigma, .fraction2 = 0.0, .sigma2_rad = 0.0, .surface_slopes = false};
  const Vec3 point{x, 0.0, radius - std::sqrt(radius * radius - x * x)};
  detail::MirrorHit hit;
  hit.hit = {1.0, point, (Vec3{0.0, 0.0, radius} - point) * (1.0 / radius), 0};
  hit.facet_index = 0; // The mirror has a single facet.
  const Vec3 direction{0.0, 0.0, -1.0};
  const Vec3 specular = reflect(direction, hit.hit.normal);
  const int n = 100000;
  double sum = 0.0;
  for (int i = 0; i < n; ++i) {
    const Vec3 d = detail::reflect_at(mirror, hit, direction, static_cast<std::uint64_t>(i), 1,
                                      Stream::primary_scatter) -
                   specular;
    sum += dot(d, d);
  }
  const double expected =
      sigma * sigma * (1.0 + dot(direction, hit.hit.normal) * dot(direction, hit.hit.normal));
  CHECK_NEAR(sum / n, expected, 0.01 * expected);
}

// The sub-photon index selects other scatter draws; 0 is the default.
void sub_photon_index() {
  for (const bool dual : {false, true}) {
    auto m = dual ? folded_paraboloid() : single_facet(10.0, 0.5);
    m.primary.scatter =
        Scatter{.sigma1_rad = 0.002, .fraction2 = 0.0, .sigma2_rad = 0.0, .surface_slopes = dual};
    if (dual)
      m.secondary->scatter =
          Scatter{.sigma1_rad = 0.002, .fraction2 = 0.0, .sigma2_rad = 0.0, .surface_slopes = true};
    const Ray ray{.origin = {dual ? 3.0 : 0.05, 0.1, 30.0}, .direction = {0, 0, -1}};
    int differ = 0;
    for (std::uint64_t id = 0; id < 100; ++id) {
      const auto a = trace_photon(m, ray, 400.0, 0.0, 1.0, id, 7);
      const auto b = trace_photon(m, ray, 400.0, 0.0, 1.0, id, 7);
      const auto c = trace_photon(m, ray, 400.0, 0.0, 1.0, id, 7, {.sub_photon = 1});
      CHECK(a.status == Status::detected && c.status == Status::detected);
      CHECK(std::memcmp(&a.position, &b.position, sizeof(Vec3)) == 0);
      CHECK(std::memcmp(&a.direction, &b.direction, sizeof(Vec3)) == 0);
      if (std::memcmp(&a.position, &c.position, sizeof(Vec3)) != 0)
        ++differ;
    }
    CHECK(differ == 100);
  }
}

void block_invariance() {
  auto m = single_facet(10.0, 0.5);
  m.primary.scatter =
      Scatter{.sigma1_rad = 0.001, .fraction2 = 0.3, .sigma2_rad = 0.004, .surface_slopes = false};
  const std::size_t n = 50000;
  std::vector<double> position(3 * n), direction(3 * n), wavelength(n, 400.0), time(n, 0.0),
      weight(n, 1.0);
  std::vector<std::uint64_t> id(n);
  const PointSource star{.towards_source = {0, 0, 1},
                         .distance_m = kInfinity,
                         .disk_radius_m = 0.6,
                         .disk_z_m = 0.0,
                         .start_z_m = 30.0,
                         .wavelength_nm = 400.0};
  for (std::size_t i = 0; i < n; ++i) {
    id[i] = 1000 + i;
    const auto p = sample_source(star, id[i], 4);
    position[3 * i] = p.ray.origin.x;
    position[3 * i + 1] = p.ray.origin.y;
    position[3 * i + 2] = p.ray.origin.z;
    direction[3 * i] = p.ray.direction.x;
    direction[3 * i + 1] = p.ray.direction.y;
    direction[3 * i + 2] = p.ray.direction.z;
  }
  struct Out {
    std::vector<std::uint8_t> status;
    std::vector<std::uint32_t> terminal, m1, m2;
    std::vector<double> pos, dir, path, t, w, p1, p2, a1, a2, af;
    explicit Out(std::size_t k)
        : status(k), terminal(k), m1(k), m2(k), pos(3 * k), dir(3 * k), path(k), t(k), w(k),
          p1(3 * k), p2(3 * k), a1(k), a2(k), af(k) {}
    ResultBlock block() {
      return {status.data(), terminal.data(), m1.data(), m2.data(), pos.data(),
              dir.data(),    path.data(),     t.data(),  w.data(),  p1.data(),
              p2.data(),     a1.data(),       a2.data(), af.data()};
    }
  };
  const PhotonBlock in{.position = position.data(),
                       .direction = direction.data(),
                       .wavelength_nm = wavelength.data(),
                       .time_ns = time.data(),
                       .weight = weight.data(),
                       .photon_id = id.data(),
                       .size = n};
  Out one(n);
  trace_block(m, in, one.block(), 4, true, 1);
  // Threads take chunks dynamically; every field must still agree bit for bit.
  for (const unsigned threads : {3U, 4U, 8U}) {
    Out many(n);
    trace_block(m, in, many.block(), 4, true, threads);
    const auto same_bits = [](const auto &x, const auto &y) {
      return x.size() == y.size() &&
             std::memcmp(x.data(), y.data(), x.size() * sizeof(x[0])) == 0; // NaN-safe.
    };
    CHECK(same_bits(one.status, many.status) && same_bits(one.terminal, many.terminal) &&
          same_bits(one.m1, many.m1) && same_bits(one.m2, many.m2) &&
          same_bits(one.pos, many.pos) && same_bits(one.dir, many.dir) &&
          same_bits(one.path, many.path) && same_bits(one.t, many.t) && same_bits(one.w, many.w) &&
          same_bits(one.p1, many.p1) && same_bits(one.p2, many.p2) && same_bits(one.a1, many.a1) &&
          same_bits(one.a2, many.a2) && same_bits(one.af, many.af));
    // The persistent pool gives the same bits as the threads.
    ThreadPool pool(threads);
    Out pooled(n);
    trace_block(m, in, pooled.block(), 4, true, pool);
    CHECK(same_bits(one.status, pooled.status) && same_bits(one.terminal, pooled.terminal) &&
          same_bits(one.m1, pooled.m1) && same_bits(one.m2, pooled.m2) &&
          same_bits(one.pos, pooled.pos) && same_bits(one.dir, pooled.dir) &&
          same_bits(one.path, pooled.path) && same_bits(one.t, pooled.t) &&
          same_bits(one.w, pooled.w) && same_bits(one.p1, pooled.p1) &&
          same_bits(one.p2, pooled.p2) && same_bits(one.a1, pooled.a1) &&
          same_bits(one.a2, pooled.a2) && same_bits(one.af, pooled.af));
  }
  // Detected-only output with a few columns: the detected rows of the full trace, in order.
  std::size_t expected = 0;
  for (std::size_t i = 0; i < n; ++i)
    expected += one.status[i] == static_cast<std::uint8_t>(Status::detected);
  CHECK(expected > 100 && expected < n);
  for (const unsigned threads : {1U, 3U, 8U}) {
    std::vector<std::uint8_t> status(n);
    std::vector<double> pos(3 * n);
    std::vector<std::uint64_t> index(n);
    ResultBlock partial;
    partial.status = status.data();
    partial.position = pos.data();
    partial.index = index.data();
    CHECK(trace_block(m, in, partial, 4, true, threads, false, true) == expected);
    std::size_t row = 0;
    bool same_rows = true;
    for (std::size_t i = 0; i < n; ++i)
      if (one.status[i] == static_cast<std::uint8_t>(Status::detected)) {
        same_rows = same_rows && index[row] == i && status[row] == one.status[i] &&
                    std::memcmp(&pos[3 * row], &one.pos[3 * i], 3 * sizeof(double)) == 0;
        ++row;
      }
    CHECK(same_rows);
    // The same on a pool: equal rows.
    ThreadPool pool(threads);
    std::vector<std::uint8_t> pooled_status(n);
    std::vector<double> pooled_pos(3 * n);
    std::vector<std::uint64_t> pooled_index(n);
    ResultBlock pooled;
    pooled.status = pooled_status.data();
    pooled.position = pooled_pos.data();
    pooled.index = pooled_index.data();
    CHECK(trace_block(m, in, pooled, 4, true, pool, false, true) == expected);
    CHECK(std::memcmp(pooled_status.data(), status.data(), expected) == 0 &&
          std::memcmp(pooled_pos.data(), pos.data(), 3 * expected * sizeof(double)) == 0 &&
          std::memcmp(pooled_index.data(), index.data(), expected * sizeof(std::uint64_t)) == 0);
  }
  // Without incidence-angle outputs the angles are not computed, yet an angle-dependent
  // reflectivity still sees them: the weights are the same.
  auto angular = m;
  angular.primary.reflectivity = Response{.wavelength_min_nm = 300.0,
                                          .wavelength_step_nm = 100.0,
                                          .wavelength_count = 3,
                                          .incidence_deg = {0.0, 60.0},
                                          .values = {0.9, 0.5, 0.8, 0.4, 0.7, 0.3}};
  Out with_angles(n);
  trace_block(angular, in, with_angles.block(), 4, true, 2);
  std::vector<double> only_weight(n);
  ResultBlock weight_only;
  weight_only.weight = only_weight.data();
  trace_block(angular, in, weight_only, 4, true, 2);
  CHECK(only_weight == with_angles.w);
  CHECK(with_angles.w != one.w);
  // Reversed order gives the same result per photon id.
  std::vector<std::size_t> order(n);
  std::iota(order.rbegin(), order.rend(), std::size_t{0});
  std::vector<double> rp(3 * n), rd(3 * n);
  std::vector<std::uint64_t> rid(n);
  for (std::size_t k = 0; k < n; ++k) {
    for (int c = 0; c < 3; ++c) {
      rp[3 * k + c] = position[3 * order[k] + c];
      rd[3 * k + c] = direction[3 * order[k] + c];
    }
    rid[k] = id[order[k]];
  }
  Out reversed(n);
  trace_block(m,
              {rp.data(), rd.data(), wavelength.data(), time.data(), weight.data(), rid.data(), n},
              reversed.block(), 4, true, 3);
  bool same = true;
  for (std::size_t k = 0; k < n; ++k)
    for (int c = 0; c < 3; ++c)
      same = same && reversed.pos[3 * k + c] == one.pos[3 * order[k] + c];
  CHECK(same);
  // Several blocks and models in one job equal one trace_block call each, with
  // sizes that are no multiple of the chunk size, an empty block and detected_only.
  struct Case {
    const OpticalModel *model;
    std::size_t size;
    bool responses, direct, detected_only;
  };
  const std::array<Case, 5> cases{
      Case{.model = &m, .size = n, .responses = true, .direct = false, .detected_only = false},
      Case{.model = &angular,
           .size = 10001,
           .responses = true,
           .direct = false,
           .detected_only = true},
      Case{.model = &m, .size = 0, .responses = true, .direct = false, .detected_only = false},
      Case{.model = &angular,
           .size = 777,
           .responses = false,
           .direct = false,
           .detected_only = false},
      Case{.model = &m, .size = 4096, .responses = true, .direct = false, .detected_only = true}};
  std::vector<std::unique_ptr<Out>> separate, together;
  std::vector<BlockRequest> requests;
  std::vector<std::size_t> expected_rows;
  for (const Case &c : cases) {
    PhotonBlock part = in;
    part.size = c.size;
    separate.push_back(std::make_unique<Out>(c.size));
    together.push_back(std::make_unique<Out>(c.size));
    expected_rows.push_back(trace_block(*c.model, part, separate.back()->block(), 4, c.responses,
                                        2U, c.direct, c.detected_only));
    requests.push_back(
        {c.model, part, together.back()->block(), c.responses, c.direct, c.detected_only});
  }
  for (const unsigned threads : {1U, 2U, 8U}) {
    ThreadPool pool(threads);
    for (auto &t : together)
      t = std::make_unique<Out>(t->status.size());
    for (std::size_t b = 0; b < cases.size(); ++b)
      requests[b].out = together[b]->block();
    CHECK(trace_blocks(requests, 4, pool) == expected_rows);
    for (std::size_t b = 0; b < cases.size(); ++b) {
      const std::size_t rows = expected_rows[b];
      if (rows == 0)
        continue; // An empty vector's data() may be null, and memcmp rejects null even for 0 bytes.
      CHECK(std::memcmp(separate[b]->status.data(), together[b]->status.data(), rows) == 0);
      CHECK(std::memcmp(separate[b]->pos.data(), together[b]->pos.data(),
                        3 * rows * sizeof(double)) == 0);
      CHECK(std::memcmp(separate[b]->w.data(), together[b]->w.data(), rows * sizeof(double)) == 0);
    }
  }
  CHECK(expected_rows[1] > 0 && expected_rows[1] < 10001 && expected_rows[2] == 0);
}

// The pool runs every task exactly once, job after job, and shuts down cleanly.
void thread_pool() {
  constexpr std::size_t tasks = 1'000'000;
  std::vector<std::atomic<std::uint8_t>> seen(tasks);
  for (const unsigned threads : {1U, 2U, 8U}) {
    ThreadPool pool(threads);
    CHECK(pool.size() == threads);
    for (auto &s : seen)
      s.store(0, std::memory_order_relaxed);
    for (int job = 0; job < 100; ++job) // 100 consecutive jobs of 10^4 tasks: 10^6 in all.
      pool.run(tasks / 100, [&](std::size_t c) {
        seen[static_cast<std::size_t>(job) * (tasks / 100) + c].fetch_add(1);
      });
    bool once = true;
    for (const auto &s : seen)
      once = once && s.load() == 1;
    CHECK(once);
    pool.run(0, [](std::size_t) {}); // Empty job.
  }
  for (int i = 0; i < 50; ++i) { // Construct and destroy, with and without work.
    ThreadPool pool(1 + static_cast<unsigned>(i % 8));
    if (i % 2) {
      std::atomic<std::size_t> sum{0};
      pool.run(64, [&](std::size_t c) { sum.fetch_add(c); });
      CHECK(sum.load() == 64 * 63 / 2);
    }
  }
}

// An exception in a task reaches the caller; the pool stays usable.
void thread_pool_exceptions() {
  for (const unsigned threads : {1U, 4U}) {
    ThreadPool pool(threads);
    for (int round = 0; round < 3; ++round) {
      bool caught = false;
      try {
        pool.run(1000, [](std::size_t c) {
          if (c == 500)
            throw std::runtime_error("task failed");
        });
      } catch (const std::runtime_error &e) {
        caught = std::string(e.what()) == "task failed";
      }
      CHECK(caught);
      std::atomic<std::size_t> count{0}, sum{0};
      pool.run(1000, [&](std::size_t c) {
        count.fetch_add(1);
        sum.fetch_add(c);
      });
      CHECK(count.load() == 1000 && sum.load() == 1000 * 999 / 2);
    }
  }
}

template <class F> bool throws_invalid_argument(F &&f) {
  try {
    f();
  } catch (const std::invalid_argument &) {
    return true;
  }
  return false;
}

// Output allocation equals the number of thinning survivors, including fractional bunches.
void bunch_survivor_allocation() {
  constexpr std::size_t n = 2050;
  const auto model = single_facet(10.0, 0.5);
  std::vector<float> zero(n, 0.0F), size(n, 2.5F), wavelength(n, 400.0F);
  std::vector<std::uint64_t> ids(n);
  for (std::size_t i = 0; i < n; ++i)
    ids[i] = i;
  BunchBlock in{.x = zero.data(),
                .y = zero.data(),
                .cx = zero.data(),
                .cy = zero.data(),
                .time_ns = zero.data(),
                .zem = zero.data(),
                .size = size.data(),
                .wavelength_nm = wavelength.data(),
                .bunch_id = ids.data(),
                .n = n};
  const Map2D acceptance{.x_m = {100.0, 1000.0},
                         .y_m = {0.0, 1.0},
                         .values = std::vector<double>(4, 0.2),
                         .zero_outside = false};
  BunchOptions options;
  options.acceptance = &acceptance;
  BunchFrame frame;
  frame.plane_z = 20.0;
  constexpr std::uint64_t seed = 42;
  // Each bunch of size 2.5 has three sub-photons; the keep probability of sub-photon k is its
  // fraction of the bunch (1, 1, 0.5) times the acceptance (0.2) times the response bound. The
  // draws are independent, so the survivor count is binomial-like (Poisson-binomial) with mean
  // and variance from the probabilities; the 5-sigma interval must contain it.
  const double bound = response_bound(model, 400.0);
  const double keep_per_bunch[3] = {1.0 * 0.2 * bound, 1.0 * 0.2 * bound, 0.5 * 0.2 * bound};
  double mean = 0.0, variance = 0.0;
  for (std::size_t i = 0; i < n; ++i)
    for (const double p : keep_per_bunch) {
      mean += p;
      variance += p * (1.0 - p);
    }
  const std::size_t expected = static_cast<std::size_t>(std::llround(mean));
  const double tolerance = 5.0 * std::sqrt(variance);
  for (const std::size_t threads : {1, 6}) {
    ThreadPool pool(threads);
    std::vector<double> position, direction, time, weight, lambda;
    std::vector<std::uint64_t> bunch;
    std::vector<std::uint32_t> sub;
    std::size_t allocated = 0;
    const auto allocate = [&](std::size_t rows) {
      allocated = rows;
      position.resize(3 * rows);
      direction.resize(3 * rows);
      time.resize(rows);
      weight.resize(rows);
      lambda.resize(rows);
      bunch.resize(rows);
      sub.resize(rows);
      return BunchResult{.position_m = position.data(),
                         .direction = direction.data(),
                         .time_ns = time.data(),
                         .weight = weight.data(),
                         .wavelength_nm = lambda.data(),
                         .bunch_index = bunch.data(),
                         .sub_photon = sub.data()};
    };
    const auto written = trace_bunches(model, in, frame, options, seed, pool, allocate);
    CHECK(std::abs(static_cast<double>(allocated) - static_cast<double>(expected)) <= tolerance);
    CHECK(written <= allocated);
  }
}

// A ray inclined at a grazing angle to the axis meets the dish the same way from any start on
// its line above the optics: the candidate search of the facet grid must not depend on where the
// ray starts (the input plane of grazing ground-frame photons is one such start).
void grazing_start_invariance() {
  const auto model = single_facet(10.0, 8.0);
  constexpr double kPi = 3.14159265358979323846;
  std::size_t detected = 0, total = 0;
  for (const double angle_deg : {60.0, 80.0, 85.0}) {
    const double angle = angle_deg * kPi / 180.0;
    const Vec3 direction = normalized({std::sin(angle), 0.0, -std::cos(angle)});
    for (int i = -6; i <= 6; ++i)
      for (int j = -6; j <= 6; ++j) {
        const Vec3 impact{0.5 * i, 0.5 * j, 0.0};
        TraceResult reference;
        for (const double distance : {40.0, 80.0, 160.0}) {
          const Vec3 origin = impact - direction * distance;
          const auto t = trace_photon(model, {origin, direction}, 400.0, 0.0, 1.0, 0, 1,
                                      {.apply_responses = false});
          if (distance == 40.0) {
            reference = t;
            ++total;
            detected += t.status == Status::detected;
            continue;
          }
          CHECK(t.status == reference.status);
          CHECK(t.terminal_surface == reference.terminal_surface);
          // The mirror point is well conditioned; the focal point of a nearly horizontal
          // reflection lies kilometres away and only shows rounding.
          if (t.status == Status::detected) {
            CHECK_NEAR(t.primary_point.x, reference.primary_point.x, 1e-9);
            CHECK_NEAR(t.primary_point.y, reference.primary_point.y, 1e-9);
            CHECK_NEAR(t.primary_point.z, reference.primary_point.z, 1e-9);
          }
        }
      }
  }
  // Some of the rays meet the dish and are detected (the focal plane is infinite).
  CHECK(detected > 0 && detected <= total);
}

// trace_bunches rejects a wavelength density or law reaching 0 nm and bad acceptance axes.
void bunch_option_validation() {
  const auto model = single_facet(10.0, 0.5);
  const float zero = 0.0F, one = 1.0F;
  const std::uint64_t id = 0;
  BunchBlock in;
  in.x = in.y = in.cx = in.cy = in.time_ns = in.zem = &zero;
  in.size = &one;
  in.wavelength_nm = &zero;
  in.bunch_id = &id;
  in.n = 1;
  BunchFrame frame;
  frame.plane_z = 20.0;
  ThreadPool pool(1);
  const auto allocate = [](std::size_t) { return BunchResult{}; };
  const auto run = [&](const BunchOptions &options) {
    trace_bunches(model, in, frame, options, 1, pool, allocate);
  };

  const LinearDensity from_zero({0.0, 500.0}, {1.0, 1.0}), from_below({-1.0, 500.0}, {1.0, 1.0});
  BunchOptions options;
  options.wavelength_density = &from_zero;
  CHECK(throws_invalid_argument([&] { run(options); }));
  options.wavelength_density = &from_below;
  CHECK(throws_invalid_argument([&] { run(options); }));

  const InverseSquareLaw from_sub_nm{.lo_nm = 0.5, .hi_nm = 0.75};
  options.wavelength_density = nullptr;
  options.wavelength_law = &from_sub_nm;
  CHECK(throws_invalid_argument([&] { run(options); }));

  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<double> ok{100.0, 1000.0};
  for (const auto &[x, y] : {std::pair{std::vector<double>{100.0, 100.0}, ok},
                             std::pair{std::vector<double>{1000.0, 100.0}, ok},
                             std::pair{ok, std::vector<double>{0.0, nan}},
                             std::pair{std::vector<double>{100.0, kInfinity}, ok}}) {
    const Map2D acceptance{
        .x_m = x, .y_m = y, .values = std::vector<double>(4, 0.5), .zero_outside = false};
    BunchOptions bad;
    bad.acceptance = &acceptance;
    CHECK(throws_invalid_argument([&] { run(bad); }));
  }

  // An unsupported telescope transmission is rejected with ModelError before any bunch is traced.
  auto unsupported = model;
  unsupported.telescope_transmission = TelescopeTransmission{.on_axis = 1.0,
                                                             .amplitude = -1.0,
                                                             .angular_scale_rad = 0.1,
                                                             .power = 2.0,
                                                             .outer_power = 1.0};
  bool model_error = false;
  try {
    trace_bunches(unsupported, in, frame, BunchOptions{}, 1, pool, allocate);
  } catch (const ModelError &) {
    model_error = true;
  }
  CHECK(model_error);
}

// Facets are hit from either side only when asked: the one-sided intersect() rejects back faces,
// intersect_any_side() reports them, and the normal of a hit points to the reflecting side.
void two_sided_facets() {
  const Vec3 up{0, 0, 1}, down{0, 0, -1};
  Facet flat{.id = 7,
             .centre = {0, 0, 0},
             .normal = {0, 0, 1},
             .u = {1, 0, 0},
             .v = {0, 1, 0},
             .map_u = {1, 0, 0},
             .map_v = {0, 1, 0},
             .half_width = 0.5,
             .radius = 0.0,
             .shape = Aperture::circle};
  const Ray from_below{.origin = {0.1, 0.0, -5.0}, .direction = up};
  CHECK(!flat.intersect(from_below, kMinDistanceM));
  const auto back = flat.intersect_any_side(from_below, kMinDistanceM);
  CHECK(back && back->id == 7);
  CHECK(back && std::abs(back->t - 5.0) < 1e-12);
  CHECK(back && dot(up, back->normal) > 0.0); // Back face: the normal points up, against the ray.
  const auto front =
      flat.intersect(Ray{.origin = {0.1, 0.0, 5.0}, .direction = down}, kMinDistanceM);
  CHECK(front && dot(down, front->normal) < 0.0);
  CHECK(flat.intersect_any_side(Ray{.origin = {0.1, 0.0, 5.0}, .direction = down}, kMinDistanceM)
            ->t == front->t);
  CHECK(!flat.intersect_any_side(Ray{.origin = {0.6, 0.0, -5.0}, .direction = up},
                                 kMinDistanceM)); // Outside the aperture.
  CHECK(!flat.intersect_any_side(Ray{.origin = {0.1, 0.0, -5.0}, .direction = {1, 0, 0}},
                                 kMinDistanceM)); // Parallel.

  // Curved cap of radius 20 (centre at z = 20): from below, the hit is on the cap's back.
  const Facet curved{.id = 8,
                     .centre = {0, 0, 0},
                     .normal = {0, 0, 1},
                     .u = {1, 0, 0},
                     .v = {0, 1, 0},
                     .map_u = {1, 0, 0},
                     .map_v = {0, 1, 0},
                     .half_width = 0.5,
                     .radius = 20.0,
                     .shape = Aperture::circle};
  CHECK(!curved.intersect(from_below, kMinDistanceM));
  const auto cap = curved.intersect_any_side(from_below, kMinDistanceM);
  CHECK(cap && std::abs(cap->point.z - (20.0 - std::sqrt(400.0 - 0.01))) < 1e-9);
  CHECK(cap && std::abs(cap->t - (5.0 + cap->point.z)) < 1e-9);
  CHECK(cap && dot(up, cap->normal) > 0.0);
  const auto cap_front =
      curved.intersect(Ray{.origin = {0.1, 0.0, 5.0}, .direction = down}, kMinDistanceM);
  CHECK(cap_front && dot(down, cap_front->normal) < 0.0);
}

// Photons from below over a dish: the dish's back face blocks the centre; outside it the photons
// reach the focal plane from below (direct_focal). Nothing is detected, and the blocked fraction is
// the projected area of the dish over the beam area (pi r^2 / A for a grid over a square).
void from_below_single_facet() {
  const auto m = single_facet(10.0, 0.5);
  constexpr int n = 200;
  std::size_t blocked = 0, direct = 0, other = 0, detected = 0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const double x = -1.0 + 2.0 * (i + 0.5) / n, y = -1.0 + 2.0 * (j + 0.5) / n;
      const auto r =
          trace_photon(m, {{x, y, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true});
      if (r.status == Status::blocked) {
        ++blocked;
        CHECK(r.terminal_surface == 1 && x * x + y * y < 0.25);
        CHECK(r.weight == 0.0);
        // The cap of radius 20 lies at z = 20 - sqrt(400 - r^2) on the dish.
        CHECK_NEAR(r.position.z, 20.0 - std::sqrt(400.0 - (x * x + y * y)), 1e-9);
      } else if (r.status == Status::direct_focal) {
        ++direct;
        CHECK(r.terminal_surface == 2 && x * x + y * y > 0.25);
        CHECK_NEAR(r.position.z, 10.0, 1e-12);
        CHECK(r.weight == 0.0);
      } else {
        ++other;
      }
      detected += r.status == Status::detected;
    }
  CHECK(detected == 0 && other == 0);
  CHECK(blocked + direct == static_cast<std::size_t>(n) * n);
  // Dish of radius 0.5 in a square of side 2: pi (0.5)^2 / 2^2 of the beam.
  CHECK_NEAR(static_cast<double>(blocked) / (n * n), 3.141592653589793 * 0.25 / 4.0, 2e-3);
}

// A flat facet tilted 60 degrees with its reflecting side facing down: a photon from below hits
// that face and continues sequentially (the reflection is upward and reaches the focal plane).
void from_below_tilted_facet() {
  OpticalModel m;
  const double s = std::sqrt(0.75), c = 0.5; // Normal (s, 0, -c), tangent u (c, 0, s).
  m.primary.facets.push_back({1,
                              {0, 0, 0},
                              {s, 0, -c},
                              {c, 0, s},
                              {0, 1, 0},
                              {c, 0, s},
                              {0, 1, 0},
                              0.5,
                              0.0,
                              Aperture::circle});
  m.primary.grid = FacetGrid(m.primary.facets);
  m.focal_surface = {2, 10.0, std::nullopt};
  const auto r =
      trace_photon(m, {{0.1, 0.0, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true});
  CHECK(r.status == Status::detected);
  CHECK(r.primary_surface == 1 && r.terminal_surface == 2);
  // The facet plane s x - c z = 0 crosses the ray at z = s x / c.
  CHECK_NEAR(r.primary_point.z, s * 0.1 / c, 1e-12);
  // Reflected direction: d - 2 (d.n) n = (sin 120, 0, -cos 120) = (s, 0, c) for this normal.
  CHECK_NEAR(r.direction.x, s, 1e-12);
  CHECK_NEAR(r.direction.z, c, 1e-12);
  CHECK(r.weight == 1.0);
}

// Obscurers of every leg block photons from below, the nearest first.
void from_below_obscurers() {
  auto m = single_facet(10.0, 0.5);
  Obscurer rod;
  rod.kind = Obscurer::Kind::cylinder;
  rod.id = 9;
  rod.a = {-1, 0.2, -2};
  rod.b = {1, 0.2, -2};
  rod.radius_a = 0.05;
  rod.bound_a = rod.a;
  rod.bound_b = rod.b;
  rod.bound_radius = rod.radius_a;
  rod.legs = Leg::after_secondary;
  m.obscurers = Obscurers({rod}, {});
  const auto r =
      trace_photon(m, {{0.0, 0.2, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true});
  CHECK(r.status == Status::blocked && r.terminal_surface == 9);
  CHECK_NEAR(r.position.z, -2.05, 1e-9);
  // Off the rod: the photon reaches the focal plane from below.
  CHECK(trace_photon(m, {{0.0, -0.8, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true})
            .status == Status::direct_focal);
  // A ray that meets nothing at all: missed_primary.
  CHECK(trace_photon(m, {{0.0, 0.0, -5.0}, {1, 0, 0}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true})
            .status == Status::missed_primary);
  CHECK(to_string(Status::non_sequential) == "non_sequential");
  CHECK(to_string(Status::direct_focal) == "direct_focal");
  CHECK(to_string(Status::bounce_limit) == "bounce_limit");
  CHECK(kStatusCount == 12);
}

// A horizontal photon (direction z = 0) is traced as from below by trace_block as it is by
// trace_bunches: both use moves_up_from_below.
void horizontal_photon_from_below_in_blocks() {
  CHECK(moves_up_from_below(0.0));
  CHECK(moves_up_from_below(0.3));
  CHECK(!moves_up_from_below(-1e-9));
  auto m = single_facet(10.0, 0.5);
  Obscurer rod;
  rod.kind = Obscurer::Kind::cylinder;
  rod.id = 9;
  rod.a = {-1, 0.2, -2};
  rod.b = {1, 0.2, -2};
  rod.radius_a = 0.05;
  rod.bound_a = rod.a;
  rod.bound_b = rod.b;
  rod.bound_radius = rod.radius_a;
  rod.legs = Leg::after_secondary;
  m.obscurers = Obscurers({rod}, {});
  const Ray ray{{0.0, -3.0, -2.0}, {0, 1, 0}};
  const auto from_below = trace_photon(m, ray, 400.0, 0.0, 1.0, 0, 1, {.from_below = true});
  CHECK(from_below.status == Status::blocked);
  const double position[3] = {ray.origin.x, ray.origin.y, ray.origin.z};
  const double direction[3] = {0.0, 1.0, 0.0};
  const double wavelength = 400.0, time = 0.0, weight = 1.0;
  const std::uint64_t id = 0;
  const PhotonBlock in{.position = position,
                       .direction = direction,
                       .wavelength_nm = &wavelength,
                       .time_ns = &time,
                       .weight = &weight,
                       .photon_id = &id,
                       .size = 1};
  std::uint8_t status = 0;
  ResultBlock out{};
  out.status = &status;
  CHECK(trace_block(m, in, out, 1, false, 1, false, false, false) == 1);
  CHECK(status == static_cast<std::uint8_t>(Status::blocked));
}

// Bunches moving up and down in one block: the downward bunches give the same photons as without
// the upward ones (ids, order and values), splitting the block or reversing its order changes
// nothing, and upward bunches are never detected here.
void mixed_direction_bunches() {
  const auto model = single_facet(10.0, 0.5);
  constexpr std::size_t n = 6000;
  std::vector<float> x(n), y(n), cx(n), cy(n), cz(n), zero(n, 0.0F), size(n, 1.0F),
      wavelength(n, 400.0F);
  std::vector<std::uint64_t> ids(n);
  for (std::size_t i = 0; i < n; ++i) {
    const auto u = uniform4(9, i, Stream::source);
    x[i] = static_cast<float>(1.5 * (2.0 * u[0] - 1.0));
    y[i] = static_cast<float>(1.5 * (2.0 * u[1] - 1.0));
    cx[i] = static_cast<float>(0.05 * (2.0 * u[2] - 1.0));
    cy[i] = static_cast<float>(0.05 * (2.0 * u[3] - 1.0));
    const double s = std::sqrt(1.0 - cx[i] * cx[i] - cy[i] * cy[i]);
    cz[i] = static_cast<float>(i % 2 ? s : -s);
    ids[i] = i;
  }
  BunchBlock in{.x = x.data(),
                .y = y.data(),
                .cx = cx.data(),
                .cy = cy.data(),
                .time_ns = zero.data(),
                .zem = zero.data(),
                .size = size.data(),
                .wavelength_nm = wavelength.data(),
                .bunch_id = ids.data(),
                .n = n,
                .cz = cz.data()};
  BunchFrame frame;
  frame.plane_z = 20.0;
  frame.lower_plane_z = -5.0;
  ThreadPool pool(4);
  struct Output {
    std::vector<double> position, direction, time, weight, lambda;
    std::vector<std::uint64_t> bunch;
    std::vector<std::uint32_t> sub;
    std::size_t rows{};
  };
  const auto trace = [&](const BunchBlock &block, ThreadPool &p) {
    Output out;
    const auto allocate = [&](std::size_t rows) {
      out.rows = rows;
      out.position.resize(3 * rows);
      out.direction.resize(3 * rows);
      out.time.resize(rows);
      out.weight.resize(rows);
      out.lambda.resize(rows);
      out.bunch.resize(rows);
      out.sub.resize(rows);
      return BunchResult{.position_m = out.position.data(),
                         .direction = out.direction.data(),
                         .time_ns = out.time.data(),
                         .weight = out.weight.data(),
                         .wavelength_nm = out.lambda.data(),
                         .bunch_index = out.bunch.data(),
                         .sub_photon = out.sub.data()};
    };
    const auto written = trace_bunches(model, block, frame, BunchOptions{}, 7, p, allocate);
    CHECK(written <= out.rows);
    out.rows = written; // Rows written; the allocation may be larger (thinning survivors).
    out.position.resize(3 * written);
    out.direction.resize(3 * written);
    out.time.resize(written);
    out.weight.resize(written);
    out.lambda.resize(written);
    out.bunch.resize(written);
    out.sub.resize(written);
    return out;
  };
  const Output all = trace(in, pool);
  CHECK(all.rows > 0);
  // Every detected bunch is a downward one: the upward bunches (odd rows) never reach the camera.
  for (std::size_t r = 0; r < all.rows; ++r)
    CHECK(all.bunch[r] % 2 == 0);

  // Downward bunches alone: the same rows and values, bit for bit.
  std::vector<float> down_x, down_y, down_cx, down_cy, down_cz;
  std::vector<std::uint64_t> down_ids;
  for (std::size_t i = 0; i < n; i += 2) {
    down_x.push_back(x[i]);
    down_y.push_back(y[i]);
    down_cx.push_back(cx[i]);
    down_cy.push_back(cy[i]);
    down_cz.push_back(cz[i]);
    down_ids.push_back(ids[i]);
  }
  const std::vector<float> down_zero(down_ids.size(), 0.0F), down_size(down_ids.size(), 1.0F),
      down_wavelength(down_ids.size(), 400.0F);
  BunchBlock down{.x = down_x.data(),
                  .y = down_y.data(),
                  .cx = down_cx.data(),
                  .cy = down_cy.data(),
                  .time_ns = down_zero.data(),
                  .zem = down_zero.data(),
                  .size = down_size.data(),
                  .wavelength_nm = down_wavelength.data(),
                  .bunch_id = down_ids.data(),
                  .n = down_ids.size(),
                  .cz = down_cz.data()};
  const Output only_down = trace(down, pool);
  CHECK(only_down.rows == all.rows);
  for (std::size_t r = 0; r < all.rows && r < only_down.rows; ++r) {
    CHECK(all.bunch[r] == 2 * only_down.bunch[r]);
    CHECK(all.time[r] == only_down.time[r] && all.weight[r] == only_down.weight[r]);
    CHECK(all.position[3 * r] == only_down.position[3 * r]);
    CHECK(all.direction[3 * r + 2] == only_down.direction[3 * r + 2]);
  }

  // One thread, and the bunches in reverse order: the same photon per bunch id.
  ThreadPool single(1);
  const Output again = trace(in, single);
  CHECK(again.rows == all.rows && again.bunch == all.bunch && again.time == all.time);
  std::vector<float> rx(x.rbegin(), x.rend()), ry(y.rbegin(), y.rend()),
      rcx(cx.rbegin(), cx.rend()), rcy(cy.rbegin(), cy.rend()), rcz(cz.rbegin(), cz.rend());
  std::vector<std::uint64_t> rids(ids.rbegin(), ids.rend());
  BunchBlock reversed{.x = rx.data(),
                      .y = ry.data(),
                      .cx = rcx.data(),
                      .cy = rcy.data(),
                      .time_ns = zero.data(),
                      .zem = zero.data(),
                      .size = size.data(),
                      .wavelength_nm = wavelength.data(),
                      .bunch_id = rids.data(),
                      .n = n,
                      .cz = rcz.data()};
  const Output back = trace(reversed, pool);
  CHECK(back.rows == all.rows);
  std::map<std::uint64_t, std::size_t> row_of;
  for (std::size_t r = 0; r < back.rows; ++r)
    row_of[back.bunch[r]] = r; // Input row of the reversed block is n - 1 - id.
  for (std::size_t r = 0; r < all.rows; ++r) {
    const std::size_t b = row_of.at(n - 1 - all.bunch[r]);
    CHECK(back.time[b] == all.time[r] && back.weight[b] == all.weight[r]);
  }
}

void bunch_direction_validation() {
  const auto model = single_facet(10.0, 0.5);
  const float zero = 0.0F, one = 1.0F, nm = 400.0F;
  const std::uint64_t id = 0;
  BunchBlock in;
  in.x = in.y = in.cx = in.cy = in.time_ns = in.zem = &zero;
  in.size = &one;
  in.wavelength_nm = &nm;
  in.bunch_id = &id;
  in.n = 1;
  BunchFrame frame;
  frame.plane_z = 20.0;
  ThreadPool pool(1);
  const auto allocate = [](std::size_t) { return BunchResult{}; };
  const auto run = [&](const BunchBlock &block, const BunchFrame &f) {
    return throws_invalid_argument(
        [&] { trace_bunches(model, block, f, BunchOptions{}, 1, pool, allocate); });
  };
  // Horizontal bunches have no plane to start on.
  in.cz = &zero;
  CHECK(run(in, frame));
  // Without cz the direction is derived: a horizontal one (cx^2 + cy^2 = 1) is rejected too.
  const float unit_x = 1.0F;
  in.cz = nullptr;
  in.cx = &unit_x;
  CHECK(run(in, frame));
  in.cx = &zero;
  // Upward bunches need the lower plane.
  in.cz = &one;
  CHECK(run(in, frame));
  frame.lower_plane_z = -5.0;
  CHECK(!run(in, frame));
  // A direction that is not a unit vector is rejected: cz must match cx and cy.
  const float half_minus = -0.5F;
  in.cz = &half_minus;
  CHECK(run(in, frame));
  // The input path, when given, is finite and not negative.
  in.cz = nullptr;
  in.cx = &zero;
  const double ok_path = 0.0, negative_path = -1.0, nan_path = std::nan("");
  std::vector<double> position, direction, time, weight, lambda, path;
  std::vector<std::uint64_t> bunch;
  std::vector<std::uint32_t> sub;
  const auto allocate_all = [&](std::size_t rows) {
    position.resize(3 * rows);
    direction.resize(3 * rows);
    time.resize(rows);
    weight.resize(rows);
    lambda.resize(rows);
    bunch.resize(rows);
    sub.resize(rows);
    path.resize(rows);
    return BunchResult{.position_m = position.data(),
                       .direction = direction.data(),
                       .time_ns = time.data(),
                       .weight = weight.data(),
                       .wavelength_nm = lambda.data(),
                       .bunch_index = bunch.data(),
                       .sub_photon = sub.data(),
                       .path_m = path.data()};
  };
  in.path_m = &ok_path;
  CHECK(!throws_invalid_argument(
      [&] { trace_bunches(model, in, frame, BunchOptions{}, 1, pool, allocate_all); }));
  in.path_m = &negative_path;
  CHECK(run(in, frame));
  in.path_m = &nan_path;
  CHECK(run(in, frame));
  in.path_m = nullptr;

  std::vector<EfficiencyBound> bounds{{{400.0}, {1.0}}};
  const BunchOptions options{.upstream_bounds = &bounds};
  const auto rejected = [&] {
    return throws_invalid_argument(
        [&] { trace_bunches(model, in, frame, options, 1, pool, allocate_all); });
  };
  CHECK(!rejected());
  bounds.emplace_back();
  for (const auto &invalid : std::vector<EfficiencyBound>{{},
                                                          {{300, 400}, {1}},
                                                          {{400, 400}, {1, 1}},
                                                          {{std::nan("")}, {1}},
                                                          {{400}, {0}},
                                                          {{400}, {-1}},
                                                          {{400}, {1.1}},
                                                          {{400}, {std::nan("")}}}) {
    bounds.back() = invalid;
    CHECK(rejected());
  }
}

// A photon that moves down in the input frame can move up in the telescope frame, arriving from
// behind the dish (a telescope at a large zenith angle). The trace takes the first-hit path: the
// back of the dish blocks it. The sequential path does not meet the one-sided facet at all.
void tilted_telescope_from_behind() {
  const auto model = single_facet(10.0, 0.5);
  // Input frame to telescope frame: a rotation by pi about x (z -> -z), so cz = -1 is up in the
  // telescope frame and the input plane at z = 20 lies at telescope z = -20, below the dish.
  BunchFrame frame;
  frame.rotation[4] = -1.0;
  frame.rotation[8] = -1.0;
  frame.plane_z = 20.0;
  const float x = 0.1F, zero = 0.0F, cz = -1.0F, one = 1.0F, nm = 400.0F;
  const std::uint64_t id = 0;
  BunchBlock in{.x = &x,
                .y = &zero,
                .cx = &zero,
                .cy = &zero,
                .time_ns = &zero,
                .zem = &zero,
                .size = &one,
                .wavelength_nm = &nm,
                .bunch_id = &id,
                .n = 1,
                .cz = &cz};
  ThreadPool pool(1);
  const auto allocate = [](std::size_t) { return BunchResult{}; };
  // Nothing is detected: the photon is blocked by the back of the dish.
  CHECK(trace_bunches(model, in, frame, BunchOptions{}, 1, pool, allocate) == 0);
  const auto blocked = trace_photon(model, {{0.1, 0.0, -20.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1,
                                    {.from_below = true});
  CHECK(blocked.status == Status::blocked && blocked.terminal_surface == 1);
  // The downward path (a photon moving up, not flagged from below) also meets the back of the dish.
  CHECK(trace_photon(model, {{0.1, 0.0, -20.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1).status ==
        Status::blocked);
}

// Folded dual mirror from below. The focal asphere (z = 0) receives from above (its receiving side
// is the one the sequence arrives on): a photon moving up passes it from below, reflects on the
// secondary and is detected on the focal asphere from above, inside its extent. Outside the
// extent the reflection misses the focal surface. Through the primary's annulus: the back, blocked.
void from_below_dual_mirror() {
  const auto m = folded_paraboloid();
  const auto focal =
      trace_photon(m, {{0.2, 0.0, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true});
  CHECK(focal.status == Status::detected && focal.terminal_surface == 3);
  CHECK(focal.secondary_surface == 2 && focal.primary_surface == kNoSurface);
  CHECK(focal.reflections == 1);
  CHECK_NEAR(focal.secondary_point.z, 5.0, 1e-12);
  CHECK_NEAR(focal.position.x, 0.2, 1e-12);
  CHECK_NEAR(focal.position.z, 0.0, 1e-12);
  CHECK_NEAR(focal.direction.z, -1.0, 1e-12);
  // Through the hole, the secondary's reflecting face at r = 0.7; the reflection goes down
  // outside the focal extent and meets nothing.
  const auto secondary =
      trace_photon(m, {{0.7, 0.0, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true});
  CHECK(secondary.status == Status::missed_focal_surface && secondary.secondary_surface == 2);
  CHECK_NEAR(secondary.secondary_point.z, 5.0, 1e-12);
  CHECK_NEAR(secondary.direction.z, -1.0, 1e-12);
  const auto back =
      trace_photon(m, {{2.0, 0.0, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true});
  CHECK(back.status == Status::blocked && back.terminal_surface == 1);
  CHECK(back.primary_surface == 1);
}

// Through the hole from below, reflected by the secondary and then by the primary, then again by
// the secondary (flat mirrors, analytic directions). Slope k = 0.1: the photon enters at x = 0.8 +
// 0.1 z. Legs: z -5 -> 5 (secondary), 5 -> 0 (primary, from above), 0 -> 5 (secondary), 5 -> 0
// (primary), 0 -> 5, where x = 3.3 misses the secondary (r <= 3). Every leg has length sqrt(1.01)
// per unit z.
void dual_through_hole() {
  const auto m = flat_dual();
  const double k = 0.1, s = std::sqrt(1.0 + k * k);
  const auto r = trace_photon(m, {{0.3, 0.0, -5.0}, {k / s, 0.0, 1.0 / s}}, 400.0, 0.0, 1.0, 0, 1,
                              {.from_below = true});
  CHECK(r.status == Status::missed_secondary);
  CHECK(r.reflections == 4); // Secondary, primary, secondary, primary.
  CHECK(r.primary_surface == 1 && r.secondary_surface == 2);
  CHECK_NEAR(r.secondary_point.x, 1.3, 1e-12);
  CHECK_NEAR(r.secondary_point.z, 5.0, 1e-12);
  CHECK_NEAR(r.primary_point.x, 1.8, 1e-12);
  CHECK_NEAR(r.primary_point.z, 0.0, 1e-12);
  // Last reflection on the primary at x = 2.8; the photon then leaves upwards at slope k.
  CHECK_NEAR(r.position.x, 2.8, 1e-12);
  CHECK_NEAR(r.direction.x, k / s, 1e-12);
  CHECK_NEAR(r.direction.z, 1.0 / s, 1e-12);
  // A missed photon's path ends at its last hit (the last reflection at x = 2.8).
  CHECK_NEAR(r.path_length_m, 25.0 * s, 1e-9);
  CHECK(r.weight == 0.0);
}

// Two facing flat mirrors: primary at z = 0 facing up, secondary at z = 5 facing down. A vertical
// photon from above reflects on the primary (reflection 1), the secondary (2), the primary (3), and
// so on: reflection k at path 20 + 5 (k - 1). Reflection 16 is on the secondary, so the photon's
// next hit, the primary at path 100, is the bounce limit.
void facing_flats_bounce_limit() {
  const auto m = facing_flats(5.0);
  const auto r = trace_photon(m, {{0.1, 0.0, 20.0}, {0, 0, -1}}, 400.0, 0.0, 1.0, 0, 1);
  CHECK(r.status == Status::bounce_limit);
  CHECK(r.reflections == kMaxReflections);
  CHECK(r.terminal_surface == 1);
  CHECK(r.path_length_m == 100.0);
  CHECK_NEAR(r.position.x, 0.1, 1e-12);
  CHECK_NEAR(r.position.z, 0.0, 1e-12);
  CHECK(r.primary_surface == 1 && r.secondary_surface == 2);
  CHECK(r.weight == 0.0);
  // Without the limit the photon would keep bouncing: the ray is vertical, so the count is exact.
  CHECK(kMaxReflections == 16);
  // Mirror back faces: a photon from below meets the primary's back and is blocked there.
  const auto back =
      trace_photon(m, {{0.1, 0.0, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1, {.from_below = true});
  CHECK(back.status == Status::blocked && back.terminal_surface == 1);
}

// A camera with an extent (an asphere of outer radius 0.5 at z = 10, no mirror) hit from below
// is detected inside the extent; a plane at the same height (no extent) gives direct_focal; from
// above the light passes the camera (no mirror on its way).
void camera_extent() {
  OpticalModel m;
  m.focal_surface = {4, 10.0,
                     prepared(Asphere{.id = 4,
                                      .vertex_z = 10.0,
                                      .inner_radius = 0.0,
                                      .outer_radius = 0.5,
                                      .scale = 1.0,
                                      .coefficients = {0.0}})};
  const auto up = [&](double x) {
    return trace_photon(m, {{x, 0.0, -5.0}, {0, 0, 1}}, 400.0, 0.0, 1.0, 0, 1,
                        {.from_below = true});
  };
  const auto inside = up(0.2);
  CHECK(inside.status == Status::detected && inside.terminal_surface == 4);
  CHECK_NEAR(inside.position.z, 10.0, 1e-12);
  CHECK_NEAR(inside.path_length_m, 15.0, 1e-12);
  CHECK(inside.weight == 1.0);
  CHECK(inside.reflections == 0);
  CHECK(up(0.8).status == Status::missed_primary); // Beyond the extent: nothing is met.
  CHECK(trace_photon(m, {{0.2, 0.0, 20.0}, {0, 0, -1}}, 400.0, 0.0, 1.0, 0, 1).status ==
        Status::missed_primary);
  m.focal_surface = {4, 10.0, std::nullopt};
  const auto plane = up(0.8);
  CHECK(plane.status == Status::direct_focal && plane.terminal_surface == 4);
  CHECK(plane.weight == 0.0);
}

// Regression of the sequential path, against data/trace_golden.inc (regression data generated by
// this code, not an independent reference; provenance in that file). The status histogram of 40000
// photons per model and every 200th photon in full are compared; doubles agree to 1e-9 relative.
// A change of these results needs a reason, and the file is then regenerated.
struct GoldenPhoton {
  std::uint32_t model, id, status, terminal_surface, primary_surface, secondary_surface;
  std::uint32_t reflections;
  double weight, path_length_m, time_ns;
  Vec3 position, direction;
};
struct GoldenCount {
  std::uint32_t model, status, count;
};
#include "data/trace_golden.inc"

bool close(double x, double y) { return std::abs(x - y) <= 1e-12 + 1e-9 * std::abs(y); }
bool close(const Vec3 &a, const Vec3 &b) {
  return close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z);
}

void sequential_regression() {
  Obscurer rod;
  rod.kind = Obscurer::Kind::cylinder;
  rod.id = 9;
  rod.a = {-1, 0.3, 4};
  rod.b = {1, 0.3, 4};
  rod.radius_a = 0.05;
  rod.bound_a = rod.a;
  rod.bound_b = rod.b;
  rod.bound_radius = rod.radius_a;
  rod.legs = Leg::incoming;
  Obscurer rod2 = rod;
  rod2.id = 10;
  rod2.a = {-1, -0.6, 6};
  rod2.b = {1, -0.6, 6};
  rod2.bound_a = rod2.a;
  rod2.bound_b = rod2.b;
  rod2.legs = Leg::after_secondary;

  std::vector<OpticalModel> models;
  {
    auto m = single_facet(10.0, 0.5);
    m.primary.reflectivity = Response{.wavelength_min_nm = 300.0,
                                      .wavelength_step_nm = 100.0,
                                      .wavelength_count = 3,
                                      .incidence_deg = {0.0, 30.0, 60.0},
                                      .values = {0.9, 0.8, 0.7, 0.9, 0.8, 0.7, 0.9, 0.8, 0.7}};
    m.primary.scatter =
        Scatter{.sigma1_rad = 0.002, .fraction2 = 0.3, .sigma2_rad = 0.01, .surface_slopes = false};
    m.telescope_transmission = TelescopeTransmission{.on_axis = 0.9,
                                                     .amplitude = 0.1,
                                                     .angular_scale_rad = 0.08,
                                                     .power = 2.0,
                                                     .outer_power = 1.0};
    m.obscurers = Obscurers({rod}, {});
    models.push_back(m);
  }
  {
    auto m = folded_paraboloid();
    m.secondary_blocks_incoming = true;
    m.primary.scatter =
        Scatter{.sigma1_rad = 0.003, .fraction2 = 0.0, .sigma2_rad = 0.0, .surface_slopes = true};
    m.secondary->scatter =
        Scatter{.sigma1_rad = 0.002, .fraction2 = 0.5, .sigma2_rad = 0.02, .surface_slopes = false};
    m.secondary->reflectivity = Response{.wavelength_min_nm = 300.0,
                                         .wavelength_step_nm = 100.0,
                                         .wavelength_count = 3,
                                         .incidence_deg = {0.0, 30.0, 60.0},
                                         .values = {0.9, 0.8, 0.7, 0.9, 0.8, 0.7, 0.9, 0.8, 0.7}};
    m.obscurers = Obscurers({rod, rod2}, {});
    models.push_back(m);
  }
  {
    auto m = folded_paraboloid();
    m.obscurers = Obscurers({rod2}, {});
    models.push_back(m);
  }
  // The synthetic segmented fixture (python/tests/data/optical-models): facets, a camera plate.
  {
    std::ifstream file(std::string(OBDEECT_RAY_TRACING_TEST_MODELS) + "/segmented.json");
    CHECK(file.good());
    std::stringstream text;
    text << file.rdbuf();
    // The stored sha256 is the canonical hash of the document; the Python fixture tests and
    // obdeect.ray_tracing.hashing write and check the same value.
    CHECK(model_hash(text.str()) ==
          "b5b2e5805562a5455ba6b3443994a946f2f2ee40d902786207c2c2ee26fcb29c");
    models.push_back(load_model(text.str()));
  }
  constexpr std::uint64_t n = 40000;
  const RandomKey key(7);
  // Photon i: photons in the sky frame from above through the aperture with small tilts; every 4th
  // is a flasher.
  const auto trace = [&](const OpticalModel &m, std::uint64_t i) {
    const auto u = uniform4(key, i, Stream::source);
    const bool flasher = i % 4 == 3;
    const Vec3 origin{3.0 * (u[0] - 0.5), 3.0 * (u[1] - 0.5), flasher ? 8.0 * u[2] : 30.0};
    Vec3 dir{0.2 * (u[2] - 0.5), 0.2 * (u[3] - 0.5), -1.0};
    if (flasher)
      dir = Vec3{0.6 * (u[3] - 0.5), 0.6 * (u[2] - 0.5), u[1] < 0.5 ? 1.0 : -1.0};
    const Ray ray{.origin = origin, .direction = normalized(dir)};
    return trace_photon(m, ray, 400.0, 1.0, 1.0, i, key,
                        {.apply_responses = i % 3 != 0,
                         .direct = flasher,
                         .incidence_angles = i % 5 != 0,
                         .classify_losses = i % 7 != 0});
  };
  if (std::getenv("OBDEECT_GOLDEN_DUMP")) {
    for (std::uint32_t mi = 0; mi < models.size(); ++mi) {
      std::array<std::uint32_t, kStatusCount> count{};
      for (std::uint64_t i = 0; i < n; ++i)
        ++count[static_cast<std::size_t>(trace(models[mi], i).status)];
      for (std::size_t s = 0; s < kStatusCount; ++s)
        if (count[s])
          std::printf("GC %u %zu %u\n", mi, s, count[s]);
      for (std::uint64_t i = 0; i < n; i += 200) {
        const auto r = trace(models[mi], i);
        std::printf("GP %u %llu %u %u %u %u %u %a %a %a {%a, %a, %a} {%a, %a, %a}\n", mi,
                    static_cast<unsigned long long>(i), static_cast<unsigned>(r.status),
                    r.terminal_surface, r.primary_surface, r.secondary_surface, r.reflections,
                    r.weight, r.path_length_m, r.time_ns, r.position.x, r.position.y, r.position.z,
                    r.direction.x, r.direction.y, r.direction.z);
      }
    }
    return;
  }
  for (std::uint32_t mi = 0; mi < models.size(); ++mi) {
    std::array<std::uint32_t, kStatusCount> count{};
    for (std::uint64_t i = 0; i < n; ++i)
      ++count[static_cast<std::size_t>(trace(models[mi], i).status)];
    for (std::size_t s = 0; s < kStatusCount; ++s) {
      std::uint32_t want = 0;
      for (const GoldenCount &g : golden_counts)
        if (g.model == mi && g.status == s)
          want = g.count;
      CHECK(count[s] == want);
    }
    CHECK(count[static_cast<std::size_t>(Status::detected)] > 300);
  }
  for (const GoldenPhoton &g : golden_photons) {
    const TraceResult got = trace(models[g.model], g.id);
    CHECK(static_cast<std::uint32_t>(got.status) == g.status);
    CHECK(got.terminal_surface == g.terminal_surface && got.primary_surface == g.primary_surface &&
          got.secondary_surface == g.secondary_surface && got.reflections == g.reflections);
    CHECK(close(got.weight, g.weight) && close(got.path_length_m, g.path_length_m) &&
          close(got.time_ns, g.time_ns));
    CHECK(close(got.position, g.position) && close(got.direction, g.direction));
  }
}

// A block of photons that bounce on flat mirrors (through the hole and back, and from above): the
// results do not depend on the thread count, the pool, or the order of the photons.
void multi_bounce_invariance() {
  const auto m = flat_dual();
  constexpr std::size_t n = 20000;
  const RandomKey key(11);
  std::vector<double> position(3 * n), direction(3 * n), wavelength(n, 400.0), time(n, 0.0),
      weight(n, 1.0);
  std::vector<std::uint64_t> id(n);
  for (std::size_t i = 0; i < n; ++i) {
    const auto u = uniform4(key, i, Stream::source);
    const bool from_below = i % 2 == 1;
    const double x = 2.5 * (u[0] - 0.5), y = 0.5 * (u[1] - 0.5);
    const double k = 0.3 * (u[2] - 0.5);
    const Ray r = from_below ? Ray{.origin = {x, y, -5.0}, .direction = normalized({k, 0.0, 1.0})}
                             : Ray{.origin = {x, y, 20.0}, .direction = normalized({k, 0.0, -1.0})};
    id[i] = i;
    position[3 * i] = r.origin.x;
    position[3 * i + 1] = r.origin.y;
    position[3 * i + 2] = r.origin.z;
    direction[3 * i] = r.direction.x;
    direction[3 * i + 1] = r.direction.y;
    direction[3 * i + 2] = r.direction.z;
  }
  // Reversed copies of the input.
  std::vector<double> rpos(3 * n), rdir(3 * n);
  std::vector<std::uint64_t> rid(n);
  for (std::size_t j = 0; j < n; ++j) {
    const std::size_t i = n - 1 - j;
    rid[j] = id[i];
    for (int c = 0; c < 3; ++c) {
      rpos[3 * j + c] = position[3 * i + c];
      rdir[3 * j + c] = direction[3 * i + c];
    }
  }
  struct Out {
    std::vector<std::uint8_t> status;
    std::vector<std::uint32_t> terminal;
    std::vector<double> pos, dir, path, t, w;
    explicit Out(std::size_t k)
        : status(k), terminal(k), pos(3 * k), dir(3 * k), path(k), t(k), w(k) {}
    ResultBlock block() {
      ResultBlock b;
      b.status = status.data();
      b.terminal_surface = terminal.data();
      b.position = pos.data();
      b.direction = dir.data();
      b.path_length_m = path.data();
      b.time_ns = t.data();
      b.weight = w.data();
      return b;
    }
  };
  const PhotonBlock in{.position = position.data(),
                       .direction = direction.data(),
                       .wavelength_nm = wavelength.data(),
                       .time_ns = time.data(),
                       .weight = weight.data(),
                       .photon_id = id.data(),
                       .size = n};
  const PhotonBlock reversed_block{.position = rpos.data(),
                                   .direction = rdir.data(),
                                   .wavelength_nm = wavelength.data(),
                                   .time_ns = time.data(),
                                   .weight = weight.data(),
                                   .photon_id = rid.data(),
                                   .size = n};
  Out one(n);
  trace_block(m, in, one.block(), 11, true, 1);
  std::array<std::size_t, kStatusCount> counts{};
  for (std::size_t i = 0; i < n; ++i)
    ++counts[one.status[i]];
  CHECK(counts[static_cast<std::size_t>(Status::missed_secondary)] > 0);
  CHECK(counts[static_cast<std::size_t>(Status::bounce_limit)] +
            counts[static_cast<std::size_t>(Status::missed_focal_surface)] >
        0);
  const auto same = [](const std::vector<double> &a, const std::vector<double> &b) {
    return std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
  };
  for (const unsigned threads : {4U, 8U}) {
    Out many(n);
    trace_block(m, in, many.block(), 11, true, threads);
    CHECK(one.status == many.status && one.terminal == many.terminal && same(one.pos, many.pos) &&
          same(one.dir, many.dir) && same(one.path, many.path) && same(one.w, many.w));
    ThreadPool pool(threads);
    Out pooled(n);
    trace_block(m, in, pooled.block(), 11, true, pool);
    CHECK(one.status == pooled.status && one.terminal == pooled.terminal &&
          same(one.pos, pooled.pos) && same(one.dir, pooled.dir) && same(one.path, pooled.path));
  }
  // Reversed input: row j of the reversed run is photon n - 1 - j of the forward run.
  Out reversed(n);
  trace_block(m, reversed_block, reversed.block(), 11, true, 3);
  Out mirrored(n);
  for (std::size_t j = 0; j < n; ++j) {
    const std::size_t i = n - 1 - j;
    mirrored.status[j] = one.status[i];
    mirrored.terminal[j] = one.terminal[i];
    mirrored.path[j] = one.path[i];
    mirrored.w[j] = one.w[i];
    for (int c = 0; c < 3; ++c) {
      mirrored.pos[3 * j + c] = one.pos[3 * i + c];
      mirrored.dir[3 * j + c] = one.dir[3 * i + c];
    }
  }
  CHECK(mirrored.status == reversed.status && mirrored.terminal == reversed.terminal &&
        same(mirrored.pos, reversed.pos) && same(mirrored.dir, reversed.dir) &&
        same(mirrored.path, reversed.path) && same(mirrored.w, reversed.w));
}

// The asphere prefilter never rejects a ray that hits (random rays, an asphere with a non-zero
// first coefficient so that the band must be centred on the sag at the axis), and a ray that starts
// on the surface and satisfies single_crossing meets the surface nowhere else.
void asphere_prefilter() {
  const Asphere a = prepared(Asphere{.id = 5,
                                     .vertex_z = 1.5,
                                     .inner_radius = 0.5,
                                     .outer_radius = 2.0,
                                     .scale = 1.0,
                                     .coefficients = {0.3, 0.08, -0.02}});
  const RandomKey key(13);
  std::size_t hits = 0, skipped = 0, crossings = 0;
  for (std::uint64_t i = 0; i < 40000; ++i) {
    const auto u = uniform4(key, i, Stream::source);
    const Vec3 origin{6.0 * (u[0] - 0.5), 6.0 * (u[1] - 0.5), 1.5 + 4.0 * (u[2] - 0.5)};
    const Ray ray{.origin = origin,
                  .direction = normalized({4.0 * (u[3] - 0.5), 4.0 * (u[2] - 0.5), u[1] - 0.5})};
    bool failed = false;
    const auto hit = a.intersect(ray, kMinDistanceM, [](const Vec3 &) { return true; }, failed);
    if (hit) {
      ++hits;
      CHECK(a.may_meet(ray, kMinDistanceM));
    } else if (!a.may_meet(ray, kMinDistanceM)) {
      ++skipped;
    }
    // A point on the surface (inside the annulus) and a direction that crosses the surface once.
    const double r = 0.5 + 1.5 * u[0], phi = 6.283185307179586 * u[1];
    const Vec3 on{r * std::cos(phi), r * std::sin(phi), a.sag(r)};
    const Ray leaving{.origin = on,
                      .direction = normalized({0.5 * (u[2] - 0.5), 0.5 * (u[3] - 0.5), 1.0})};
    if (a.single_crossing(leaving.direction)) {
      ++crossings;
      bool failed2 = false;
      CHECK(!a.intersect(leaving, kMinDistanceM, [](const Vec3 &) { return true; }, failed2));
    }
  }
  CHECK(hits > 1000 && skipped > 1000 && crossings > 1000);
}

void rigid_segment_alignment() {
  Mirror mirror;
  mirror.asphere = prepared(Asphere{.id = 10,
                                    .vertex_z = 0.0,
                                    .inner_radius = 0.0,
                                    .outer_radius = 2.0,
                                    .scale = 1.0,
                                    .coefficients = {0.0}});
  Segment segment;
  segment.id = 11;
  segment.shape = Segment::Shape::circle;
  segment.half_width = 0.5;
  segment.alignment.translation = {1.0, 0.0, 0.0};
  segment.alignment.enabled = true;
  mirror.segments.push_back(segment);
  mirror.segment_frames.push_back(segment.tangent_frame(*mirror.asphere));
  mirror.segment_grid = SegmentGrid(mirror.segments, mirror.segment_frames, *mirror.asphere);
  bool failed = false;
  // The box test of an aligned segment (in its own frame): a ray over the footprint passes, a ray
  // far from it is rejected without a surface solve.
  const auto &flat_asphere = *mirror.asphere;
  const auto &box = mirror.segment_grid.box(0);
  CHECK(flat_asphere.may_meet_box({{0.1, 0.0, 2.0}, {0.0, 0.0, -1.0}}, kMinDistanceM, box));
  CHECK(!flat_asphere.may_meet_box({{1.5, 0.0, 2.0}, {0.0, 0.0, -1.0}}, kMinDistanceM, box));
  CHECK(!flat_asphere.may_meet_box({{0.1, 0.0, 2.0}, {0.0, 0.0, 1.0}}, kMinDistanceM, box));
  const Ray ray{.origin = {1.4, 0.0, 2.0}, .direction = {0.0, 0.0, -1.0}};
  const auto hit = detail::intersect_mirror(mirror, ray, failed);
  CHECK(!failed && hit.has_value());
  if (hit) {
    CHECK(hit->hit.id == 11);
    CHECK_NEAR(hit->hit.t, 2.0, 1e-12);
    CHECK_NEAR(hit->hit.point.x, 1.4, 1e-12);
    CHECK_NEAR(hit->hit.point.z, 0.0, 1e-12);
    CHECK_NEAR(hit->hit.normal.z, 1.0, 1e-12);
  }
  const double angle = 0.1;
  mirror.segments[0].alignment.rotation = {std::cos(angle),  0.0, std::sin(angle), 0.0, 1.0, 0.0,
                                           -std::sin(angle), 0.0, std::cos(angle)};
  const auto tilted = detail::intersect_mirror(mirror, ray, failed);
  CHECK(!failed && tilted.has_value());
  if (tilted) {
    CHECK_NEAR(tilted->hit.normal.x, std::sin(angle), 1e-12);
    CHECK_NEAR(tilted->hit.normal.z, std::cos(angle), 1e-12);
    CHECK(tilted->hit.point.z < 0.0);
  }

  OpticalModel moved_mirror = single_facet(10.0, 0.5);
  moved_mirror.primary.alignment.translation = {1.0, 0.0, 0.0};
  moved_mirror.primary.alignment.enabled = true;
  const auto mirror_hit = shoot(moved_mirror, {1.0, 0.0, 2.0}, {0, 0, -1});
  CHECK(mirror_hit.status == Status::detected);

  OpticalModel moved_focal;
  moved_focal.focal_surface = {2, 0.0, std::nullopt};
  moved_focal.focal_surface.alignment.translation = {0.0, 0.0, 1.0};
  moved_focal.focal_surface.alignment.enabled = true;
  const auto focal_hit =
      trace_photon(moved_focal, {{0, 0, 2}, {0, 0, -1}}, 400.0, 0.0, 1.0, 0, 1, {.direct = true});
  CHECK(focal_hit.status == Status::detected);
  CHECK_NEAR(focal_hit.position.z, 1.0, 1e-12);

  Mirror mapped_mirror;
  mapped_mirror.asphere = prepared(Asphere{.id = 12,
                                           .vertex_z = 0.0,
                                           .inner_radius = 0.0,
                                           .outer_radius = 2.0,
                                           .scale = 1.0,
                                           .coefficients = {0.0}});
  mapped_mirror.alignment.translation = {1.0, 0.0, 0.0};
  mapped_mirror.alignment.enabled = true;
  mapped_mirror.degradation = Map2D{.x_m = {-2.0, 2.0},
                                    .y_m = {-1.0, 1.0},
                                    .values = {0.0, 0.0, 1.0, 1.0},
                                    .zero_outside = false};
  const Ray map_ray{.origin = {1.5, 0.0, 2.0}, .direction = {0.0, 0.0, -1.0}};
  const auto mapped_hit = detail::intersect_mirror(mapped_mirror, map_ray, failed);
  CHECK(mapped_hit.has_value());
  if (mapped_hit)
    CHECK_NEAR(detail::mirror_response(mapped_mirror, *mapped_hit, 400.0, 0.0), 0.625, 1e-12);
}

void segment_figure_error_root_isolation() {
  const auto make_mirror = [](std::vector<Segment> segments, std::vector<double> coefficients) {
    Mirror mirror;
    mirror.asphere = prepared(Asphere{.id = 1,
                                      .vertex_z = 0.0,
                                      .inner_radius = 0.0,
                                      .outer_radius = 1.0,
                                      .scale = 1.0,
                                      .coefficients = std::move(coefficients)});
    mirror.segments = std::move(segments);
    for (const auto &segment : mirror.segments)
      mirror.segment_frames.push_back(segment.tangent_frame(*mirror.asphere));
    mirror.segment_grid = SegmentGrid(mirror.segments, mirror.segment_frames, *mirror.asphere);
    return mirror;
  };

  Segment circle;
  circle.id = 1;
  circle.shape = Segment::Shape::circle;
  circle.half_width = 0.5;
  circle.figure_error_m[0] = 1e-6;
  circle.optics.reflectivity = Response{.wavelength_min_nm = 300.0,
                                        .wavelength_step_nm = 100.0,
                                        .wavelength_count = 1,
                                        .incidence_deg = {0.0},
                                        .values = {0.4}};
  Mirror mirror = make_mirror({circle}, {0.0});
  bool failed = false;
  const Ray axial{.origin = {0.1, 0.1, 1.0}, .direction = {0.0, 0.0, -1.0}};
  const auto hit = detail::intersect_mirror(mirror, axial, failed);
  CHECK(!failed && hit && hit->hit.id == circle.id);
  if (hit) {
    const auto error = mirror.segments[0].figure_error_at(mirror.segment_frames[0], hit->hit.point);
    CHECK_NEAR(hit->hit.point.z, error[0], 1e-12);
    CHECK_NEAR(detail::mirror_response(mirror, *hit, 400.0, 0.0), 0.4, 1e-14);
  }
  const Ray oblique{.origin = {0.1, 0.1, 1.0}, .direction = normalized({0.01, 0.0, -1.0})};
  const auto oblique_hit = detail::intersect_mirror(mirror, oblique, failed);
  CHECK(!failed && oblique_hit.has_value());
  if (oblique_hit) {
    const auto error =
        mirror.segments[0].figure_error_at(mirror.segment_frames[0], oblique_hit->hit.point);
    CHECK_NEAR(oblique_hit->hit.point.z, error[0], 1e-12);
  }
  CHECK(!detail::intersect_mirror(mirror, Ray{.origin = {0.8, 0.0, 1.0}, .direction = {0, 0, -1}},
                                  failed));
  CHECK(!failed);

  mirror.segments[0].figure_error_m = {};
  mirror.segments[0].residual_map = BicubicHeightMap{
      .x_m = {-0.5, -1.0 / 6.0, 1.0 / 6.0, 0.5},
      .y_m = {-0.5, -1.0 / 6.0, 1.0 / 6.0, 0.5},
      .values_m = {0.0, 0.6e-6, 1.4e-6, 2.0e-6, 0.9e-6, 1.5e-6, 2.3e-6, 2.9e-6, 2.1e-6, 2.7e-6,
                   3.5e-6, 4.1e-6, 3.0e-6, 3.6e-6, 4.4e-6, 5.0e-6}};
  const auto mapped_hit = detail::intersect_mirror(mirror, axial, failed);
  CHECK(!failed && mapped_hit.has_value());
  if (mapped_hit) {
    const auto error =
        mirror.segments[0].figure_error_at(mirror.segment_frames[0], mapped_hit->hit.point);
    CHECK_NEAR(mapped_hit->hit.point.z, error[0], 1e-12);
  }

  Segment left = circle, right = circle;
  left.id = 2;
  left.centre_x = -0.5;
  left.figure_error_m[0] = 2e-6;
  left.residual_map.reset();
  right.id = 3;
  right.centre_x = 0.5;
  right.figure_error_m[0] = -2e-6;
  right.residual_map.reset();
  Mirror seam = make_mirror({left, right}, {0.0});
  CHECK(!detail::intersect_mirror(
      seam, Ray{.origin = {-0.01, 0.0, 1.0}, .direction = normalized({0.01, 0.0, -1.0})}, failed));
  CHECK(failed);

  Segment polygon;
  polygon.id = 4;
  polygon.shape = Segment::Shape::polygon;
  polygon.half_width = 0.5;
  polygon.vertices = {{{-0.5, -0.5}}, {{0.5, -0.5}}, {{0.5, 0.5}}, {{-0.5, 0.5}}};
  polygon.figure_error_m[0] = 1e-6;
  Mirror polygon_mirror = make_mirror({polygon}, {0.0});
  const auto polygon_hit = detail::intersect_mirror(
      polygon_mirror, Ray{.origin = {0.1, 0.1, 1.0}, .direction = {0, 0, -1}}, failed);
  CHECK(!failed && polygon_hit.has_value());
  CHECK(!detail::intersect_mirror(polygon_mirror,
                                  Ray{.origin = {0.8, 0.1, 1.0}, .direction = {0, 0, -1}}, failed));
  CHECK(!failed);
  CHECK(!detail::intersect_mirror(
      polygon_mirror, Ray{.origin = {0.49, 0.1, 1.0}, .direction = normalized({0.01, 0, -1})},
      failed));
  CHECK(failed);

  Segment sector;
  sector.id = 5;
  sector.shape = Segment::Shape::annular_sector;
  sector.half_width = 0.5;
  sector.inner_radius = 0.2;
  sector.outer_radius = 0.5;
  sector.span = 1.5707963267948966;
  sector.figure_error_m[0] = 1e-6;
  Mirror sector_mirror = make_mirror({sector}, {0.0});
  const auto sector_hit = detail::intersect_mirror(
      sector_mirror, Ray{.origin = {0.3, 0.1, 1.0}, .direction = {0, 0, -1}}, failed);
  CHECK(!failed && sector_hit.has_value());
  CHECK(!detail::intersect_mirror(
      sector_mirror, Ray{.origin = {-0.3, 0.1, 1.0}, .direction = {0, 0, -1}}, failed));
  CHECK(!failed);
  CHECK(!detail::intersect_mirror(
      sector_mirror, Ray{.origin = {0.3, -0.2, 1.0}, .direction = normalized({0, 0.2, -1})},
      failed));
  CHECK(failed);

  Mirror folded = make_mirror({circle}, {0.0, 0.2});
  CHECK(!detail::intersect_mirror(
      folded, Ray{.origin = {0.1, 0.0, 1.0}, .direction = normalized({1.0, 0.0, -0.01})}, failed));
  CHECK(failed);
}

void aligned_facet_figure_error_and_element_response() {
  OpticalModel model = single_facet(10.0, 0.5);
  model.primary.alignment.translation = {0.4, -0.2, 0.03};
  model.primary.alignment.enabled = true;
  auto &facet = model.primary.facets[0];
  facet.figure_error_m[0] = 2e-6;
  facet.optics.reflectivity = Response{.wavelength_min_nm = 300.0,
                                       .wavelength_step_nm = 100.0,
                                       .wavelength_count = 1,
                                       .incidence_deg = {0.0},
                                       .values = {0.4}};

  bool failed = false;
  const Ray ray{.origin = {0.6, -0.2, 1.03}, .direction = {0.0, 0.0, -1.0}};
  const auto hit = detail::intersect_mirror(model.primary, ray, failed);
  CHECK(!failed && hit.has_value());
  if (!hit)
    return;
  const auto local_error = facet.figure_error({0.2, 0.0, 0.0});
  CHECK_NEAR(hit->hit.point.x, 0.6, 1e-12);
  CHECK_NEAR(hit->hit.point.y, -0.2, 1e-12);
  const double nominal_sag = facet.radius - std::sqrt(facet.radius * facet.radius - 0.2 * 0.2);
  CHECK_NEAR(hit->hit.point.z, 0.03 + nominal_sag + local_error[0], 1e-12);
  CHECK_NEAR(detail::mirror_response(model.primary, *hit, 400.0, 0.0), 0.4, 1e-14);
}

// The bunch unweighting is unbiased for photons whose weight exceeds the response bound, and its
// output weights are integers. The model:
// a dish of radius 0.5 with reflectivity 0.4 (the bound), and a focal asphere of extent 1 m. Upward
// bunches between r = 0.5 and 1 reach the focal asphere from below without a reflection (weight 1,
// above the bound, ratio 2.5, output weight 2 or 3); downward bunches with r < 0.4 reflect (weight
// 0.4, the bound). Over many seeds,
// the mean output weight is the exact sum of the traced weights, within statistical errors.
void bunch_unweighting_unbiased() {
  OpticalModel m = single_facet(10.0, 0.5);
  m.primary.reflectivity = Response{.wavelength_min_nm = 300.0,
                                    .wavelength_step_nm = 100.0,
                                    .wavelength_count = 3,
                                    .incidence_deg = {0.0},
                                    .values = {0.4, 0.4, 0.4}};
  m.focal_surface = {2, 10.0,
                     prepared(Asphere{.id = 2,
                                      .vertex_z = 10.0,
                                      .inner_radius = 0.0,
                                      .outer_radius = 1.0,
                                      .scale = 1.0,
                                      .coefficients = {0.0}})};
  constexpr std::size_t n = 2000;
  std::vector<float> x(n), y(n), cz(n), zero(n, 0.0F), one(n, 1.0F), nm(n, 400.0F);
  std::vector<std::uint64_t> id(n);
  std::vector<double> exact_ray_weight(n);
  double exact = 0.0;
  std::size_t direct = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto u = uniform4(RandomKey(21), i, Stream::source);
    const bool upward = i % 2 == 0;
    // Upward bunches on a square of side 2 (the annulus 0.5 < r < 1 is detected); downward bunches
    // inside r < 0.4 (the dish).
    x[i] = static_cast<float>(upward ? 2.0 * u[0] - 1.0 : 0.8 * (u[0] - 0.5));
    y[i] = static_cast<float>(upward ? 2.0 * u[1] - 1.0 : 0.8 * (u[1] - 0.5));
    cz[i] = upward ? 1.0F : -1.0F;
    id[i] = i;
    const double z = upward ? -5.0 : 20.0;
    const Ray ray{.origin = {static_cast<double>(x[i]), static_cast<double>(y[i]), z},
                  .direction = {0.0, 0.0, upward ? 1.0 : -1.0}};
    const auto r = trace_photon(m, ray, 400.0, 0.0, 1.0, i, 1,
                                {.incidence_angles = false, .from_below = upward});
    exact += r.weight;
    direct += upward && r.status == Status::detected;
    exact_ray_weight[i] = r.weight;
  }
  CHECK(direct > 200);
  CHECK(exact > 0.0);
  BunchFrame frame;
  frame.plane_z = 20.0;
  frame.lower_plane_z = -5.0;
  BunchBlock in{.x = x.data(),
                .y = y.data(),
                .cx = zero.data(),
                .cy = zero.data(),
                .time_ns = zero.data(),
                .zem = zero.data(),
                .size = one.data(),
                .wavelength_nm = nm.data(),
                .bunch_id = id.data(),
                .n = n,
                .cz = cz.data()};
  ThreadPool pool(1);
  constexpr int seeds = 300;
  std::vector<double> totals(seeds);
  for (int s = 0; s < seeds; ++s) {
    std::vector<double> weight(n), position(3 * n), direction(3 * n), time(n), wl(n);
    std::vector<std::uint64_t> index(n);
    std::vector<std::uint32_t> sub(n);
    const auto allocate = [&](std::size_t rows) {
      weight.assign(rows, 0.0);
      position.assign(3 * rows, 0.0);
      direction.assign(3 * rows, 0.0);
      time.assign(rows, 0.0);
      wl.assign(rows, 0.0);
      index.assign(rows, 0);
      sub.assign(rows, 0);
      return BunchResult{.position_m = position.data(),
                         .direction = direction.data(),
                         .time_ns = time.data(),
                         .weight = weight.data(),
                         .wavelength_nm = wl.data(),
                         .bunch_index = index.data(),
                         .sub_photon = sub.data(),
                         .path_m = nullptr};
    };
    const auto rows = trace_bunches(m, in, frame, BunchOptions{}, 100 + s, pool, allocate);
    double total = 0.0;
    for (std::size_t k = 0; k < rows; ++k) {
      CHECK(weight[k] == std::floor(weight[k]) && weight[k] >= 1.0);
      total += weight[k];
    }
    totals[s] = total;
  }
  double mean = 0.0;
  for (const double v : totals)
    mean += v / seeds;
  double variance = 0.0;
  for (const double v : totals)
    variance += (v - mean) * (v - mean) / (seeds - 1);
  const double pull = (mean - exact) / std::sqrt(variance / seeds);
  std::fprintf(stderr, "unweighting: exact %g mean %g pull %g\n", exact, mean, pull);
  CHECK(std::abs(pull) < 4.0);
}

} // namespace

void all_tests() {
  spherical_mirror();
  folded_dual_mirror();
  obscurer_legs();
  classify_losses_option();
  direct_photons();
  from_below_direct_matrix();
  camera_transmission_factor();
  responses_and_timing();
  per_element_optics();
  scatter_widths();
  scatter_shape();
  scatter_on_curved_facet();
  sub_photon_index();
  block_invariance();
  thread_pool();
  thread_pool_exceptions();
  bunch_option_validation();
  bunch_survivor_allocation();
  grazing_start_invariance();
  two_sided_facets();
  from_below_single_facet();
  from_below_tilted_facet();
  from_below_dual_mirror();
  from_below_obscurers();
  horizontal_photon_from_below_in_blocks();
  mixed_direction_bunches();
  bunch_direction_validation();
  tilted_telescope_from_behind();
  dual_through_hole();
  facing_flats_bounce_limit();
  camera_extent();
  sequential_regression();
  multi_bounce_invariance();
  asphere_prefilter();
  segment_figure_error_root_isolation();
  rigid_segment_alignment();
  aligned_facet_figure_error_and_element_response();
  bunch_unweighting_unbiased();
}

int main() { return run_checks(all_tests); }
