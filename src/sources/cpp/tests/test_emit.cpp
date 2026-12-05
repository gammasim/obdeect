#include "check.hpp"
#include "source_fixtures.hpp"

#include "obdeect/sources/emit.hpp"
#include "obdeect/sources/source.hpp"

#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

using namespace obdeect::sources;
using obdeect::stream::Column;

namespace {

using obdeect_test::accepts;

constexpr double inf = std::numeric_limits<double>::infinity();

// All photons of a test source, one array per column (rows dropped by emit are not stored).
struct Photons {
  std::array<std::vector<float>, obdeect::stream::n_columns> columns{};

  std::size_t rows() const { return columns[static_cast<std::size_t>(Column::x)].size(); }
  const std::vector<float> &operator[](Column c) const {
    return columns[static_cast<std::size_t>(c)];
  }
};

Photons emit_all(const Source &source, std::uint64_t seed, std::uint64_t n,
                 std::size_t chunk = 1 << 16, std::uint32_t event = 1,
                 std::uint32_t telescope = 2) {
  Photons all;
  obdeect::stream::PhotonChunk part;
  for (std::uint64_t first = 0; first < n; first += chunk) {
    const auto candidates = static_cast<std::size_t>(std::min<std::uint64_t>(chunk, n - first));
    const std::size_t rows = emit(source, seed, event, telescope, first, candidates, part);
    for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c) {
      if (!(source_columns & (std::uint32_t{1} << c)))
        continue;
      const auto &src = part.columns[c];
      all.columns[c].insert(all.columns[c].end(), src.begin(),
                            src.begin() + static_cast<std::ptrdiff_t>(rows));
    }
  }
  return all;
}

bool same_chunk(const Photons &a, const Photons &b) {
  if (a.rows() != b.rows())
    return false;
  for (std::uint32_t c = 0; c < obdeect::stream::n_columns; ++c)
    if (a.columns[c] != b.columns[c])
      return false;
  return true;
}

Vec3 position_of(const Photons &c, std::size_t i) {
  return {c[Column::x][i], c[Column::y][i], c[Column::z][i]};
}

Vec3 direction_of(const Photons &c, std::size_t i) {
  return {c[Column::cx][i], c[Column::cy][i], c[Column::cz][i]};
}

// Distance along the line from its start to photon i of c (the projection on the direction).
double along_line(const Line &l, const Photons &c, std::size_t i) {
  return dot(position_of(c, i) - l.start, l.direction);
}

// A line with a fixed or isotropic angular profile and a sphere (or no) target.
Source line_source(const Line &line, double photons, const Target &target = std::monostate{}) {
  Source s;
  s.photons = photons;
  s.geometry = line;
  s.target = target;
  return s;
}

// Line that passes 30 m from a sphere of radius 15 m at the origin, from z = 300 m down to 0.
Line sphere_line(const Angular &angular) {
  Line l;
  l.start = {30.0, 0.0, 300.0};
  l.direction = {0.0, 0.0, -1.0};
  l.length_m = 300.0;
  l.angular = angular;
  return l;
}

const SphereTarget sphere_15{.centre = {0.0, 0.0, 0.0}, .radius_m = 15.0};

// Distance from the sphere centre to the ray of photon i (infinite line, through the photon).
double ray_distance_to_centre(const Photons &c, std::size_t i, const SphereTarget &sphere) {
  const Vec3 to_centre = sphere.centre - position_of(c, i);
  const Vec3 d = direction_of(c, i);
  return norm(to_centre - d * dot(to_centre, d));
}

void line_fixed_angle_no_target() {
  // Cherenkov-like line with no target: every candidate is emitted at the cone angle, on the
  // segment, at time = pulse + s / (beta c); the spectrum follows 1/lambda^2.
  const double theta = 2.0 * pi / 180.0;
  Line l;
  l.start = {10.0, -5.0, 200.0};
  l.direction = normalised({0.2, -0.1, -1.0});
  l.length_m = 100.0;
  l.beta = 0.5;
  l.angular = FixedAngle{.u0 = 1.0 - std::cos(theta)};
  Source s = line_source(l, 2000.0);
  s.pulse = Fixed{.value = 5.0};
  s.spectrum = InverseSquare{.low = 300.0, .high = 600.0};
  const std::size_t n = 2000;
  const auto c = emit_all(s, 21, n);
  CHECK(c.rows() == n); // nothing is dropped without a target
  double sum_s = 0.0, s1 = 0.0, s2 = 0.0;
  for (std::size_t i = 0; i < c.rows(); ++i) {
    CHECK_NEAR(dot(direction_of(c, i), l.direction), std::cos(theta), 1e-6);
    const double along = along_line(l, c, i);
    CHECK(along >= -1e-3 && along <= l.length_m + 1e-3);
    CHECK(norm(position_of(c, i) - l.start - l.direction * along) < 1e-3);
    CHECK_NEAR(c[Column::t][i], 5.0 + along / (l.beta * speed_of_light_m_per_ns), 1e-3);
    CHECK(c[Column::w][i] == 1.0f);
    sum_s += along;
    const double wl = c[Column::wavelength][i];
    CHECK(wl >= 300.0 && wl <= 600.0);
    s1 += wl;
    s2 += wl * wl;
  }
  // Positions are uniform along the segment: mean L / 2 within 4 sigma.
  const double mean_s = sum_s / n, sd_s = std::sqrt(l.length_m * l.length_m / 12.0);
  CHECK(std::abs(mean_s - 0.5 * l.length_m) <= 4.0 * sd_s / std::sqrt(static_cast<double>(n)));
  // Wavelength moments of the 1/lambda^2 law within 4 sigma.
  const InverseSquare law{.low = 300.0, .high = 600.0};
  const double mean = s1 / n, var = s2 / n - mean * mean;
  CHECK(std::abs(mean - law.mean()) <= 4.0 * std::sqrt(law.variance() / n));
  CHECK(std::abs(var - law.variance()) <= 4.0 * law.variance() * std::sqrt(2.0 / n));
}

// Not inlined: with the cone type visible to the optimiser, GCC 15 reports the unused tabulated
// alternative of the angular variant as maybe-uninitialized when the profile is sampled.
[[gnu::noinline]] Point cone_point(double half_angle) {
  return Point{{0.0, 0.0, 100.0},
               normalised({0.01, 0.0, -1.0}),
               FilledCone{.u0 = 1.0 - std::cos(half_angle)}};
}

void point_disc_preparation_preserves_seeded_photons() {
  const DiscTarget disc{.centre = {0.0, 0.0, 0.0}, .normal = {0.0, 0.0, 1.0}, .radius_m = 2.0};
  for (const double half_angle : {0.01, 0.08}) {
    const Point point = cone_point(half_angle);
    const Source s{.geometry = point, .photons = 256.0, .target = disc};
    const Prepared prepared = prepare(s);
    const auto region = disc_region(point, disc);
    CHECK(region.disc_cone == (half_angle > 0.02));
    CHECK(prepared.point_disc_region.disc_cone == region.disc_cone);
    CHECK_NEAR(prepared.point_disc_region.u_cone, region.u_cone, 0.0);
    const Basis cone_basis = orthonormal_basis(region.disc_cone ? region.axis : point.axis);

    obdeect::stream::PhotonChunk chunk;
    emit_prepared(s, prepared, 17, 3, 5, 0, 256, chunk);
    for (std::uint64_t i = 0; i < 256; ++i) {
      Photon reference{};
      const Uniforms ud = philox_draw(17, 3, 5, i, Stream::direction);
      detail::sample_point_disc(point, disc, region, cone_basis, intensity_maximum(point.angular),
                                ud, 17, 3, 5, i, reference);
      const auto row = static_cast<std::size_t>(i);
      CHECK(chunk[Column::cx][row] == static_cast<float>(reference.direction.x));
      CHECK(chunk[Column::cy][row] == static_cast<float>(reference.direction.y));
      CHECK(chunk[Column::cz][row] == static_cast<float>(reference.direction.z));
    }
  }
}

void line_sphere_fixed_angle() {
  // Fixed-angle cone from a line that passes the sphere at the side: only candidates whose cone
  // hits the sphere are kept, each within R of the centre, with weight = arc fraction (half / pi)
  // over the reference (largest arc fraction of the scan, so weights are at most ~1).
  const Line l = sphere_line(FixedAngle{.u0 = 1.0 - std::cos(5.0 * pi / 180.0)});
  const double reference = line_reference_fraction(l, sphere_15);
  CHECK(reference > 0.0 && reference <= 1.0);
  const std::size_t n = 20000;
  // Candidates = expected_count = photons * reference.
  Source s = line_source(l, static_cast<double>(n) / reference, sphere_15);
  const auto c = emit_all(s, 22, n);
  CHECK(c.rows() <= n);
  CHECK(c.rows() > 0 && c.rows() < n); // some candidates miss the sphere
  double sum = 0.0, sum2 = 0.0;
  for (std::size_t i = 0; i < c.rows(); ++i) {
    CHECK(ray_distance_to_centre(c, i, sphere_15) <= sphere_15.radius_m + 1e-3);
    const double w = c[Column::w][i];
    CHECK(w > 0.0 && w <= 1.01); // the scan maximum may miss the true maximum slightly
    sum += w;
    sum2 += w * w;
  }
  const double expected = expected_weight(s);
  CHECK(expected > 0.0);
  CHECK(std::abs(sum - expected) <= 4.0 * std::sqrt(sum2));
}

void line_sphere_isotropic() {
  // Isotropic line with a sphere target: every candidate is kept, its cone covers the sphere,
  // and the weight is its sphere fraction over the largest one along the line.
  const Line l = sphere_line(Isotropic{});
  const double fraction_max = line_sphere_fraction_max(l, sphere_15);
  const std::size_t n = 20000;
  // Candidates = expected_count = photons * fraction_max.
  Source s = line_source(l, static_cast<double>(n) / fraction_max, sphere_15);
  const auto c = emit_all(s, 23, n);
  CHECK(c.rows() == n);
  double sum = 0.0, sum2 = 0.0;
  for (std::size_t i = 0; i < c.rows(); ++i) {
    CHECK(ray_distance_to_centre(c, i, sphere_15) <= sphere_15.radius_m + 1e-3);
    const double w = c[Column::w][i];
    CHECK(w > 0.0 && w <= 1.0);
    sum += w;
    sum2 += w * w;
  }
  const double expected = expected_weight(s);
  CHECK(std::abs(sum - expected) <= 4.0 * std::sqrt(sum2));
}

void line_sphere_missed_by_fixed_angle_line() {
  // A fixed-angle line whose cone never reaches the sphere has reference 0 and no expected photons;
  // emitting candidates anyway drops every row (no NaN weights from 0 / 0). (An isotropic line
  // always has a sphere fraction above zero: its 4 pi cap, so it cannot reach this guard.)
  Line l = sphere_line(FixedAngle{.u0 = 1.0 - std::cos(5.0 * pi / 180.0)});
  l.start = {100.0, 0.0, 300.0}; // 100 m from the axis of the sphere of radius 15 m
  const Source s = line_source(l, 1000.0, sphere_15);
  CHECK(line_reference(s) == 0.0);
  CHECK(expected_count(s) == 0.0);
  CHECK(expected_weight(s) == 0.0);
  const auto c = emit_all(s, 30, 500);
  CHECK(c.rows() == 0);
}

void line_profile() {
  // Triangular density on [0, 10] m with its peak at 2 m: mean (0 + 2 + 10) / 3 = 4 m and
  // P(s < 2 m) = 1 / 5.
  Line l;
  l.start = {0.0, 0.0, 100.0};
  l.direction = {0.0, 0.0, -1.0};
  l.length_m = 10.0;
  l.profile = LinearDensity({0.0, 2.0, 10.0}, {0.0, 1.0, 0.0});
  const std::size_t n = 20000;
  const auto c = emit_all(line_source(l, double(n)), 24, n);
  CHECK(c.rows() == n);
  double sum = 0.0;
  std::size_t below = 0;
  for (std::size_t i = 0; i < c.rows(); ++i) {
    const double along = along_line(l, c, i);
    CHECK(along >= -1e-3 && along <= 10.0 + 1e-3);
    sum += along;
    below += along < 2.0;
  }
  const double var = (0.0 + 4.0 + 100.0 - 20.0) / 18.0; // triangular variance
  CHECK(std::abs(sum / n - 4.0) <= 4.0 * std::sqrt(var / n));
  CHECK(std::abs(static_cast<double>(below) / n - 0.2) <= 4.0 * std::sqrt(0.16 / n));
}

void rows_independent_of_chunk() {
  // Dropped rows included: the same rows for chunks of 1000 and 65536 candidates.
  const std::size_t n = 5000;
  const Source fixed = line_source(sphere_line(FixedAngle{.u0 = 1.0 - std::cos(5.0 * pi / 180.0)}),
                                   double(n), sphere_15);
  const auto whole = emit_all(fixed, 25, n, 1 << 16);
  CHECK(whole.rows() > 0 && whole.rows() < n);
  CHECK(same_chunk(whole, emit_all(fixed, 25, n, 1000)));

  const Source iso = line_source(
      sphere_line(Isotropic{}),
      double(n) / line_sphere_fraction_max(sphere_line(Isotropic{}), sphere_15), sphere_15);
  const auto iso_whole = emit_all(iso, 25, n, 1 << 16);
  CHECK(iso_whole.rows() == n);
  CHECK(same_chunk(iso_whole, emit_all(iso, 25, n, 1000)));
}

void sky_background() {
  // Photons start on the sphere and travel inwards, within the view cone about the axis.
  SkyBackground b;
  b.centre = {0.0, 0.0, 100.0};
  b.radius_m = 500.0;
  b.axis = normalised({0.0, 0.2, -1.0});
  b.viewcone_deg = 10.0;
  Source s;
  s.photons = 5000.0;
  s.geometry = b;
  const auto c = emit_all(s, 26, 5000);
  CHECK(c.rows() == 5000);
  const double cos_cone = std::cos(b.viewcone_deg * pi / 180.0);
  for (std::size_t i = 0; i < c.rows(); ++i) {
    const Vec3 rel = position_of(c, i) - b.centre;
    CHECK_NEAR(norm(rel), b.radius_m, 1e-3);
    const Vec3 d = direction_of(c, i);
    CHECK_NEAR(norm(d), 1.0, 1e-6);
    CHECK(dot(d, b.axis) >= cos_cone - 1e-6);
    CHECK(dot(d, rel) / b.radius_m <= 1e-5); // travelling inwards
  }
}

void arc_matches_brute_force() {
  // Arc of a fixed cone from a point towards a sphere against brute force over the azimuth.
  const Vec3 start{20.0, -5.0, 1000.0};
  const Vec3 direction = normalised({-0.2, 0.1, -1.0});
  const double cos_theta = std::cos(19.0 * pi / 180.0);
  const SphereTarget sphere{.centre = {0.0, 0.0, 0.0}, .radius_m = 15.0};
  const double s = 400.0;
  const Vec3 point = start + direction * s;
  const Arc arc = detail::arc_towards(point, direction, cos_theta, sphere);
  const Basis b = orthonormal_basis(direction);
  const double sin_t = std::sin(std::acos(cos_theta));
  const std::size_t n = 200000;
  std::size_t hits = 0;
  const Vec3 to = normalised(sphere.centre - point);
  const double cos_alpha = std::sqrt(1.0 - std::pow(15.0 / norm(sphere.centre - point), 2));
  for (std::size_t k = 0; k < n; ++k) {
    const double phi = two_pi * (static_cast<double>(k) + 0.5) / n;
    const Vec3 e = direction * cos_theta + (b.e1 * std::cos(phi) + b.e2 * std::sin(phi)) * sin_t;
    hits += dot(e, to) > cos_alpha;
  }
  CHECK(arc.hit);
  CHECK_NEAR(arc.half / pi, static_cast<double>(hits) / n, 2e-5);
}

void arc_on_axis() {
  // Point on the axis above the sphere: all azimuths hit if the cone is inside asin(R / d).
  const Vec3 start{0.0, 0.0, 3000.0};
  const Vec3 down{0.0, 0.0, -1.0};
  const SphereTarget sphere{.centre = {0.0, 0.0, 0.0}, .radius_m = 15.0};
  const auto inside = detail::arc_towards(start, down, std::cos(0.2 * pi / 180.0), sphere);
  CHECK(inside.hit);
  CHECK_NEAR(inside.half, pi, 1e-12);
  CHECK(!detail::arc_towards(start, down, std::cos(1.0 * pi / 180.0), sphere).hit);
  // A point inside the sphere is hit in every direction.
  const auto within =
      detail::arc_towards({0.0, 0.0, 5.0}, down, std::cos(60.0 * pi / 180.0), sphere);
  CHECK(within.hit);
  CHECK_NEAR(within.half, pi, 1e-12);
}

void line_validation() {
  const auto base = [] {
    Line l;
    l.start = {0.0, 0.0, 100.0};
    l.length_m = 10.0;
    return line_source(l, 10.0);
  };
  CHECK(accepts([&] { validate(base()); }));
  Source bad = base();
  std::get<Line>(bad.geometry).length_m = 1e100;
  CHECK(throws_with([&] { validate(bad); }, "length"));
  bad = base();
  std::get<Line>(bad.geometry).start.x = 1e100;
  CHECK(throws_with([&] { validate(bad); }, "start"));
  bad = base();
  std::get<Line>(bad.geometry).direction = {0.0, 0.0, -2.0};
  CHECK(throws_with([&] { validate(bad); }, "direction"));
  bad = base();
  std::get<Line>(bad.geometry).beta = 1.5;
  CHECK(throws_with([&] { validate(bad); }, "beta"));
  bad = base();
  std::get<Line>(bad.geometry).profile = LinearDensity({0.0, 20.0}, {1.0, 1.0});
  CHECK(throws_with([&] { validate(bad); }, "profile")); // profile beyond the length
  bad = base();
  bad.target = DiscTarget{.centre = {0.0, 0.0, 0.0}, .normal = {0.0, 0.0, 1.0}, .radius_m = 2.0};
  CHECK(throws_with([&] { validate(bad); }, "takes no disc target")); // a line takes no disc target
  bad = base();
  std::get<Line>(bad.geometry).angular = Lambertian{};
  bad.target = sphere_15;
  CHECK(throws_with([&] { validate(bad); },
                    "needs a fixed angle or isotropic")); // sphere target needs fixed or isotropic
  // Photon counts above 2^53 are rejected, as for the other geometries.
  bad = base();
  bad.photons = 1e16;
  CHECK(throws_with([&] { validate(bad); }, "at most 2^53"));
  CHECK(throws_with([&] { (void)emit_all(bad, 1, 10); }, "at most 2^53"));
  bad.photons = 9007199254740992.0;
  CHECK(accepts([&] { validate(bad); }));
}

// Plane waves with start_distance_m: the start plane is perpendicular to towards_source at that
// distance from the disc centre (any direction), and for a vertical beam it is the plane z =
// start_z.
void plane_wave_start_distance() {
  const double c = speed_of_light_m_per_ns;
  const std::size_t n = 2000;

  // Horizontal beam from +x: every photon starts on the plane x = 30 with the disc's y and z,
  // moves along -x, and reaches the disc centre's perpendicular plane at t = 0.
  Source horizontal;
  horizontal.photons = static_cast<double>(n);
  horizontal.geometry = PlaneWave{.towards_source = {1.0, 0.0, 0.0},
                                  .distance_m = inf,
                                  .disc_radius_m = 2.0,
                                  .disc_z_m = 0.0,
                                  .start_z_m = std::nullopt,
                                  .start_distance_m = 30.0};
  CHECK(accepts([&] { validate(horizontal); }));
  const auto h = emit_all(horizontal, 5, n);
  CHECK(h.rows() == n);
  for (std::size_t i = 0; i < h.rows(); ++i) {
    CHECK_NEAR(h[Column::x][i], 30.0, 1e-4);
    CHECK(std::hypot(h[Column::y][i], h[Column::z][i]) <= 2.0 + 1e-4);
    CHECK_NEAR(h[Column::cx][i], -1.0, 1e-6);
    CHECK_NEAR(h[Column::cy][i], 0.0, 1e-6);
    CHECK_NEAR(h[Column::cz][i], 0.0, 1e-6);
    CHECK_NEAR(h[Column::t][i], -30.0 / c, 1e-4);
  }

  // Upward beam from below, towards_source = (0.6, 0, -0.8), start plane at distance 30 from the
  // disc centre: each start satisfies (X - C) . towards_source = 30, lies on the line to its
  // target, and the photon moves up along (-0.6, 0, 0.8).
  Source up;
  up.photons = static_cast<double>(n);
  const Vec3 towards = normalised({0.6, 0.0, -0.8});
  up.geometry = PlaneWave{.towards_source = towards,
                          .distance_m = inf,
                          .disc_radius_m = 2.0,
                          .disc_z_m = 0.0,
                          .start_z_m = std::nullopt,
                          .start_distance_m = 30.0};
  CHECK(accepts([&] { validate(up); }));
  const auto u = emit_all(up, 6, n);
  CHECK(u.rows() == n);
  for (std::size_t i = 0; i < u.rows(); ++i) {
    const Vec3 start{u[Column::x][i], u[Column::y][i], u[Column::z][i]};
    CHECK_NEAR(dot(start, towards), 30.0, 1e-4);
    CHECK_NEAR(u[Column::cz][i], 0.8, 1e-6);
    CHECK_NEAR(u[Column::cx][i], -0.6, 1e-6);
    CHECK_NEAR(u[Column::t][i], -30.0 / c, 1e-4);
  }

  // Vertical beam from above: start_distance = start_z - disc_z gives the same photons.
  Source by_z;
  by_z.photons = static_cast<double>(n);
  by_z.geometry = PlaneWave{.towards_source = {0.0, 0.0, 1.0},
                            .distance_m = inf,
                            .disc_radius_m = 5.0,
                            .disc_z_m = 1.5,
                            .start_z_m = 31.5,
                            .start_distance_m = std::nullopt};
  Source by_distance;
  by_distance.photons = static_cast<double>(n);
  by_distance.geometry = PlaneWave{.towards_source = {0.0, 0.0, 1.0},
                                   .distance_m = inf,
                                   .disc_radius_m = 5.0,
                                   .disc_z_m = 1.5,
                                   .start_z_m = std::nullopt,
                                   .start_distance_m = 30.0};
  const auto z = emit_all(by_z, 9, n);
  const auto d = emit_all(by_distance, 9, n);
  CHECK(z.rows() == d.rows());
  for (const Column column : {Column::x, Column::y, Column::z, Column::cx, Column::cy, Column::cz,
                              Column::t, Column::w}) {
    for (std::size_t i = 0; i < std::min(z.rows(), d.rows()); ++i)
      CHECK_NEAR(z[column][i], d[column][i], 1e-5);
  }

  // No start key: start_z_m = 0 (the same photons as an explicit 0).
  Source none;
  none.photons = static_cast<double>(n);
  none.geometry = PlaneWave{.towards_source = {0.0, 0.0, 1.0},
                            .distance_m = inf,
                            .disc_radius_m = 5.0,
                            .disc_z_m = 0.0,
                            .start_z_m = std::nullopt,
                            .start_distance_m = std::nullopt};
  Source zero = none;
  zero.geometry = PlaneWave{.towards_source = {0.0, 0.0, 1.0},
                            .distance_m = inf,
                            .disc_radius_m = 5.0,
                            .disc_z_m = 0.0,
                            .start_z_m = 0.0,
                            .start_distance_m = std::nullopt};
  const auto no_key = emit_all(none, 12, n);
  const auto zero_key = emit_all(zero, 12, n);
  CHECK(no_key.rows() == zero_key.rows() && no_key.rows() == n);
  for (const Column column : {Column::x, Column::y, Column::z, Column::cz, Column::t})
    for (std::size_t i = 0; i < std::min(no_key.rows(), zero_key.rows()); ++i)
      CHECK_NEAR(no_key[column][i], zero_key[column][i], 0.0);

  // Finite distance from above the beam's side: source at 100 m along towards = (0.6, 0, 0.8);
  // start plane 30 m from the centre (crossed by the rays): X . towards = 30 and time (|X - S| -
  // 100) / c. A start plane beyond the source (150 m) starts the photons at the source.
  const Vec3 towards_fin = normalised({0.6, 0.0, 0.8});
  const Vec3 source = towards_fin * 100.0;
  Source fin;
  fin.photons = static_cast<double>(n);
  fin.geometry = PlaneWave{.towards_source = towards_fin,
                           .distance_m = 100.0,
                           .disc_radius_m = 2.0,
                           .disc_z_m = 0.0,
                           .start_z_m = std::nullopt,
                           .start_distance_m = 30.0};
  const auto f = emit_all(fin, 3, n);
  CHECK(f.rows() == n);
  for (std::size_t i = 0; i < f.rows(); ++i) {
    const Vec3 start{f[Column::x][i], f[Column::y][i], f[Column::z][i]};
    CHECK_NEAR(dot(start, towards_fin), 30.0, 1e-3);
    CHECK_NEAR(f[Column::t][i], (norm(start - source) - 100.0) / c, 1e-3);
  }
  Source beyond = fin;
  beyond.geometry = PlaneWave{.towards_source = towards_fin,
                              .distance_m = 100.0,
                              .disc_radius_m = 2.0,
                              .disc_z_m = 0.0,
                              .start_z_m = std::nullopt,
                              .start_distance_m = 150.0};
  const auto b = emit_all(beyond, 3, 10);
  for (std::size_t i = 0; i < b.rows(); ++i) {
    CHECK_NEAR(b[Column::x][i], source.x, 1e-3);
    CHECK_NEAR(b[Column::z][i], source.z, 1e-3);
    CHECK_NEAR(b[Column::t][i], -100.0 / c, 1e-4);
  }
}

// Gaussian table of a point: intensity exp(-|theta - centre|^2 / (2 sigma^2)) on 1 deg nodes in
// [-range, range] (degrees) about the axis; the centre and the range are in degrees.
AngularTable2D gaussian_table_2d(double sigma_deg, double cx_deg, double cy_deg, double range_deg) {
  const double sigma = sigma_deg * pi / 180.0;
  const double cx = cx_deg * pi / 180.0, cy = cy_deg * pi / 180.0;
  std::vector<double> nodes_x, nodes_y, values;
  const int n = static_cast<int>(2.0 * range_deg) + 1;
  for (int i = 0; i < n; ++i) {
    nodes_x.push_back((-range_deg + i) * pi / 180.0);
    nodes_y.push_back((-range_deg + i) * pi / 180.0);
  }
  for (const double y : nodes_y)
    for (const double x : nodes_x)
      values.push_back(
          std::exp(-((x - cx) * (x - cx) + (y - cy) * (y - cy)) / (2.0 * sigma * sigma)));
  return AngularTable2D(nodes_x, nodes_y, values);
}

// Mean and variance of theta_x and theta_y under the table density (density() per unit of
// theta), by midpoint quadrature over the grid: {mean x, variance x, mean y, variance y}.
std::array<double, 4> expected_offsets(const AngularTable2D &t) {
  const double x0 = t.nodes_x().front(), x1 = t.nodes_x().back();
  const double y0 = t.nodes_y().front(), y1 = t.nodes_y().back();
  constexpr int m = 600;
  double w = 0.0, sx = 0.0, sxx = 0.0, sy = 0.0, syy = 0.0;
  for (int i = 0; i < m; ++i) {
    const double tx = x0 + (x1 - x0) * (i + 0.5) / m;
    for (int j = 0; j < m; ++j) {
      const double ty = y0 + (y1 - y0) * (j + 0.5) / m;
      const double f = t.density(tx, ty);
      w += f;
      sx += f * tx;
      sxx += f * tx * tx;
      sy += f * ty;
      syy += f * ty * ty;
    }
  }
  const double mx = sx / w, my = sy / w;
  return {mx, sxx / w - mx * mx, my, syy / w - my * my};
}

// Offsets (theta_x, theta_y) of emitted photons about the axis: direction = axis + tan(theta_x) e1
// + tan(theta_y) e2 (normalised), so theta_x = atan((d . e1) / (d . axis)).
std::array<std::vector<double>, 2> offsets_of(const Photons &c, const Vec3 &axis) {
  const Basis basis = table_basis(axis);
  std::array<std::vector<double>, 2> out;
  for (std::size_t i = 0; i < c.rows(); ++i) {
    const Vec3 d = direction_of(c, i);
    const double along = dot(d, axis);
    out[0].push_back(std::atan(dot(d, basis.e1) / along));
    out[1].push_back(std::atan(dot(d, basis.e2) / along));
  }
  return out;
}

// Sample mean and variance of x.
std::pair<double, double> mean_variance(const std::vector<double> &x) {
  double s = 0.0, s2 = 0.0;
  for (const double v : x) {
    s += v;
    s2 += v * v;
  }
  const double m = s / static_cast<double>(x.size());
  return {m, s2 / static_cast<double>(x.size()) - m * m};
}

// Sample statistics of a table_2d point against the quadrature of its density (five standard
// errors for the mean; five times the standard error of a Gaussian variance for the variance).
void check_table_2d_statistics(const Vec3 &axis, const AngularTable2D &table, std::uint64_t n) {
  Source s;
  s.photons = static_cast<double>(n);
  s.geometry = PointTable2D{.position = {0.0, 0.0, 100.0}, .axis = axis, .table = table};
  const Photons c = emit_all(s, 17, n);
  CHECK(c.rows() == n);
  const auto expected = expected_offsets(table);
  const auto offsets = offsets_of(c, axis);
  for (int k = 0; k < 2; ++k) {
    const auto [mean, variance] = mean_variance(offsets[static_cast<std::size_t>(k)]);
    const double e_mean = expected[static_cast<std::size_t>(2 * k)];
    const double e_variance = expected[static_cast<std::size_t>(2 * k + 1)];
    std::fprintf(stderr,
                 "table_2d axis (%g %g %g) axis %d: mean %.6g (expected %.6g), variance "
                 "%.6g (expected %.6g)\n",
                 axis.x, axis.y, axis.z, k, mean, e_mean, variance, e_variance);
    CHECK(std::abs(mean - e_mean) <= 5.0 * std::sqrt(e_variance / static_cast<double>(n)));
    CHECK(std::abs(variance - e_variance) <=
          5.0 * e_variance * std::sqrt(2.0 / static_cast<double>(n)));
  }
}

// The basis of table_basis is orthonormal and right-handed with the axis; the z axis gives x and y.
void table_basis_frame() {
  const Basis z = table_basis({0.0, 0.0, 1.0});
  CHECK_NEAR(z.e1.x, 1.0, 1e-15);
  CHECK_NEAR(z.e2.y, 1.0, 1e-15);
  CHECK_NEAR(norm(z.e1 - Vec3{1.0, 0.0, 0.0}) + norm(z.e2 - Vec3{0.0, 1.0, 0.0}), 0.0, 1e-15);
  for (const Vec3 axis : {normalised({1.0, 0.0, 0.0}), normalised({0.3, -0.4, 0.8}),
                          normalised({0.0, 0.9, -0.1}), normalised({0.0, 0.0, -1.0})}) {
    const Basis b = table_basis(axis);
    CHECK(is_unit(b.e1) && is_unit(b.e2));
    CHECK_NEAR(dot(b.e1, axis), 0.0, 1e-12);
    CHECK_NEAR(dot(b.e2, axis), 0.0, 1e-12);
    CHECK_NEAR(dot(b.e1, b.e2), 0.0, 1e-12);
    CHECK_NEAR(dot(cross(b.e1, b.e2), axis), 1.0, 1e-12);
  }
}

// Distribution of a 2-D table: the z axis, a tilted axis and two axes other than z give the
// statistics of their own frame (the table is in the frame of table_basis(axis)).
void table_2d_statistics() {
  const AngularTable2D gaussian = gaussian_table_2d(3.0, 2.0, -1.0, 12.0);
  check_table_2d_statistics({0.0, 0.0, 1.0}, gaussian, 200000);
  check_table_2d_statistics(normalised({1.0, 0.0, 0.0}), gaussian, 200000);
  check_table_2d_statistics(normalised({0.3, -0.4, 0.8}), gaussian, 200000);
  check_table_2d_statistics({0.0, 0.0, -1.0}, gaussian, 200000);
  // Gaussian reference (the solid-angle factor is 1 - O(sigma^2), so the table's variance is the
  // Gaussian sigma^2 to a few 1e-3 at 3 deg).
  const auto expected = expected_offsets(gaussian);
  CHECK_NEAR(expected[1], std::pow(3.0 * pi / 180.0, 2), 0.02 * std::pow(3.0 * pi / 180.0, 2));
  // The mean follows the centre to within the solid-angle factor (a shift of order sigma^2, about
  // 2e-4 rad here).
  CHECK_NEAR(expected[0], 2.0 * pi / 180.0, 5e-4);
  CHECK_NEAR(expected[2], -1.0 * pi / 180.0, 5e-4);
}

// Deterministic: a fixed seed gives the same photons, whatever the chunk size.
void table_2d_deterministic() {
  Source s;
  s.photons = 5000.0;
  s.geometry = PointTable2D{.position = {0.0, 0.0, 100.0},
                            .axis = normalised({0.2, 0.1, -1.0}),
                            .table = gaussian_table_2d(2.0, 0.0, 0.0, 8.0)};
  const Photons a = emit_all(s, 9, 5000, 1000);
  const Photons b = emit_all(s, 9, 5000, 65536);
  const Photons c = emit_all(s, 10, 5000, 65536);
  CHECK(same_chunk(a, b));
  CHECK(!same_chunk(a, c));
  for (std::size_t i = 0; i < a.rows(); ++i)
    CHECK_NEAR(norm(direction_of(a, i)), 1.0, 1e-6);
}

// Validation of a table_2d point (the table itself is validated by AngularTable2D).
void table_2d_validation() {
  const AngularTable2D table = gaussian_table_2d(3.0, 0.0, 0.0, 6.0);
  Source s;
  s.photons = 10.0;
  s.geometry =
      PointTable2D{.position = {0.0, 0.0, 100.0}, .axis = {0.0, 0.0, -1.0}, .table = table};
  CHECK(accepts([&] { validate(s); }));
  Source disc = s;
  disc.target = DiscTarget{.centre = {0.0, 0.0, 0.0}, .normal = {0.0, 0.0, 1.0}, .radius_m = 1.0};
  CHECK(throws_with([&] { validate(disc); }, "takes no target"));
  Source sphere = s;
  sphere.target = SphereTarget{.centre = {0.0, 0.0, 0.0}, .radius_m = 1.0};
  CHECK(throws_with([&] { validate(sphere); }, "takes no target"));
  Source empty = s;
  empty.geometry = PointTable2D{.position = {0.0, 0.0, 100.0}, .axis = {0.0, 0.0, -1.0}};
  CHECK(throws_with([&] { validate(empty); }, "table is empty"));
  Source tilted = s;
  tilted.geometry =
      PointTable2D{.position = {0.0, 0.0, 100.0}, .axis = {0.0, 0.0, -2.0}, .table = table};
  CHECK(throws_with([&] { validate(tilted); }, "unit vector"));
}

} // namespace

int main() {
  return run_checks([] {
    line_fixed_angle_no_target();
    point_disc_preparation_preserves_seeded_photons();
    line_sphere_fixed_angle();
    line_sphere_isotropic();
    line_sphere_missed_by_fixed_angle_line();
    line_profile();
    rows_independent_of_chunk();
    sky_background();
    arc_matches_brute_force();
    arc_on_axis();
    line_validation();
    plane_wave_start_distance();
    table_basis_frame();
    table_2d_statistics();
    table_2d_deterministic();
    table_2d_validation();
  });
}
