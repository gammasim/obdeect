#include "check.hpp"
#include "single_facet.hpp"

#include "obdeect/ray_tracing/trace.hpp"
#include <cmath>
#include <cstdio>
using namespace obdeect::ray_tracing;
namespace {
// A rigid displacement of the mirror and ray preserves the optical distance.
// Use Rodrigues rotations to construct the world ray independently of Alignment.
void aligned_mirror_hits() {
  const auto model = ray_tracing_fixtures::single_facet(10, 2);
  auto mirror = model.primary;
  for (int i = 0; i < 64; ++i) {
    const double a = i * 0.1;
    // Aim inside the aperture while varying the incidence angle and hit radius.
    const Vec3 target{std::sin(7 * a), 0.5 * std::cos(2 * a), 0};
    const Vec3 direction = normalized({std::sin(4 * a), 0.5 * std::cos(a), -1});
    const Ray ray{target - direction * 5.0, direction};
    bool failed = false;
    const auto local = detail::intersect_mirror(model.primary, ray, failed);
    CHECK(local && !failed);
    if (!local)
      return;
    const Vec3 axis = normalized({std::cos(3 * a), std::sin(3 * a), std::cos(5 * a)});
    const auto turn = [&](Vec3 v) { return detail::rotate(v, axis, a); };
    // Pin the sign of the angle independently of the matrix built below.
    const auto [u, v] = obdeect::stream::orthonormal_basis(axis);
    CHECK_NEAR(norm(turn(u) - (u * std::cos(a) + v * std::sin(a))), 0, 1e-14);
    CHECK_NEAR(norm(turn(axis) - axis), 0, 1e-14);
    const Vec3 x = turn({1, 0, 0}), y = turn({0, 1, 0}), z = turn({0, 0, 1});
    const Vec3 shift{2 * std::sin(a), -3 * std::cos(a), 1.25};
    mirror.alignment = {shift, {x.x, y.x, z.x, x.y, y.y, z.y, x.z, y.z, z.z}, true};
    const Ray world{turn(ray.origin) + shift, turn(ray.direction)};
    const auto moved = detail::intersect_mirror(mirror, world, failed);
    CHECK(moved && !failed);
    if (moved) {
      CHECK_NEAR(moved->hit.t, local->hit.t, 1e-13);
      CHECK_NEAR(norm(moved->hit.point - (turn(local->hit.point) + shift)), 0, 1e-13);
      CHECK_NEAR(norm(moved->hit.normal - turn(local->hit.normal)), 0, 1e-14);
      // Reflection reverses only the normal component, in either frame.
      const Vec3 n = moved->hit.normal;
      const Vec3 out = reflect(world.direction, n);
      CHECK_NEAR(dot(out, n), -dot(world.direction, n), 1e-14);
      CHECK_NEAR(norm(cross(out - world.direction, n)), 0, 1e-14);
    }
    if (check_failures) {
      std::fprintf(stderr, "mirror rotation case %d (angle %g rad)\n", i, a);
      return;
    }
  }
}

} // namespace
int main() { return run_checks(aligned_mirror_hits); }
