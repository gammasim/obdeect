// Properties of the shared direction kernels, in both supported precisions.
#include "check.hpp"
#include "obdeect/stream/vec3.hpp"

#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <numbers>

using namespace obdeect::stream;

namespace {
template <class T> void check_axis(BasicVec3<T> v, T theta, T phi) {
  constexpr T tol = 16 * std::numeric_limits<T>::epsilon();
  const auto n = normalised(v);
  // Independent length and sign reference, including non-unit inputs.
  const T length = std::hypot(v.x, v.y, v.z);
  CHECK_NEAR(n.x, v.x / length, tol);
  CHECK_NEAR(n.y, v.y / length, tol);
  CHECK_NEAR(n.z, v.z / length, tol);

  const auto basis = orthonormal_basis(n);
  const auto [u, w] = basis;
  CHECK_NEAR(norm(u), 1, tol);
  CHECK_NEAR(norm(w), 1, tol);
  CHECK_NEAR(dot(u, w), 0, tol);
  CHECK_NEAR(dot(n, u), 0, tol);
  CHECK_NEAR(dot(n, w), 0, tol);
  // An independent determinant catches a reversed cross product even when
  // both the basis construction and the handedness check use the same kernel.
  const T det =
      u.x * (w.y * n.z - w.z * n.y) + u.y * (w.z * n.x - w.x * n.z) + u.z * (w.x * n.y - w.y * n.x);
  CHECK_NEAR(det, 1, tol);

  // Recover the signed components without dividing by sin(theta) at the poles.
  const auto d = direction_about(n, basis, std::cos(theta), std::sin(theta), phi);
  CHECK_NEAR(norm(d), 1, tol);
  CHECK_NEAR(dot(d, n), std::cos(theta), tol);
  CHECK_NEAR(dot(d, u), std::sin(theta) * std::cos(phi), tol);
  CHECK_NEAR(dot(d, w), std::sin(theta) * std::sin(phi), tol);
  if (check_failures)
    std::fprintf(stderr, "scalar bytes=%zu axis=(%g,%g,%g) theta=%g phi=%g\n", sizeof(T),
                 double(v.x), double(v.y), double(v.z), double(theta), double(phi));
}

template <class T> void directions() {
  constexpr T pi = std::numbers::pi_v<T>;
  // Cartesian poles and both sides of the basis helper switch at |nx| = 0.9.
  for (T sign : {T{-1}, T{1}}) {
    for (T theta : {T{0}, pi / 2, pi}) {
      check_axis<T>({sign, 0, 0}, theta, 0);
      check_axis<T>({0, sign, 0}, theta, pi / 2);
      check_axis<T>({0, 0, sign}, theta, -pi / 2);
      for (T x : {T{0.89999}, T{0.90001}})
        check_axis<T>({sign * x, std::sqrt(1 - x * x), 0}, theta, pi / 4);
    }
  }
  // Sweep the sphere in equal z steps with a golden-angle azimuth. Vary the
  // vector length independently over 41 powers of two.
  for (int i = 0; i < 257 && !check_failures; ++i) {
    const T z = T(2 * i - 256) / 257;
    const T r = std::sqrt(1 - z * z);
    const T a = T(i) * pi * (3 - std::sqrt(T{5}));
    const BasicVec3<T> axis{r * std::cos(a), r * std::sin(a), z};
    check_axis(axis * std::ldexp(T{1}, i % 41 - 20), pi * T((i * 73) % 257) / 256,
               pi * T((i * 97) % 257 - 128) / 64);
  }
}
} // namespace

int main() {
  return run_checks([] {
    directions<float>();
    directions<double>();
  });
}
