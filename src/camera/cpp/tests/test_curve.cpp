#include "check.hpp"

#include "obdeect/camera/curve.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

using namespace obdeect::camera;

int main() {
  return run_checks([] {
    // Fewer than four nodes: the spline is the linear curve, and area() is the trapezoid rule.
    {
      const SplineCurve linear(Curve{.x = {0.0, 1.0, 3.0}, .y = {0.0, 2.0, 2.0}});
      CHECK_NEAR(linear.area(), 0.5 * (0.0 + 2.0) * 1.0 + 0.5 * (2.0 + 2.0) * 2.0, 1e-12);
      CHECK_NEAR(linear.area(), 5.0, 1e-12);
      const SplineCurve delta(Curve{.x = {0.999, 1.0, 1.001}, .y = {0.0, 1.0, 0.0}});
      CHECK_NEAR(delta.area(), 0.001, 1e-12);
    }

    // A constant table is reproduced exactly by the clamped spline: area = height x width.
    {
      const SplineCurve flat(Curve{.x = {0.0, 1.0, 2.0, 3.0, 4.0}, .y = {2.0, 2.0, 2.0, 2.0, 2.0}});
      CHECK_NEAR(flat.area(), 8.0, 1e-12);
      CHECK_NEAR(flat.at(2.5), 2.0, 1e-12);
    }

    // The spline interpolates its nodes. Its pieces are cubic, so Simpson's rule on each interval
    // (exact for cubics) gives the integral of at() independently of area().
    {
      const Curve nodes{.x = {0.0, 0.5, 1.5, 2.0, 3.5, 4.0}, .y = {0.0, 0.3, 1.2, 0.8, 0.1, 0.0}};
      const SplineCurve spline(nodes);
      for (std::size_t i = 0; i < nodes.x.size(); ++i) {
        CHECK_NEAR(spline.at(nodes.x[i]), nodes.y[i], 1e-12);
      }
      double simpson = 0.0;
      for (std::size_t i = 0; i + 1 < nodes.x.size(); ++i) {
        const double a = nodes.x[i];
        const double b = nodes.x[i + 1];
        const double mid = 0.5 * (a + b);
        simpson += (b - a) / 6.0 * (spline.at(a) + 4.0 * spline.at(mid) + spline.at(b));
      }
      CHECK_NEAR(spline.area(), simpson, 1e-10);
      // The spline area differs from the trapezoid rule through the same nodes (it is curved).
      double trapezoid = 0.0;
      for (std::size_t i = 0; i + 1 < nodes.x.size(); ++i) {
        trapezoid += 0.5 * (nodes.y[i] + nodes.y[i + 1]) * (nodes.x[i + 1] - nodes.x[i]);
      }
      CHECK(std::abs(spline.area() - trapezoid) > 1e-3);
    }

    // Zero outside the nodes: area() is over the nodes only.
    {
      const SplineCurve shifted(Curve{.x = {10.0, 11.0, 12.0, 13.0}, .y = {1.0, 1.0, 1.0, 1.0}});
      CHECK_NEAR(shifted.area(), 3.0, 1e-12);
      CHECK_NEAR(shifted.at(9.5), 0.0, 0.0);
    }
  });
}
