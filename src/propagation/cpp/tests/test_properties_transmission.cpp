// Splitting a straight path leaves its total transmission unchanged.
#include "check.hpp"

#include "obdeect/propagation/transmission.hpp"

#include <cmath>
#include <cstdio>

using namespace obdeect::propagation;

int main() {
  return run_checks([] {
    const TransmissionTable table("# H2= 2.000, H1= 3.000 5.000\n400 0.3 1.2\n", 2000.0,
                                  WavelengthInterpolation::floor);
    for (double mass : {1., 1.3, 2., 4.}) {
      // The tabulated optical depth at 5 km anchors the absolute scale.
      const double full = table.transmission(400., 5000., mass);
      CHECK_NEAR(full, std::exp(-1.2 * mass), 1e-14);
      double previous = 1.;
      for (int i = 0; i <= 60; ++i) {
        const double split = 2000. + 50. * i;
        const double depth = table.optical_depth(400., split);
        const double lower = table.transmission(400., split, mass);
        const double upper = table.transmission2(400., 5000., mass, depth, 0.);
        CHECK(lower > 0. && lower <= previous);
        CHECK(upper > 0. && upper <= 1.);
        CHECK_NEAR(lower * upper, full, 1e-14);
        if (check_failures) {
          std::fprintf(stderr, "airmass=%g split=%g m\n", mass, split);
          return;
        }
        previous = lower;
      }
    }
  });
}
