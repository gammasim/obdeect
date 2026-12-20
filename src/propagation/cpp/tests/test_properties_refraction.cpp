#include "check.hpp"
#include "obdeect/propagation/profile.hpp"
#include "obdeect/propagation/refraction.hpp"
#include <cmath>
#include <cstdio>
#include <string>

int main() {
  return run_checks([] {
    const auto profile = obdeect::propagation::AtmosphereProfile::from_file(
        std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/atmprof_ecmwf_north_winter_fixed.dat");
    const obdeect::propagation::RefractionTables tables(profile, 2180.);
    // A quarter turn of the incident ray rotates the horizontal correction
    // and outgoing direction by the same angle, leaving travel time unchanged.
    const double n_obs = 1 + profile.index_minus_one_cm(2180. * 100);
    for (double height : {3000., 10000., 20000.}) {
      for (double angle : {0.1, 0.4, 0.8}) {
        double cx = std::sin(angle), cy = 0., x = 0., y = 0., t = 0.;
        double rx = 0., ry = cx, px = 0., py = 0., rt = 0.;
        CHECK(obdeect::propagation::bend(tables, height, cx, cy, x, y, t));
        CHECK(obdeect::propagation::bend(tables, height, rx, ry, px, py, rt));
        // Snell's invariant for a plane-parallel atmosphere.
        const double n_emit = 1 + profile.index_minus_one_cm(height * 100);
        CHECK_NEAR(n_obs * std::hypot(cx, cy), n_emit * std::sin(angle), 1e-14);
        CHECK_NEAR(cx, ry, 1e-14);
        CHECK_NEAR(x, py, 1e-12);
        CHECK_NEAR(-cy, rx, 1e-14);
        CHECK_NEAR(-y, px, 1e-12);
        CHECK_NEAR(t, rt, 1e-10);
        CHECK(t > 0.);
        CHECK(x < 0.);
        CHECK(cx > 0. && cx < std::sin(angle));
        if (check_failures) {
          std::fprintf(stderr, "height=%g m angle=%g rad\n", height, angle);
          return;
        }
      }
    }
  });
}
