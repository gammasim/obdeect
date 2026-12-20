#include "check.hpp"
#include "obdeect/shower/sampling.hpp"

#include <cmath>
#include <cstdio>

int main() {
  return run_checks([] {
    using namespace obdeect::shower;
    for (double n : {1.0001, 1.0002, 1.0003}) {
      const double threshold = cherenkov_threshold_kinetic_energy_mev(n);
      CHECK(cherenkov_yield_per_m(threshold * 0.99, n, {300, 600}) == 0);
      CHECK(cherenkov_cone_angle_rad(threshold * 0.99, n) == 0);
      double previous = 0.0;
      for (int i = 1; i <= 100; ++i) {
        const double energy = threshold * (1.0 + i * 0.1);
        const double angle = cherenkov_cone_angle_rad(energy, n);
        const double yield = cherenkov_yield_per_m(energy, n, {300.0, 600.0});
        CHECK(angle >= previous);
        CHECK(yield > 0.0);
        CHECK_NEAR(std::cos(angle) * beta_from_kinetic_energy(energy) * n, 1, 1e-15);
        // Splitting the wavelength band must conserve the integrated yield.
        const double split = 300 + 2.5 * i;
        const double parts = cherenkov_yield_per_m(energy, n, {300, split}) +
                             cherenkov_yield_per_m(energy, n, {split, 600});
        CHECK_NEAR(parts / yield, 1, 1e-15);
        if (check_failures) {
          std::fprintf(stderr, "n=%g energy=%g MeV split=%g nm\n", n, energy, split);
          return;
        }
        previous = angle;
      }
    }
  });
}
