#include "check.hpp"

#include "obdeect/shower/particles.hpp"
#include "obdeect/shower/sampling.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

using namespace obdeect::shower;

int main() {
  return run_checks([] {
    // Invert the sampled wavelength with the analytic integral of 1/lambda^2.
    for (const WavelengthBand band :
         {WavelengthBand{250, 700}, WavelengthBand{300, 600}, WavelengthBand{450, 550}}) {
      const double lo = band.minimum_nm, hi = band.maximum_nm;
      for (int i = 1; i < 256; ++i) {
        const double u = i / 256.0;
        const double lambda = sample_cherenkov_wavelength_nm(u, band);
        CHECK(lambda > lo && lambda < hi);
        CHECK_NEAR((lambda - lo) * hi / ((hi - lo) * lambda), u, 1e-14);
        if (check_failures) {
          std::fprintf(stderr, "band=[%g,%g] nm u=%g\n", lo, hi, u);
          return;
        }
      }
    }

    // Quantiles must remain ordered over the full support, including both endpoints.
    for (double energy : {10., 100., 1000.}) {
      for (double age : {0.5, 1., 1.5}) {
        const ParticleAngleDistribution law(1e6, energy, age);
        double previous = 0;
        for (int i = 0; i <= 256; ++i) {
          const double u = i / 256.0;
          const double theta = law.sample(u);
          CHECK(theta >= previous && theta <= std::numbers::pi);
          if (check_failures) {
            std::fprintf(stderr, "energy=%g MeV age=%g u=%g\n", energy, age, u);
            return;
          }
          previous = theta;
        }
        CHECK(law.sample(0.25) < law.sample(0.75));
      }
    }
  });
}
