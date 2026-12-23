// Light travel time and the straight-path air delay (timing.hpp): the closed-form air delay in an
// exponential atmosphere and the rejections.
#include "check.hpp"
#include "stream_fixtures.hpp"

#include "obdeect/propagation/timing.hpp"
#include "obdeect/stream/profile.hpp"

#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef OBDEECT_PROPAGATION_TEST_DATA_DIR
#error "OBDEECT_PROPAGATION_TEST_DATA_DIR must be defined by CMake"
#endif

namespace {

using obdeect_test::kInf;
using obdeect_test::kNan;

// Exponential atmosphere, levels every 1 km from 0 to 10 km (as in test_profile.cpp):
// rho = rho0 exp(-h / H) g/cm^3, H = 7 km, thickness = int from h to 10 km of rho (g/cm^2).
constexpr double exponential_rho0 = 1.2e-3;
constexpr double exponential_scale_m = 7000.;

std::string exponential_profile() {
  std::ostringstream text;
  text << "# exponential test profile\n";
  const double rho_top = exponential_rho0 * std::exp(-10000. / exponential_scale_m);
  for (int km = 0; km <= 10; ++km) {
    const double rho = exponential_rho0 * std::exp(-km * 1000. / exponential_scale_m);
    text << km << ' ' << rho << ' ' << 7e5 * (rho - rho_top) << ' '
         << obdeect::propagation::AtmosphereProfile::default_etadsn * rho << '\n';
  }
  return text.str();
}

} // namespace

int main() {
  return run_checks([] {
    // Closed form of the straight-path air delay in the exponential atmosphere of
    // exponential_profile() (n-1 = etadsn rho, rho = rho0 exp(-h / H), H = 7 km):
    // (1/c) int (n-1) dh / cos(zenith) = etadsn rho0 H (exp(-low/H) - exp(-high/H)) / (c cos).
    const double low = 2000., high = 6000., zenith = 0.6;
    const auto exponential = obdeect::propagation::AtmosphereProfile(exponential_profile());
    const double closed =
        obdeect::propagation::AtmosphereProfile::default_etadsn * exponential_rho0 *
        exponential_scale_m *
        (std::exp(-low / exponential_scale_m) - std::exp(-high / exponential_scale_m)) /
        (obdeect::propagation::speed_of_light_m_per_ns * std::cos(zenith));
    // The profile interpolates its thickness column (exponential minus a constant) in log space,
    // which leaves a relative error of about 1e-6 at these heights.
    CHECK_NEAR(obdeect::propagation::straight_path_air_delay_ns(exponential, low, high, zenith) /
                   closed,
               1., 1e-5);

    const auto profile = obdeect::propagation::AtmosphereProfile::from_file(
        std::string(OBDEECT_PROPAGATION_TEST_DATA_DIR) + "/atmprof_ecmwf_north_winter_fixed.dat");

    // Propagation time: path * n / c.
    CHECK_NEAR(obdeect::propagation::propagation_time_ns(1000., 1.0002),
               1000. * 1.0002 / 0.299792458, 1e-9);

    // Rejected levels, heights and zenith angles.
    CHECK(throws_with(
        [&] { obdeect::propagation::straight_path_air_delay_ns(profile, high, low, 0.); },
        "air delay needs low <= high"));
    CHECK(throws_with(
        [&] { obdeect::propagation::straight_path_air_delay_ns(profile, low, high, 1.6); },
        "air delay needs 0 <= zenith < pi/2"));

    // Non-finite inputs throw (heights, zenith angle, group index, path length).
    for (const double bad : {kNan, kInf, -kInf}) {
      CHECK(throws_with(
          [&] { obdeect::propagation::straight_path_air_delay_ns(profile, bad, high, zenith); },
          "needs finite heights"));
      CHECK(throws_with(
          [&] { obdeect::propagation::straight_path_air_delay_ns(profile, low, bad, zenith); },
          "needs finite heights"));
      CHECK(throws_with(
          [&] { obdeect::propagation::straight_path_air_delay_ns(profile, low, high, bad); },
          "finite heights and zenith angle"));
      CHECK(throws_with([&] { obdeect::propagation::propagation_time_ns(bad, 1.0002); },
                        "finite path and index"));
      CHECK(throws_with([&] { obdeect::propagation::propagation_time_ns(1000., bad); },
                        "finite path and index"));
    }
  });
}
