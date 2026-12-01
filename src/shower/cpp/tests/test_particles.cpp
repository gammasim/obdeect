#include "check.hpp"

#include "obdeect/shower/particles.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace obdeect::shower;

namespace {

double legacy_angle_density(double energy, double age, double theta, double min_log10_u) {
  constexpr std::size_t steps = 4096;
  const double mean_w = mean_reduced_angle(energy, age);
  const double hi = detail::angle_log_upper(energy, mean_w);
  const double dq = (hi - min_log10_u) / steps;
  const auto law = detail::angle_law(energy);
  std::vector<double> q_values, density;
  q_values.reserve(steps + 1);
  density.reserve(steps + 1);
  for (std::size_t i = 0; i <= steps; ++i) {
    const double q = min_log10_u + i * dq;
    q_values.push_back(q);
    density.push_back(detail::angle_unnormalized(q, law));
  }
  double norm = 0.0;
  for (std::size_t i = 1; i <= steps; ++i)
    norm += 0.5 * (density[i - 1] + density[i]) * dq;
  for (double &p : density)
    p /= norm;

  const double w = reduced_angle(energy, theta);
  if (!(w > 0.0))
    return 0.0;
  const double q = std::log10(w / mean_w);
  if (q < min_log10_u || q > hi)
    return 0.0;
  const auto upper = std::upper_bound(q_values.begin(), q_values.end(), q);
  const auto i =
      upper == q_values.begin() ? 0U : static_cast<std::size_t>(upper - q_values.begin() - 1);
  const double f =
      i + 1 < q_values.size() ? (q - q_values[i]) / (q_values[i + 1] - q_values[i]) : 0.0;
  const double p_q =
      i + 1 < q_values.size() ? std::lerp(density[i], density[i + 1], f) : density.back();
  return p_q / (2.0 * std::acos(-1.0) * std::log(10.0) * (1.0 - std::cos(theta)));
}

void longitudinal_profiles() {
  constexpr double primary = 1000000.0; // 1 TeV
  CHECK_NEAR(longitudinal_count_above(primary, 0.0, 10.0), 2.0, 0.0);
  CHECK_NEAR(longitudinal_count_above(primary, 0.0, 2000.0), 2.0, 0.0);
  CHECK_NEAR(shower_age(primary, 0.0), 0.0, 0.0);

  const double y = std::log(primary / 83.0);
  const double maximum_depth = 0.97 * y - 1.32;
  CHECK_NEAR(shower_age(primary, maximum_depth), 1.0, 1e-15);
  CHECK(shower_age(primary, 0.25 * maximum_depth) < 1.0);
  CHECK(shower_age(primary, 4.0 * maximum_depth) > 1.0);

  const double e_threshold = 300.0;
  const double log_e = std::log(e_threshold);
  const double c = 0.97 * y - 1.43 + 0.137 * log_e - (0.0712 + 0.0005 * y) * log_e * log_e;
  CHECK_NEAR(threshold_shower_age(primary, e_threshold, c), 1.0, 1e-15);

  for (double depth : {0.0, 1.0, 3.0, 5.0, 8.0, 12.0}) {
    const auto bands = particle_bands(primary, depth);
    CHECK(bands.size() == default_energy_thresholds_mev.size());
    double sum = 0.0;
    for (const auto &band : bands) {
      CHECK(band.expected_count >= 0.0);
      sum += band.expected_count;
    }
    CHECK_NEAR(sum, longitudinal_count_above(primary, depth, default_energy_thresholds_mev.front()),
               1e-11 * std::max(1.0, sum));
  }

  const auto zero_bands = particle_bands(primary, 0.0);
  for (std::size_t i = 0; i + 1 < zero_bands.size(); ++i)
    CHECK_NEAR(zero_bands[i].expected_count, 0.0, 0.0);
  CHECK_NEAR(zero_bands.back().expected_count, 2.0, 0.0);
}

void angular_distribution() {
  constexpr double primary = 1000000.0;
  constexpr double energy = 150.0;
  constexpr double age = 0.8;
  const ParticleAngleDistribution law(primary, energy, age, -10.0);
  const ParticleAngleDistribution density_law(primary, energy, age, -10.0, false);
  const double theta_min = law.sample(0.0);
  CHECK(theta_min > 0.0);
  CHECK(law.sample(0.01) < law.sample(0.5));
  CHECK(law.sample(0.5) < law.sample(0.99));
  CHECK(law.sample(1.0) <= std::acos(-1.0));
  for (double theta : {0.01, 0.1, 0.5, 1.0})
    CHECK_NEAR(density_law.density_per_solid_angle(theta), law.density_per_solid_angle(theta), 0.0);

  // Keep the density interpolation identical to the former binary search at
  // grid knots and their neighboring representable q values.
  const double mean_w_grid = mean_reduced_angle(energy, age);
  const double q_lo_grid = -10.0;
  const double q_hi_grid = detail::angle_log_upper(energy, mean_w_grid);
  constexpr std::size_t q_steps = 4096;
  const double q_step = (q_hi_grid - q_lo_grid) / q_steps;
  for (std::size_t index :
       {std::size_t{1}, std::size_t{1024}, std::size_t{2048}, std::size_t{4095}}) {
    const double knot = q_lo_grid + index * q_step;
    for (double q : {std::nextafter(knot, -std::numeric_limits<double>::infinity()), knot,
                     std::nextafter(knot, std::numeric_limits<double>::infinity())}) {
      const double w = mean_w_grid * std::pow(10.0, q);
      const double cos_theta = 1.0 - 0.5 * w * std::pow(21.0 / energy, 2.0);
      const double theta = std::acos(std::clamp(cos_theta, -1.0, 1.0));
      CHECK_NEAR(density_law.density_per_solid_angle(theta),
                 legacy_angle_density(energy, age, theta, q_lo_grid), 0.0);
    }
  }
  for (double q : {q_lo_grid, q_hi_grid}) {
    const double w = mean_w_grid * std::pow(10.0, q);
    const double cos_theta = 1.0 - 0.5 * w * std::pow(21.0 / energy, 2.0);
    const double theta = std::acos(std::clamp(cos_theta, -1.0, 1.0));
    CHECK_NEAR(density_law.density_per_solid_angle(theta),
               legacy_angle_density(energy, age, theta, q_lo_grid), 1e-20);
  }
  bool sampling_rejected = false;
  try {
    (void)density_law.sample(0.5);
  } catch (const std::logic_error &) {
    sampling_rejected = true;
  }
  CHECK(sampling_rejected);

  // Integrate the per-solid-angle density using q=log10(u), where the physical
  // Jacobian is dtheta/dq = ln(10) w / ((E/21)^2 sin(theta)).
  const double mean_w = mean_reduced_angle(energy, age);
  const double q_lo = -10.0;
  const double q_hi = std::log10(4.0 * std::pow(energy / 21.0, 2.0) / mean_w);
  const int steps = 20000;
  const double dq = (q_hi - q_lo) / steps;
  double integral = 0.0;
  for (int i = 0; i <= steps; ++i) {
    const double q = q_lo + i * dq;
    const double w = mean_w * std::pow(10.0, q);
    const double theta =
        std::acos(std::clamp(1.0 - 0.5 * w * std::pow(21.0 / energy, 2.0), -1.0, 1.0));
    const double sin_theta = std::sin(theta);
    const double dtheta_dq = std::log(10.0) * w / (2.0 * std::pow(energy / 21.0, 2.0) * sin_theta);
    const double p =
        law.density_per_solid_angle(theta) * 2.0 * std::acos(-1.0) * sin_theta * dtheta_dq;
    integral += (i == 0 || i == steps ? 0.5 : 1.0) * p;
  }
  integral *= dq;
  CHECK_NEAR(integral, 1.0, 2e-4);

  const double theta = law.sample(0.63);
  CHECK(law.density_per_solid_angle(theta) > 0.0);
  CHECK_NEAR(reduced_angle(energy, theta),
             mean_w * std::pow(10.0, std::log10(reduced_angle(energy, theta) / mean_w)), 1e-12);
}

void lateral_distribution() {
  constexpr double energy = 120.0;
  constexpr double w = 0.08;
  constexpr double age = 0.75;
  const auto scales = lateral_scales(energy, w, age);
  CHECK(scales.mean_x_g_cm2 > 0.0);
  CHECK(scales.sigma_x_g_cm2 > 0.0);
  CHECK(scales.sigma_y_g_cm2 > 0.0);
  CHECK_NEAR(lateral_scales(energy, 0.0, 0.0).mean_x_g_cm2, 0.0, 0.0);

  constexpr int steps = 40000;
  const double dy = 64.0 / steps;
  double norm = 0.0, mean_y = 0.0;
  for (int i = 0; i < steps; ++i) {
    const double y = -32.0 + (i + 0.5) * dy;
    const double p = reduced_y_density(y) * dy;
    norm += p;
    mean_y += y * p;
    CHECK_NEAR(reduced_y_density(y), reduced_y_density(-y), 1e-14);
  }
  CHECK_NEAR(norm, 1.0, 2e-6);
  CHECK_NEAR(mean_y, 0.0, 1e-12);

  CHECK_NEAR(detail::reduced_y_cdf().sample(0.0), -64.0, 0.0);
  CHECK_NEAR(detail::reduced_y_cdf().sample(1.0), 64.0, 0.0);
  const std::array<LateralXCdf::Point, 2> triangle{{{1.0, 0.0}, {3.0, 1.0}}};
  CHECK_NEAR(LateralXCdf(triangle).variance(), 2.0 / 9.0, 1e-12);

  const auto &x = figure8_x_cdf_v1();
  CHECK_NEAR(x.mean(), 0.02359, 3e-4);
  CHECK_NEAR(std::sqrt(x.variance()), 1.3937122657960912, 1e-10);
  for (double p : {0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99}) {
    const double xr = x.sample(p);
    CHECK(x.pdf(xr) > 0.0);
    if (p < 0.99)
      CHECK(x.sample(p + 0.001) >= xr);
  }

  const auto offset = sample_lateral(scales, 0.0012, x, 0.5, 0.5);
  CHECK(std::isfinite(offset.x_m));
  CHECK_NEAR(offset.x_m * 100.0 * 0.0012,
             scales.mean_x_g_cm2 + scales.sigma_x_g_cm2 * x.sample(0.5), 1e-11);
  CHECK_NEAR(offset.y_m, 0.0, 1e-10);
  CHECK(lateral_density_per_m2(scales, 0.0012, x, offset.x_m, offset.y_m) > 0.0);
}

void invalid_inputs() {
  bool rejected = false;
  constexpr std::array<double, 2> bad_thresholds{20.0, 10.0};
  try {
    (void)particle_bands(1000000.0, 1.0, bad_thresholds);
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  CHECK(rejected);
  rejected = false;
  try {
    (void)ParticleAngleDistribution(1000000.0, 150.0, 0.8, 100.0);
  } catch (const std::domain_error &) {
    rejected = true;
  }
  CHECK(rejected);
}

} // namespace

int main() {
  return run_checks([] {
    longitudinal_profiles();
    angular_distribution();
    lateral_distribution();
    invalid_inputs();
  });
}
