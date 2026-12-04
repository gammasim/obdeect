#include "check.hpp"

#include "obdeect/shower/sampling.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {

using obdeect::shower::CherenkovPhoton;
using obdeect::shower::TelescopeTarget;
using obdeect::shower::Vec3;

std::string atmosphere_text() {
  std::ostringstream text;
  text << "# altitude_km density_g_cm3 thickness_g_cm2 n_minus_1\n";
  constexpr double scale_height_km = 7.0;
  constexpr double top_km = 20.0;
  constexpr double rho0 = 1.2e-3;
  const double rho_top = rho0 * std::exp(-top_km / scale_height_km);
  for (int altitude_km = 0; altitude_km <= 20; altitude_km += 5) {
    const double rho = rho0 * std::exp(-altitude_km / scale_height_km);
    const double thickness = scale_height_km * 1e5 * (rho - rho_top);
    text << altitude_km << ' ' << rho << ' ' << thickness << ' '
         << obdeect::propagation::AtmosphereProfile::default_etadsn * rho << '\n';
  }
  return text.str();
}

double sphere_entry_distance(const CherenkovPhoton &photon, const TelescopeTarget &target) {
  const Vec3 relative = photon.position_m - target.centre_m;
  const double b = obdeect::stream::dot(relative, photon.direction);
  const double c = obdeect::stream::dot(relative, relative) - target.radius_m * target.radius_m;
  if (c <= 0.0)
    return 0.0;
  const double discriminant = b * b - c;
  if (b >= 0.0 || discriminant < 0.0)
    return -1.0;
  return -b - std::sqrt(discriminant);
}

struct WeightedSum {
  double sum{};
  double sum_squares{};
};

double standard_error(const WeightedSum &result, std::size_t candidates) {
  const double n = static_cast<double>(candidates);
  const double variance =
      std::max(0.0, (result.sum_squares - result.sum * result.sum / n) / std::max(1.0, n - 1.0));
  return std::sqrt(n * variance);
}

void target_geometry_boundaries() {
  using obdeect::shower::detail::target_geometry;
  const Vec3 source{3.0, -4.0, 5.0};
  for (const auto &[centre, radius, margin] : std::array<std::tuple<Vec3, double, double>, 5>{
           std::tuple{Vec3{3.0, -4.0, 5.0}, 2.0, 0.1}, std::tuple{Vec3{5.0, -4.0, 5.0}, 2.0, 0.0},
           std::tuple{Vec3{5.0, -4.0, 5.0}, 2.0, 0.2}, std::tuple{Vec3{6.0, -4.0, 5.0}, 2.0, 0.0},
           std::tuple{Vec3{6.0, -4.0, 5.0}, 2.0, 1.0}}) {
    const TelescopeTarget target{.centre_m = centre, .radius_m = radius, .telescope_id = 1};
    const Vec3 vector = target.centre_m - source;
    const double distance = obdeect::stream::norm(vector);
    const double half_angle = distance <= radius
                                  ? obdeect::stream::pi
                                  : std::asin(std::clamp(radius / distance, 0.0, 1.0));
    const double expanded = std::min(obdeect::stream::pi, half_angle + margin);
    const double expected_omega = 2.0 * obdeect::stream::pi * (1.0 - std::cos(expanded));
    const auto geometry = target_geometry(source, target, margin);
    CHECK_NEAR(geometry.to_target.x, vector.x, 0.0);
    CHECK_NEAR(geometry.to_target.y, vector.y, 0.0);
    CHECK_NEAR(geometry.to_target.z, vector.z, 0.0);
    CHECK_NEAR(geometry.distance, distance, 0.0);
    CHECK_NEAR(geometry.solid_angle, expected_omega, 0.0);
  }
}

} // namespace

int main() {
  return run_checks([] {
    using namespace obdeect::shower;
    using obdeect::propagation::AtmosphereProfile;
    target_geometry_boundaries();
    const AtmosphereProfile profile(atmosphere_text());

    CHECK(std::isinf(cherenkov_threshold_kinetic_energy_mev(1.0)));
    CHECK_NEAR(cherenkov_cone_angle_rad(1.0, 1.0), 0.0, 0.0);
    CHECK_NEAR(cherenkov_yield_per_m(1.0, 1.0, {300.0, 600.0}), 0.0, 0.0);
    const double threshold = cherenkov_threshold_kinetic_energy_mev(1.0001);
    CHECK_NEAR(cherenkov_cone_angle_rad(threshold * 0.99, 1.0001), 0.0, 0.0);
    CHECK(cherenkov_cone_angle_rad(threshold * 1.01, 1.0001) > 0.0);

    // Frank–Tamm's wavelength integral is proportional to 1/lambda_min - 1/lambda_max.
    const double yield_300_600 = cherenkov_yield_per_m(1e4, 1.0002, {300.0, 600.0});
    const double yield_400_600 = cherenkov_yield_per_m(1e4, 1.0002, {400.0, 600.0});
    CHECK_NEAR(yield_300_600 / yield_400_600,
               (1.0 / 300.0 - 1.0 / 600.0) / (1.0 / 400.0 - 1.0 / 600.0), 1e-13);
    CHECK_NEAR(sample_cherenkov_wavelength_nm(0.5, {300.0, 600.0}), 400.0, 1e-12);
    CHECK_NEAR(track_length_for_slant_depth_m(20.0, 0.001), 200.0, 1e-12);
    CHECK_NEAR(
        planar_front_emission_time_ns(10.0, {0.0, 0.0, 30.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, -1.0}),
        10.0 - 30.0 / obdeect::stream::speed_of_light_m_per_ns, 1e-12);
    const Vec3 direction = sample_cherenkov_direction({0.0, 0.0, -1.0}, 0.02, 1.7);
    CHECK_NEAR(obdeect::stream::norm(direction), 1.0, 1e-14);
    CHECK_NEAR(obdeect::stream::dot(direction, Vec3{0.0, 0.0, -1.0}), std::cos(0.02), 1e-14);

    ShowerSamplingInput input{};
    input.primary_energy_mev = 1e6;
    input.first_interaction_g_cm2 = 30.0;
    input.observation_level_m = 0.0;
    input.shower_axis = {0.0, 0.0, -1.0};
    input.wavelength_min_nm = 300.0;
    input.wavelength_max_nm = 600.0;
    input.seed = 128;
    input.event_id = 11;
    input.depth_strata = 2;
    input.candidates_per_band_stratum = 16;
    std::vector<CherenkovPhoton> forward;
    sample_forward(input, profile,
                   [&](const CherenkovPhoton &photon) { forward.push_back(photon); });
    CHECK(!forward.empty());
    for (const auto &photon : forward) {
      CHECK(photon.position_m.z > 0.0);
      CHECK(photon.direction.z < 0.0);
      CHECK(photon.wavelength_nm >= 300.0 && photon.wavelength_nm <= 600.0);
      CHECK(photon.weight_photons > 0.0);
      CHECK_NEAR(obdeect::stream::norm(photon.direction), 1.0, 1e-12);
      CHECK(photon.emission_time_ns < input.front_time_ns);
    }
    std::vector<CherenkovPhoton> replay;
    sample_forward(input, profile,
                   [&](const CherenkovPhoton &photon) { replay.push_back(photon); });
    CHECK(replay.size() == forward.size());
    for (std::size_t i = 0; i < forward.size(); ++i) {
      CHECK_NEAR(replay[i].position_m.x, forward[i].position_m.x, 0.0);
      CHECK_NEAR(replay[i].direction.y, forward[i].direction.y, 0.0);
      CHECK_NEAR(replay[i].weight_photons, forward[i].weight_photons, 0.0);
    }

    input.refraction_margin_rad = 0.02;
    TelescopeTarget telescope{.centre_m = {0.0, 0.0, 0.0}, .radius_m = 12.0, .telescope_id = 3};
    std::vector<CherenkovPhoton> targeted;
    sample_targeted(input, profile, telescope,
                    [&](const CherenkovPhoton &photon) { targeted.push_back(photon); });
    CHECK(!targeted.empty());
    for (const auto &photon : targeted) {
      CHECK(photon.weight_photons > 0.0);
      CHECK(photon.wavelength_nm >= 300.0 && photon.wavelength_nm <= 600.0);
      CHECK_NEAR(obdeect::stream::norm(photon.direction), 1.0, 1e-12);
    }
    const PreparedTargetedShower prepared(input, profile);
    for (const auto &target :
         {telescope,
          TelescopeTarget{.centre_m = {100.0, 0.0, 0.0}, .radius_m = 12.0, .telescope_id = 4}}) {
      std::vector<CherenkovPhoton> streamed, cached;
      sample_targeted(input, profile, target,
                      [&](const CherenkovPhoton &photon) { streamed.push_back(photon); });
      prepared.sample(target, [&](const CherenkovPhoton &photon) { cached.push_back(photon); });
      CHECK(!streamed.empty());
      CHECK(cached.size() == streamed.size());
      for (std::size_t i = 0; i < std::min(cached.size(), streamed.size()); ++i) {
        const auto &[p, d, t, wavelength, w] = cached[i];
        const auto &[rp, rd, rt, rwavelength, rw] = streamed[i];
        CHECK_NEAR(p.x, rp.x, 0.0);
        CHECK_NEAR(p.y, rp.y, 0.0);
        CHECK_NEAR(p.z, rp.z, 0.0);
        CHECK_NEAR(d.x, rd.x, 0.0);
        CHECK_NEAR(d.y, rd.y, 0.0);
        CHECK_NEAR(d.z, rd.z, 0.0);
        CHECK_NEAR(t, rt, 0.0);
        CHECK_NEAR(wavelength, rwavelength, 0.0);
        CHECK_NEAR(w, rw, 0.0);
      }
    }

    // Independent forward and targeted estimates of the photons whose straight rays
    // intersect a telescope sphere. A 100 m sphere keeps this kernel-level comparison
    // statistically useful; the validation pilot uses actual telescope radii and budgets.
    constexpr std::array<double, 1> thresholds{300.0};
    input.refraction_margin_rad = 0.0;
    input.depth_strata = 8;
    input.candidates_per_band_stratum = 1500;
    for (const double offset_m : {50.0, 100.0, 150.0}) {
      TelescopeTarget target{.centre_m = {offset_m, 0.0, 0.0},
                             .radius_m = 100.0,
                             .telescope_id = static_cast<std::uint32_t>(offset_m / 50.0)};
      WeightedSum forward_sum, targeted_sum, forward_late, targeted_late;
      const auto collect = [&](const CherenkovPhoton &photon, WeightedSum &all, WeightedSum &late) {
        const double distance = sphere_entry_distance(photon, target);
        if (distance < 0.0)
          return;
        const double weight = photon.weight_photons;
        all.sum += weight;
        all.sum_squares += weight * weight;
        // Refer arrival time to a plane front at the upstream pole of the sphere.
        const double arrival_ns =
            photon.emission_time_ns +
            (distance + target.radius_m) / obdeect::stream::speed_of_light_m_per_ns;
        if (arrival_ns > 50.0) {
          late.sum += weight;
          late.sum_squares += weight * weight;
        }
      };
      sample_forward(
          input, profile,
          [&](const CherenkovPhoton &photon) { collect(photon, forward_sum, forward_late); },
          thresholds);
      sample_targeted(
          input, profile, target,
          [&](const CherenkovPhoton &photon) { collect(photon, targeted_sum, targeted_late); },
          thresholds);
      constexpr std::size_t candidates = 8 * 1500;
      const auto agree = [&](const WeightedSum &direct, const WeightedSum &aimed) {
        const double combined_error =
            std::hypot(standard_error(direct, candidates), standard_error(aimed, candidates));
        CHECK(direct.sum > 0.0);
        CHECK(aimed.sum > 0.0);
        CHECK(std::abs(direct.sum - aimed.sum) <= 5.0 * combined_error);
      };
      agree(forward_sum, targeted_sum);
      agree(forward_late, targeted_late);
      CHECK(forward_late.sum < forward_sum.sum);
      CHECK(targeted_late.sum < targeted_sum.sum);
    }

    input.shower_axis = {1.0, 0.0, 0.0};
    bool rejected_horizontal = false;
    try {
      sample_forward(input, profile, [](const CherenkovPhoton &) {});
    } catch (const std::invalid_argument &) {
      rejected_horizontal = true;
    }
    CHECK(rejected_horizontal);
  });
}
