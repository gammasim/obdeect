#pragma once

// Cherenkov emission and geometry sampling for the average shower model.
// Depths are slant grammage [g/cm^2], lengths [m], times [ns], wavelengths [nm],
// and photon weights are expected photon counts.

#include "obdeect/propagation/profile.hpp"
#include "obdeect/shower/particles.hpp"
#include "obdeect/stream/constants.hpp"
#include "obdeect/stream/random.hpp"
#include "obdeect/stream/stages.hpp"
#include "obdeect/stream/vec3.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace obdeect::shower {

using obdeect::stream::Basis;
using obdeect::stream::Vec3;

inline constexpr double electron_mass_mev = 0.51099895000;
inline constexpr double fine_structure_constant = 7.2973525693e-3;
inline constexpr double speed_of_light_m_per_ns = obdeect::stream::speed_of_light_m_per_ns;
inline constexpr double speed_of_light_m_per_s = 299792458.0;

struct WavelengthBand {
  double minimum_nm{};
  double maximum_nm{};
};

struct CherenkovPhoton {
  Vec3 position_m{}; // Relative to the observation plane.
  Vec3 direction{};  // Unit vector in the sky frame.
  double emission_time_ns{};
  double wavelength_nm{};
  double weight_photons{};
};

struct ShowerSamplingInput {
  double primary_energy_mev{};
  double first_interaction_g_cm2{}; // Slant depth along the primary axis.
  double observation_level_m{};     // Absolute altitude used for atmosphere lookup.
  Vec3 shower_axis{0.0, 0.0, -1.0}; // Primary travel direction, from sky to ground.
  double core_x_m{};
  double core_y_m{};
  double
      front_time_ns{}; // Time when the planar primary front crosses the core at observation level.
  double wavelength_min_nm{300.0};
  double wavelength_max_nm{600.0};
  double angular_min_log10_u{-12.0};
  double refraction_margin_rad{};
  double minimum_axis_cosine{1e-3};
  std::uint64_t seed{};
  std::uint32_t event_id{};
  std::size_t depth_strata{64};
  std::size_t candidates_per_band_stratum{1};
};

struct TelescopeTarget {
  Vec3 centre_m{}; // Relative to observation plane.
  double radius_m{};
  std::uint32_t telescope_id{};
};

inline double beta_from_kinetic_energy(double kinetic_energy_mev) {
  if (!(std::isfinite(kinetic_energy_mev) && kinetic_energy_mev >= 0.0))
    throw std::invalid_argument("particle kinetic energy must be finite and non-negative");
  const double total = kinetic_energy_mev + electron_mass_mev;
  const double ratio = electron_mass_mev / total;
  return std::sqrt(std::max(0.0, (1.0 - ratio) * (1.0 + ratio)));
}

inline double cherenkov_threshold_kinetic_energy_mev(double refractive_index) {
  if (!(std::isfinite(refractive_index) && refractive_index >= 1.0))
    throw std::invalid_argument("refractive index must be finite and at least one");
  if (refractive_index == 1.0)
    return std::numeric_limits<double>::infinity();
  const double beta_threshold = 1.0 / refractive_index;
  return electron_mass_mev *
         (1.0 / std::sqrt((1.0 - beta_threshold) * (1.0 + beta_threshold)) - 1.0);
}

inline double cherenkov_cone_angle_rad(double kinetic_energy_mev, double refractive_index) {
  const double beta = beta_from_kinetic_energy(kinetic_energy_mev);
  if (!(std::isfinite(refractive_index) && refractive_index >= 1.0))
    throw std::invalid_argument("refractive index must be finite and at least one");
  const double beta_n = beta * refractive_index;
  if (beta_n <= 1.0)
    return 0.0;
  return std::acos(1.0 / beta_n);
}

// Integrated Frank-Tamm yield in photons per metre for wavelengths in [nm].
inline double cherenkov_yield_per_m(double kinetic_energy_mev, double refractive_index,
                                    WavelengthBand band) {
  if (!(std::isfinite(band.minimum_nm) && std::isfinite(band.maximum_nm) && band.minimum_nm > 0.0 &&
        band.minimum_nm < band.maximum_nm))
    throw std::invalid_argument("wavelength band must have positive increasing endpoints");
  const double beta = beta_from_kinetic_energy(kinetic_energy_mev);
  if (!(std::isfinite(refractive_index) && refractive_index >= 1.0))
    throw std::invalid_argument("refractive index must be finite and at least one");
  const double beta_n = beta * refractive_index;
  if (beta_n <= 1.0)
    return 0.0;
  const double spectral_factor = 1.0 - 1.0 / (beta_n * beta_n);
  return 2.0 * obdeect::stream::pi * fine_structure_constant * 1.0e9 * spectral_factor *
         (1.0 / band.minimum_nm - 1.0 / band.maximum_nm);
}

// Invert the integrated 1/lambda^2 spectrum. u must lie in the open unit interval.
inline double sample_cherenkov_wavelength_nm(double u, WavelengthBand band) {
  if (!(u > 0.0 && u < 1.0 && std::isfinite(u)))
    throw std::invalid_argument("wavelength variate must be in (0, 1)");
  if (!(std::isfinite(band.minimum_nm) && std::isfinite(band.maximum_nm) && band.minimum_nm > 0.0 &&
        band.minimum_nm < band.maximum_nm))
    throw std::invalid_argument("wavelength band must have positive increasing endpoints");
  const double inv_low = 1.0 / band.minimum_nm;
  const double inv_high = 1.0 / band.maximum_nm;
  return 1.0 / (inv_low - u * (inv_low - inv_high));
}

inline Vec3 sample_cherenkov_direction(Vec3 electron_direction, double cone_angle_rad,
                                       double azimuth) {
  if (!obdeect::stream::is_finite(electron_direction) ||
      std::abs(obdeect::stream::norm(electron_direction) - 1.0) > 1e-9 ||
      !(std::isfinite(cone_angle_rad) && cone_angle_rad >= 0.0 &&
        cone_angle_rad <= obdeect::stream::pi) ||
      !std::isfinite(azimuth))
    throw std::invalid_argument("invalid Cherenkov direction inputs");
  const Basis basis = obdeect::stream::orthonormal_basis(electron_direction);
  return obdeect::stream::direction_about(electron_direction, basis, std::cos(cone_angle_rad),
                                          std::sin(cone_angle_rad), azimuth);
}

// Grammage increment is slant depth along the shower axis; density is g/cm^3.
inline double track_length_for_slant_depth_m(double delta_depth_g_cm2, double density_g_cm3) {
  if (!(std::isfinite(delta_depth_g_cm2) && delta_depth_g_cm2 >= 0.0 &&
        std::isfinite(density_g_cm3) && density_g_cm3 > 0.0))
    throw std::invalid_argument("slant depth increment and density must be non-negative/positive");
  return delta_depth_g_cm2 / (100.0 * density_g_cm3);
}

// For a planar front moving along shower_axis at c and crossing `core` at front_time_ns.
inline double planar_front_emission_time_ns(double front_time_ns, Vec3 position_m, Vec3 core_m,
                                            Vec3 shower_axis) {
  if (!std::isfinite(front_time_ns) || !obdeect::stream::is_finite(position_m) ||
      !obdeect::stream::is_finite(core_m) || !obdeect::stream::is_finite(shower_axis) ||
      std::abs(obdeect::stream::norm(shower_axis) - 1.0) > 1e-9)
    throw std::invalid_argument("invalid planar-front time inputs");
  return front_time_ns +
         obdeect::stream::dot(position_m - core_m, shower_axis) / speed_of_light_m_per_ns;
}

inline double refractive_index_at(const obdeect::propagation::AtmosphereProfile &profile,
                                  double observation_level_m, Vec3 relative_position_m) {
  return 1.0 + profile.refractive_index_minus_one(observation_level_m + relative_position_m.z);
}

inline double density_at(const obdeect::propagation::AtmosphereProfile &profile,
                         double observation_level_m, Vec3 relative_position_m) {
  return profile.density(observation_level_m + relative_position_m.z);
}

namespace detail {

inline constexpr std::uint32_t sampler_stream_depth = 1;
inline constexpr std::uint32_t sampler_stream_energy = 2;
inline constexpr std::uint32_t sampler_stream_angle = 3;
inline constexpr std::uint32_t sampler_stream_lateral = 4;
inline constexpr std::uint32_t sampler_stream_photon = 5;

using Draw = std::array<double, 4>;

inline Draw draw(const ShowerSamplingInput &input, std::uint32_t telescope_id,
                 std::uint64_t photon_index, std::uint32_t stream_id) {
  return obdeect::stream::uniform4({input.seed, obdeect::stream::stage_shower, input.event_id,
                                    telescope_id, photon_index, stream_id});
}

inline void validate_input(const ShowerSamplingInput &input) {
  if (!(std::isfinite(input.primary_energy_mev) && input.primary_energy_mev > 83.0) ||
      !(std::isfinite(input.first_interaction_g_cm2) && input.first_interaction_g_cm2 >= 0.0) ||
      !std::isfinite(input.observation_level_m) || !std::isfinite(input.core_x_m) ||
      !std::isfinite(input.core_y_m) || !std::isfinite(input.front_time_ns) ||
      !obdeect::stream::is_finite(input.shower_axis) ||
      std::abs(obdeect::stream::norm(input.shower_axis) - 1.0) > 1e-9 ||
      !(input.shower_axis.z < 0.0) || !(input.wavelength_min_nm > 0.0) ||
      !(input.wavelength_max_nm > input.wavelength_min_nm) ||
      !std::isfinite(input.wavelength_min_nm) || !std::isfinite(input.wavelength_max_nm) ||
      !std::isfinite(input.angular_min_log10_u) ||
      !(input.refraction_margin_rad >= 0.0 && input.refraction_margin_rad < obdeect::stream::pi) ||
      !(input.minimum_axis_cosine > 0.0 && input.minimum_axis_cosine < 1.0) ||
      input.depth_strata == 0 || input.candidates_per_band_stratum == 0)
    throw std::invalid_argument("invalid shower sampling input");
}

inline double slant_depth_at_ground(const ShowerSamplingInput &input,
                                    const obdeect::propagation::AtmosphereProfile &profile) {
  const double vertical = profile.thickness(input.observation_level_m);
  return vertical / -input.shower_axis.z;
}

inline double altitude_for_slant_depth(double slant_depth_g_cm2, const ShowerSamplingInput &input,
                                       const obdeect::propagation::AtmosphereProfile &profile) {
  const double target_vertical = slant_depth_g_cm2 * -input.shower_axis.z;
  double low = input.observation_level_m;
  double high = profile.top_m();
  if (target_vertical > profile.thickness(low))
    throw std::invalid_argument("sample depth is below the observation level");
  if (target_vertical < profile.thickness(high))
    throw std::invalid_argument("sample depth is above the atmosphere profile");
  for (int i = 0; i < 64; ++i) {
    const double mid = 0.5 * (low + high);
    if (profile.thickness(mid) > target_vertical)
      low = mid;
    else
      high = mid;
  }
  return 0.5 * (low + high);
}

inline Vec3 axis_position_at_altitude(const ShowerSamplingInput &input, double altitude_m) {
  const double path_m = (altitude_m - input.observation_level_m) / -input.shower_axis.z;
  return Vec3{input.core_x_m, input.core_y_m, 0.0} - input.shower_axis * path_m;
}

inline Basis lateral_basis(Vec3 axis, Vec3 electron_direction) {
  const Vec3 projection =
      electron_direction - axis * obdeect::stream::dot(electron_direction, axis);
  const double length = obdeect::stream::norm(projection);
  if (length < 1e-12)
    return obdeect::stream::orthonormal_basis(axis);
  const Vec3 e1 = projection * (1.0 / length);
  return {e1, obdeect::stream::cross(axis, e1)};
}

inline Vec3 add_lateral(Vec3 axis_position, const Basis &basis, LateralOffset offset) {
  return axis_position + basis.e1 * offset.x_m + basis.e2 * offset.y_m;
}

inline double representative_energy(const ParticleBand &band, double primary_energy_mev) {
  const double upper = std::min(band.max_kinetic_energy_mev, primary_energy_mev);
  if (!(upper > band.min_kinetic_energy_mev))
    return 0.0;
  return std::sqrt(band.min_kinetic_energy_mev * upper);
}

inline double electron_angle(Vec3 direction, Vec3 axis) {
  return std::acos(std::clamp(obdeect::stream::dot(direction, axis), -1.0, 1.0));
}

inline Vec3 lateral_coordinates(Vec3 position, Vec3 axis_position, const Basis &basis) {
  const Vec3 offset = position - axis_position;
  return {obdeect::stream::dot(offset, basis.e1), obdeect::stream::dot(offset, basis.e2), 0.0};
}

inline std::pair<LateralOffset, double> sample_target_lateral(const LateralScales &scales,
                                                              double rho, const Draw &draw) {
  // Isotropic mixture with full support. The narrower component follows the
  // core of the lateral distribution while the broader one covers its tails.
  const double centre_scale =
      std::max(std::sqrt(scales.sigma_x_g_cm2 * scales.sigma_y_g_cm2), 1.e-8);
  const double narrow = centre_scale / (100.0 * rho);
  const double wide =
      (2.0 * centre_scale + std::abs(scales.mean_x_g_cm2) + scales.sigma_x_g_cm2) / (100.0 * rho);
  const double scale = draw[2] < 0.75 ? narrow : wide;
  const double u = 1.0 - draw[0];
  const double radius = scale * std::sqrt((1.0 - u) * (1.0 + u)) / u;
  const double phi = obdeect::stream::two_pi * draw[1];
  const auto density = [radius](double width) {
    const double distance = std::hypot(radius, width);
    return width / (2.0 * obdeect::stream::pi * distance * distance * distance);
  };
  return {{radius * std::cos(phi), radius * std::sin(phi)},
          0.75 * density(narrow) + 0.25 * density(wide)};
}

struct TargetGeometry {
  Vec3 to_target{};
  double distance{};
  double solid_angle{};
};

inline TargetGeometry target_geometry(Vec3 source, const TelescopeTarget &target,
                                      double margin_rad) {
  const Vec3 to_target = target.centre_m - source;
  const double distance = obdeect::stream::norm(to_target);
  if (!(std::isfinite(distance) && target.radius_m > 0.0 && std::isfinite(target.radius_m)))
    throw std::invalid_argument("target sphere needs positive radius and finite distance");
  const double half_angle = distance <= target.radius_m
                                ? obdeect::stream::pi
                                : std::asin(std::clamp(target.radius_m / distance, 0.0, 1.0));
  const double expanded = std::min(obdeect::stream::pi, half_angle + margin_rad);
  return {to_target, distance, 2.0 * obdeect::stream::pi * (1.0 - std::cos(expanded))};
}

inline bool points_toward_target(Vec3 source, Vec3 direction, const TelescopeTarget &target,
                                 double margin_rad) {
  const Vec3 to_target = target.centre_m - source;
  const double distance = obdeect::stream::norm(to_target);
  if (distance <= target.radius_m)
    return true;
  const Vec3 axis = to_target * (1.0 / distance);
  const double angle = std::acos(std::clamp(obdeect::stream::dot(axis, direction), -1.0, 1.0));
  return angle <= std::asin(std::clamp(target.radius_m / distance, 0.0, 1.0)) + margin_rad;
}

inline void validate_target(const TelescopeTarget &target) {
  if (!(std::isfinite(target.radius_m) && target.radius_m > 0.0) ||
      !obdeect::stream::is_finite(target.centre_m))
    throw std::invalid_argument("target sphere is invalid");
}

struct PreparedBand {
  Vec3 axis_position;
  double rho;
  double age;
  double count;
  double energy;
  double cone_angle;
  double yield_per_m;
  ParticleAngleDistribution angles;
  LateralScales target_lateral_scales;
  double angle_scale{};
  double cos_cone_angle{};
  double sin_cone_angle{};
};

struct PreparedEvent {
  ShowerSamplingInput input;
  double top_m;
  double delta_depth;
  std::vector<PreparedBand> bands;
};

inline PreparedEvent prepare_event(const ShowerSamplingInput &input,
                                   const obdeect::propagation::AtmosphereProfile &profile,
                                   std::span<const double> thresholds) {
  validate_input(input);
  if (thresholds.empty())
    throw std::invalid_argument("sampler needs at least one kinetic-energy threshold");
  const double ground_depth = slant_depth_at_ground(input, profile);
  if (!(input.first_interaction_g_cm2 < ground_depth))
    throw std::invalid_argument("first interaction must be above the observation level");
  const double total_depth = ground_depth - input.first_interaction_g_cm2;
  const double delta_depth = total_depth / static_cast<double>(input.depth_strata);
  return {input, profile.top_m(), delta_depth, {}};
}

template <class Emit>
void prepare_stratum(const PreparedEvent &prepared,
                     const obdeect::propagation::AtmosphereProfile &profile,
                     std::span<const double> thresholds, bool targeted, std::size_t iz,
                     Emit &&emit) {
  const auto &input = prepared.input;
  const auto delta_depth = prepared.delta_depth;
  const WavelengthBand wavelengths{input.wavelength_min_nm, input.wavelength_max_nm};
  const double depth = input.first_interaction_g_cm2 + (iz + 0.5) * delta_depth;
  const double depth_x0 = (depth - input.first_interaction_g_cm2) / radiation_length_g_cm2;
  const double altitude = altitude_for_slant_depth(depth, input, profile);
  const Vec3 axis_position = axis_position_at_altitude(input, altitude);
  const double rho = density_at(profile, input.observation_level_m, axis_position);
  if (!(rho > 0.0))
    return;
  const double age = shower_age(input.primary_energy_mev, depth_x0);
  const auto bands = particle_bands(input.primary_energy_mev, depth_x0, thresholds);
  const double refractive_index =
      refractive_index_at(profile, input.observation_level_m, axis_position);
  for (const auto &band : bands) {
    if (!(band.expected_count > 0.0))
      continue;
    const double energy = representative_energy(band, input.primary_energy_mev);
    if (!(energy > 0.0))
      continue;
    ParticleAngleDistribution angles(input.primary_energy_mev, energy, age,
                                     input.angular_min_log10_u, !targeted);
    const double cone_angle = cherenkov_cone_angle_rad(energy, refractive_index);
    const double yield = cherenkov_yield_per_m(energy, refractive_index, wavelengths);
    if (cone_angle == 0.0 || yield == 0.0)
      continue;
    PreparedBand result{axis_position,     rho, age, band.expected_count, energy, cone_angle, yield,
                        std::move(angles), {}};
    if (targeted) {
      const double mean_w = mean_reduced_angle(energy, age);
      result.target_lateral_scales = lateral_scales(energy, mean_w, age);
      result.angle_scale =
          std::clamp(std::sqrt(mean_w) * 21.0 / (energy * std::sin(cone_angle)), 1.e-3, 1.0);
      result.cos_cone_angle = std::cos(cone_angle);
      result.sin_cone_angle = std::sin(cone_angle);
    }
    emit(std::move(result));
  }
}

template <class Sample>
void sample_event(const PreparedEvent &prepared, const LateralXCdf &x_cdf,
                  std::uint32_t telescope_id, const TelescopeTarget *target, Sample &&emit,
                  const obdeect::propagation::AtmosphereProfile *profile = nullptr,
                  std::span<const double> thresholds = {}) {
  const auto &input = prepared.input;
  const Vec3 core{input.core_x_m, input.core_y_m, 0.0};
  const WavelengthBand wavelengths{input.wavelength_min_nm, input.wavelength_max_nm};
  const Basis shower_basis = obdeect::stream::orthonormal_basis(input.shower_axis);
  std::uint64_t serial = 0;
  const auto sample_band = [&](const PreparedBand &band) {
    const auto &[axis_position, rho, age, count, energy, cone_angle, cherenkov_per_m,
                 angle_distribution, target_lateral_scales, angle_scale, cos_cone_angle,
                 sin_cone_angle] = band;
    const std::size_t n = input.candidates_per_band_stratum;
    for (std::size_t ic = 0; ic < n; ++ic, ++serial) {
      const auto lateral_draw = draw(input, telescope_id, serial, sampler_stream_lateral);
      if (target == nullptr) {
        const auto particle_draw = draw(input, telescope_id, serial, sampler_stream_angle);
        const double theta = angle_distribution.sample(particle_draw[0]);
        const double cosine = std::cos(theta);
        if (cosine <= input.minimum_axis_cosine)
          continue;
        const auto scales = lateral_scales(energy, reduced_angle(energy, theta), age);
        const Vec3 electron_direction = obdeect::stream::direction_about(
            input.shower_axis, shower_basis, cosine, std::sin(theta),
            obdeect::stream::two_pi * particle_draw[1]);
        const auto lateral = sample_lateral(scales, rho, x_cdf, lateral_draw[0], lateral_draw[1]);
        const Vec3 position = add_lateral(
            axis_position, lateral_basis(input.shower_axis, electron_direction), lateral);
        if (position.z < 0.0 || position.z + input.observation_level_m > prepared.top_m)
          continue;
        const double weight =
            count * prepared.delta_depth * cherenkov_per_m / (100.0 * rho * cosine * n);
        if (!(weight > 0.0))
          continue;
        const auto photon_draw = draw(input, telescope_id, serial, sampler_stream_photon);
        const Vec3 photon_direction = sample_cherenkov_direction(
            electron_direction, cone_angle, obdeect::stream::two_pi * photon_draw[0]);
        const auto wavelength_draw = draw(input, telescope_id, serial, sampler_stream_depth);
        const double wavelength = sample_cherenkov_wavelength_nm(wavelength_draw[0], wavelengths);
        emit(CherenkovPhoton{
            position, photon_direction,
            planar_front_emission_time_ns(input.front_time_ns, position, core, input.shower_axis),
            wavelength, weight});
        continue;
      }

      const auto [lateral, proposal_lateral_pdf] =
          sample_target_lateral(target_lateral_scales, rho, lateral_draw);
      const Vec3 position = add_lateral(axis_position, shower_basis, lateral);
      if (position.z < 0.0 || position.z + input.observation_level_m > prepared.top_m)
        continue;
      const auto geometry = target_geometry(position, *target, input.refraction_margin_rad);
      const double omega = geometry.solid_angle;
      const Vec3 to_target = geometry.to_target;
      const double distance = geometry.distance;
      const Vec3 target_axis = distance > 0.0 ? to_target * (1.0 / distance) : input.shower_axis;
      const Basis target_basis = obdeect::stream::orthonormal_basis(target_axis);
      const auto proposal_draw = draw(input, telescope_id, serial, sampler_stream_photon);
      const double cos_max = 1.0 - omega / (2.0 * obdeect::stream::pi);
      const double cos_theta = 1.0 - proposal_draw[0] * (1.0 - cos_max);
      const Vec3 photon_direction =
          obdeect::stream::direction_about(target_axis, target_basis, cos_theta,
                                           std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta)),
                                           obdeect::stream::two_pi * proposal_draw[1]);
      const auto compatible_draw = draw(input, telescope_id, serial, sampler_stream_energy);
      // The compatible ring can pass through the narrow peak around the shower axis.
      // Use a wrapped Cauchy around that closest point plus a uniform component.
      const double phi = compatible_draw[1] < 0.75
                             ? 2.0 * std::atan(angle_scale * std::tan(obdeect::stream::pi *
                                                                      (compatible_draw[0] - 0.5)))
                             : obdeect::stream::two_pi * compatible_draw[0];
      const double half_sine = std::sin(0.5 * phi);
      const double half_cosine = std::cos(0.5 * phi);
      const double azimuth_ratio =
          0.25 +
          0.75 * angle_scale /
              (half_sine * half_sine + angle_scale * angle_scale * half_cosine * half_cosine);
      const Vec3 compatible_electron = obdeect::stream::direction_about(
          photon_direction, lateral_basis(photon_direction, input.shower_axis), cos_cone_angle,
          sin_cone_angle, phi);
      const double theta_e = electron_angle(compatible_electron, input.shower_axis);
      const double compatible_cosine = std::cos(theta_e);
      if (compatible_cosine <= input.minimum_axis_cosine ||
          !points_toward_target(position, photon_direction, *target, input.refraction_margin_rad))
        continue;
      const double angular_pdf = angle_distribution.density_per_solid_angle(theta_e);
      const double w_e = reduced_angle(energy, theta_e);
      const LateralScales target_scales = lateral_scales(energy, w_e, age);
      const Basis electron_basis = lateral_basis(input.shower_axis, compatible_electron);
      const Vec3 coordinates = lateral_coordinates(position, axis_position, electron_basis);
      const double target_pdf =
          lateral_density_per_m2(target_scales, rho, x_cdf, coordinates.x, coordinates.y);
      if (!(proposal_lateral_pdf > 0.0 && target_pdf > 0.0 && angular_pdf > 0.0))
        continue;
      const double weight =
          count * prepared.delta_depth * cherenkov_per_m / (100.0 * rho * compatible_cosine * n);
      const double corrected =
          weight * omega * angular_pdf * target_pdf / (proposal_lateral_pdf * azimuth_ratio);
      const auto wavelength_draw = draw(input, telescope_id, serial, sampler_stream_depth);
      const double wavelength = sample_cherenkov_wavelength_nm(wavelength_draw[0], wavelengths);
      emit(CherenkovPhoton{
          position, photon_direction,
          planar_front_emission_time_ns(input.front_time_ns, position, core, input.shower_axis),
          wavelength, corrected});
    }
  };
  if (profile != nullptr) {
    for (std::size_t iz = 0; iz < input.depth_strata; ++iz) {
      prepare_stratum(prepared, *profile, thresholds, target != nullptr, iz, sample_band);
    }
  } else {
    for (const auto &band : prepared.bands) {
      sample_band(band);
    }
  }
}

} // namespace detail

// Direct emission through the modelled particle distributions and Cherenkov cone.
template <class Emit>
void sample_forward(const ShowerSamplingInput &input,
                    const obdeect::propagation::AtmosphereProfile &profile, Emit &&emit,
                    std::span<const double> energy_thresholds_mev = default_energy_thresholds_mev,
                    const LateralXCdf &x_cdf = figure8_x_cdf_v1()) {
  detail::sample_event(detail::prepare_event(input, profile, energy_thresholds_mev), x_cdf, 0,
                       nullptr, std::forward<Emit>(emit), &profile, energy_thresholds_mev);
}

// One event's atmosphere and particle distributions, reusable across telescope targets.
class PreparedTargetedShower {
public:
  PreparedTargetedShower(
      const ShowerSamplingInput &input, const obdeect::propagation::AtmosphereProfile &profile,
      std::span<const double> energy_thresholds_mev = default_energy_thresholds_mev)
      : event_(detail::prepare_event(input, profile, energy_thresholds_mev)) {
    for (std::size_t iz = 0; iz < input.depth_strata; ++iz) {
      detail::prepare_stratum(
          event_, profile, energy_thresholds_mev, true, iz,
          [&](detail::PreparedBand band) { event_.bands.push_back(std::move(band)); });
    }
  }

  template <class Emit>
  void sample(const TelescopeTarget &target, Emit &&emit,
              const LateralXCdf &x_cdf = figure8_x_cdf_v1()) const {
    detail::validate_target(target);
    detail::sample_event(event_, x_cdf, target.telescope_id, &target, std::forward<Emit>(emit));
  }

private:
  detail::PreparedEvent event_;
};

// Telescope-targeted proposal. `refraction_margin_rad` must bound the angular
// displacement for every ray in the configured atmosphere and sampled geometry.
template <class Emit>
void sample_targeted(const ShowerSamplingInput &input,
                     const obdeect::propagation::AtmosphereProfile &profile,
                     const TelescopeTarget &target, Emit &&emit,
                     std::span<const double> energy_thresholds_mev = default_energy_thresholds_mev,
                     const LateralXCdf &x_cdf = figure8_x_cdf_v1()) {
  detail::validate_target(target);
  detail::sample_event(detail::prepare_event(input, profile, energy_thresholds_mev), x_cdf,
                       target.telescope_id, &target, std::forward<Emit>(emit), &profile,
                       energy_thresholds_mev);
}

} // namespace obdeect::shower
