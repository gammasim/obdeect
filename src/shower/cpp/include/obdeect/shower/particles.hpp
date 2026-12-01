#pragma once

// Scalar reference implementation of the published charged-particle model in
// de Naurois & Rolland, arXiv:0907.2610v3, equations 1–18. Depth is measured
// from first interaction in radiation lengths (X0 = 36.66 g cm^-2). Particle
// energies are kinetic energies in MeV; primary energy is in MeV. Lateral
// displacements are returned in metres after conversion from g cm^-2 using the
// local air density in g cm^-3.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace obdeect::shower {

inline constexpr double radiation_length_g_cm2 = 36.66;
inline constexpr int figure8_x_cdf_version = 1;
inline constexpr std::array<double, 9> default_energy_thresholds_mev{
    10.0, 20.0, 40.0, 80.0, 150.0, 300.0, 600.0, 1000.0, 2000.0};

struct ParticleBand {
  double min_kinetic_energy_mev{};
  double max_kinetic_energy_mev{}; // infinity for the last band
  double expected_count{};
};

struct LateralScales {
  double mean_x_g_cm2{};
  double sigma_x_g_cm2{};
  double sigma_y_g_cm2{};
};

struct LateralOffset {
  double x_m{};
  double y_m{};
};

namespace detail {

inline void require_positive_finite(double value, const char *name) {
  if (!(value > 0.0) || !std::isfinite(value))
    throw std::invalid_argument(name);
}

inline double longitudinal_raw(double primary_mev, double depth_x0, double threshold_mev) {
  if (depth_x0 == 0.0)
    return 2.0;
  const double y = std::log(primary_mev / 83.0);
  const double log_e = std::log(threshold_mev);
  const double a = (1.058 + 0.014 * y) + 0.016 * std::pow(std::abs(log_e - 6.0), 1.5);
  const double b = 2.55 + 0.067 * log_e;
  const double c = 0.97 * y - 1.43 + 0.137 * log_e - (0.0712 + 0.0005 * y) * log_e * log_e;
  if (!(y > 0.0) || !(c > 0.0) || !(b > 1.0))
    throw std::domain_error("primary energy is outside the longitudinal model range");
  const double age = b / (1.0 + c * (b - 1.0) / depth_x0);
  const double first = a / std::sqrt(y);
  const double exponent = depth_x0 * (1.0 - b / (b - 1.0) * std::log(age));
  const double result = first * std::exp(exponent) + (2.0 - first) * std::exp(-depth_x0);
  return std::max(0.0, result);
}

struct AngleLaw {
  double p0, p1, p2, p3;
};

inline AngleLaw angle_law(double energy_mev) {
  return energy_mev < 300.0 ? AngleLaw{1.55, 0.29, 2.5, 0.73} : AngleLaw{1.16, 0.50, 1.8, 0.57};
}

inline double angle_unnormalized(double q, const AngleLaw &p) {
  const double z = p.p0 + p.p1 * q + p.p2 * std::atan(q - p.p3);
  return std::exp(-0.5 * z * z);
}

template <class F> double simpson(F &&f, double lo, double hi, int steps = 2048) {
  const double h = (hi - lo) / steps;
  double sum = f(lo) + f(hi);
  for (int i = 1; i < steps; ++i)
    sum += (i % 2 == 0 ? 2.0 : 4.0) * f(lo + i * h);
  return sum * h / 3.0;
}

inline double angle_log_lower(double mean_w, double min_log10_u) {
  require_positive_finite(mean_w, "mean reduced angle must be positive and finite");
  if (!std::isfinite(min_log10_u))
    throw std::invalid_argument("minimum log10(u) must be finite");
  return min_log10_u;
}

inline double angle_log_upper(double energy_mev, double mean_w) {
  const double w_max = 4.0 * std::pow(energy_mev / 21.0, 2.0); // theta = pi
  return std::log10(w_max / mean_w);
}

inline double normalized_angle_log_pdf(double q, double energy_mev, double mean_w,
                                       double min_log10_u) {
  const double lo = angle_log_lower(mean_w, min_log10_u);
  const double hi = angle_log_upper(energy_mev, mean_w);
  if (!(hi > lo))
    throw std::domain_error("angle cutoff excludes the physical angular range");
  if (q < lo || q > hi)
    return 0.0;
  const auto law = angle_law(energy_mev);
  const double norm = simpson([&](double x) { return angle_unnormalized(x, law); }, lo, hi);
  return angle_unnormalized(q, law) / norm;
}

inline double sample_angle_q(double energy_mev, double mean_w, double uniform, double min_log10_u) {
  if (!(uniform >= 0.0 && uniform <= 1.0) || !std::isfinite(uniform))
    throw std::invalid_argument("uniform variate must be in [0,1]");
  const double lo = angle_log_lower(mean_w, min_log10_u);
  const double hi = angle_log_upper(energy_mev, mean_w);
  if (!(hi > lo))
    throw std::domain_error("angle cutoff excludes the physical angular range");
  const auto law = angle_law(energy_mev);
  const double norm = simpson([&](double x) { return angle_unnormalized(x, law); }, lo, hi);
  const double target = uniform * norm;
  double left = lo, right = hi;
  for (int i = 0; i < 52; ++i) {
    const double mid = 0.5 * (left + right);
    const double area = simpson([&](double x) { return angle_unnormalized(x, law); }, lo, mid, 256);
    if (area < target)
      left = mid;
    else
      right = mid;
  }
  return 0.5 * (left + right);
}

} // namespace detail

// Equation 2: shower age measured from the first interaction. At zero depth the
// limiting age is zero; for positive depth it tends to the paper's b parameter.
inline double shower_age(double primary_energy_mev, double depth_x0) {
  detail::require_positive_finite(primary_energy_mev, "primary energy must be positive and finite");
  if (!(depth_x0 >= 0.0) || !std::isfinite(depth_x0))
    throw std::invalid_argument("depth must be finite and nonnegative");
  if (depth_x0 == 0.0)
    return 0.0;
  const double y = std::log(primary_energy_mev / 83.0);
  constexpr double b = 2.66;
  const double c = 0.97 * y - 1.32;
  if (!(y > 0.0) || !(c > 0.0))
    throw std::domain_error("primary energy is outside the longitudinal model range");
  return b / (1.0 + c * (b - 1.0) / depth_x0);
}

// Equation 2 with the threshold-specific b and c coefficients of equation 5.
// This is the age associated with the longitudinal profile N(E >= threshold).
inline double threshold_shower_age(double primary_energy_mev, double threshold_kinetic_mev,
                                   double depth_x0) {
  detail::require_positive_finite(primary_energy_mev, "primary energy must be positive and finite");
  detail::require_positive_finite(threshold_kinetic_mev,
                                  "energy threshold must be positive and finite");
  if (!(depth_x0 >= 0.0) || !std::isfinite(depth_x0))
    throw std::invalid_argument("depth must be finite and nonnegative");
  if (depth_x0 == 0.0)
    return 0.0;
  const double y = std::log(primary_energy_mev / 83.0);
  const double log_e = std::log(threshold_kinetic_mev);
  const double b = 2.55 + 0.067 * log_e;
  const double c = 0.97 * y - 1.43 + 0.137 * log_e - (0.0712 + 0.0005 * y) * log_e * log_e;
  if (!(y > 0.0) || !(c > 0.0) || !(b > 1.0))
    throw std::domain_error("primary or particle energy is outside the longitudinal model range");
  return b / (1.0 + c * (b - 1.0) / depth_x0);
}

// Equations 1 and 5: expected number of charged particles above a kinetic-energy
// threshold at the specified depth after first interaction.
inline double longitudinal_count_above(double primary_energy_mev, double depth_x0,
                                       double threshold_kinetic_mev) {
  detail::require_positive_finite(primary_energy_mev, "primary energy must be positive and finite");
  detail::require_positive_finite(threshold_kinetic_mev,
                                  "energy threshold must be positive and finite");
  if (!(depth_x0 >= 0.0) || !std::isfinite(depth_x0))
    throw std::invalid_argument("depth must be finite and nonnegative");
  return detail::longitudinal_raw(primary_energy_mev, depth_x0, threshold_kinetic_mev);
}

// Difference cumulative counts into adjacent energy bands. The isotonic
// correction is the equal-weight pool-adjacent-violators projection onto the
// physically required nonincreasing sequence; its size should be recorded by
// callers when studying energies where the independent fits cross.
inline std::vector<ParticleBand>
particle_bands(double primary_energy_mev, double depth_x0,
               std::span<const double> thresholds_mev = default_energy_thresholds_mev,
               double *monotonic_correction = nullptr) {
  if (thresholds_mev.empty())
    throw std::invalid_argument("at least one particle-energy threshold is required");
  std::vector<double> counts;
  counts.reserve(thresholds_mev.size());
  for (std::size_t i = 0; i < thresholds_mev.size(); ++i) {
    detail::require_positive_finite(thresholds_mev[i], "thresholds must be positive and finite");
    if (i && !(thresholds_mev[i] > thresholds_mev[i - 1]))
      throw std::invalid_argument("thresholds must be strictly increasing");
    counts.push_back(longitudinal_count_above(primary_energy_mev, depth_x0, thresholds_mev[i]));
  }
  // PAVA blocks hold (mean, weight, first index, last index).
  struct Block {
    double mean;
    std::size_t weight, first, last;
  };
  std::vector<Block> blocks;
  for (std::size_t i = 0; i < counts.size(); ++i) {
    blocks.push_back({counts[i], 1, i, i});
    while (blocks.size() >= 2 && blocks[blocks.size() - 2].mean < blocks.back().mean) {
      const auto b = blocks.back();
      blocks.pop_back();
      auto &a = blocks.back();
      a.mean = (a.mean * a.weight + b.mean * b.weight) / (a.weight + b.weight);
      a.weight += b.weight;
      a.last = b.last;
    }
  }
  for (const auto &b : blocks)
    std::fill(counts.begin() + static_cast<std::ptrdiff_t>(b.first),
              counts.begin() + static_cast<std::ptrdiff_t>(b.last + 1), b.mean);
  if (monotonic_correction) {
    *monotonic_correction = 0.0;
    for (std::size_t i = 0; i < counts.size(); ++i)
      *monotonic_correction += std::abs(
          counts[i] - longitudinal_count_above(primary_energy_mev, depth_x0, thresholds_mev[i]));
  }
  std::vector<ParticleBand> result;
  result.reserve(thresholds_mev.size());
  for (std::size_t i = 0; i < thresholds_mev.size(); ++i) {
    const double upper = i + 1 < thresholds_mev.size() ? thresholds_mev[i + 1]
                                                       : std::numeric_limits<double>::infinity();
    const double count = i + 1 < counts.size() ? counts[i] - counts[i + 1] : counts[i];
    result.push_back({thresholds_mev[i], upper, std::max(0.0, count)});
  }
  return result;
}

// Equation 7 with the shower-age dependence of equations 8–9. The returned
// reduced angle w is dimensionless and is 2(1-cos(theta))*(E/21 MeV)^2.
inline double mean_reduced_angle(double kinetic_energy_mev, double age) {
  detail::require_positive_finite(kinetic_energy_mev,
                                  "particle energy must be positive and finite");
  if (!(age > 0.0) || !std::isfinite(age))
    throw std::invalid_argument("shower age must be positive and finite");
  const double l = std::log(age);
  const double p0 = 0.506 * std::exp(0.351 * l - 0.147 * l * l);
  const double p1 = 144.0 * std::exp(0.33 * l - 0.11 * l * l);
  const double p2 = 0.887 * std::exp(0.0507 * l - 0.014 * l * l);
  return p0 / std::pow(1.0 + p1 / kinetic_energy_mev, p2);
}

inline double reduced_angle(double kinetic_energy_mev, double theta_rad) {
  detail::require_positive_finite(kinetic_energy_mev,
                                  "particle energy must be positive and finite");
  if (!(theta_rad >= 0.0 && theta_rad <= std::acos(-1.0)) || !std::isfinite(theta_rad))
    throw std::invalid_argument("particle angle must be in [0, pi]");
  return 2.0 * (1.0 - std::cos(theta_rad)) * std::pow(kinetic_energy_mev / 21.0, 2.0);
}

inline double sample_particle_angle(double primary_energy_mev, double kinetic_energy_mev,
                                    double age, double uniform, double min_log10_u = -12.0) {
  const double mean = mean_reduced_angle(kinetic_energy_mev, age);
  const double q = detail::sample_angle_q(kinetic_energy_mev, mean, uniform, min_log10_u);
  const double w = mean * std::pow(10.0, q);
  const double cos_theta = 1.0 - 0.5 * w * std::pow(21.0 / kinetic_energy_mev, 2.0);
  (void)primary_energy_mev; // Equation 8 is independent of primary energy.
  return std::acos(std::clamp(cos_theta, -1.0, 1.0));
}

// Reusable, normalized Eq. 11 law. Construct once per particle-energy/age band
// and reuse in the sampling loop; the tabulated CDF keeps per-draw work bounded.
class ParticleAngleDistribution {
public:
  ParticleAngleDistribution(double primary_energy_mev, double kinetic_energy_mev, double age,
                            double min_log10_u = -12.0, bool build_inverse_cdf = true)
      : kinetic_energy_mev_(kinetic_energy_mev),
        mean_w_(mean_reduced_angle(kinetic_energy_mev, age)), min_log10_u_(min_log10_u),
        has_inverse_cdf_(build_inverse_cdf) {
    detail::require_positive_finite(primary_energy_mev,
                                    "primary energy must be positive and finite");
    lo_ = detail::angle_log_lower(mean_w_, min_log10_u_);
    hi_ = detail::angle_log_upper(kinetic_energy_mev_, mean_w_);
    if (!(hi_ > lo_))
      throw std::domain_error("angle cutoff excludes the physical angular range");
    constexpr int steps = 4096;
    q_.reserve(steps + 1);
    density_.reserve(steps + 1);
    if (build_inverse_cdf)
      cdf_.reserve(steps + 1);
    const auto law = detail::angle_law(kinetic_energy_mev_);
    const double dq = (hi_ - lo_) / steps;
    q_step_ = dq;
    for (int i = 0; i <= steps; ++i) {
      const double q = lo_ + i * dq;
      q_.push_back(q);
      density_.push_back(detail::angle_unnormalized(q, law));
    }
    double norm = 0.0;
    if (build_inverse_cdf)
      cdf_.push_back(norm);
    for (int i = 1; i <= steps; ++i) {
      norm += 0.5 * (density_[i - 1] + density_[i]) * dq;
      if (build_inverse_cdf)
        cdf_.push_back(norm);
    }
    detail::require_positive_finite(norm, "angle density has zero integral over physical support");
    for (double &p : density_)
      p /= norm;
    if (build_inverse_cdf)
      for (double &p : cdf_)
        p /= norm;
  }

  [[nodiscard]] double sample(double uniform) const {
    if (!has_inverse_cdf_)
      throw std::logic_error("angle distribution was built for density evaluation only");
    if (!(uniform >= 0.0 && uniform <= 1.0) || !std::isfinite(uniform))
      throw std::invalid_argument("uniform variate must be in [0,1]");
    const auto it = std::upper_bound(cdf_.begin(), cdf_.end(), uniform);
    if (it == cdf_.begin())
      return theta_from_q(q_.front());
    if (it == cdf_.end())
      return theta_from_q(q_.back());
    const auto i = static_cast<std::size_t>(it - cdf_.begin() - 1);
    const double area = uniform - cdf_[i];
    const double width = q_[i + 1] - q_[i];
    const double slope = (density_[i + 1] - density_[i]) / width;
    double offset = 0.0;
    if (std::abs(slope) < 1e-14) {
      offset = area / density_[i];
    } else {
      const double discriminant = density_[i] * density_[i] + 2.0 * slope * area;
      offset = 2.0 * area / (density_[i] + std::sqrt(std::max(0.0, discriminant)));
    }
    return theta_from_q(q_[i] + std::clamp(offset, 0.0, width));
  }

  [[nodiscard]] double density_per_solid_angle(double theta_rad) const {
    const double w = reduced_angle(kinetic_energy_mev_, theta_rad);
    if (!(w > 0.0))
      return 0.0;
    const double q = std::log10(w / mean_w_);
    if (q < lo_ || q > hi_)
      return 0.0;
    if (q == hi_)
      return density_.back() /
             (2.0 * std::acos(-1.0) * std::log(10.0) * (1.0 - std::cos(theta_rad)));
    const auto last_cell = q_.size() - 2;
    std::size_t i = std::min(static_cast<std::size_t>((q - lo_) / q_step_), last_cell);
    // Correct the arithmetic estimate against stored knots. This keeps the
    // binary-search bracket semantics even when q rounds onto a grid boundary.
    while (i > 0 && q < q_[i])
      --i;
    while (i < last_cell && q >= q_[i + 1])
      ++i;
    const double f = i + 1 < q_.size() ? (q - q_[i]) / (q_[i + 1] - q_[i]) : 0.0;
    const double p_q =
        i + 1 < q_.size() ? std::lerp(density_[i], density_[i + 1], f) : density_.back();
    return p_q / (2.0 * std::acos(-1.0) * std::log(10.0) * (1.0 - std::cos(theta_rad)));
  }

private:
  [[nodiscard]] double theta_from_q(double q) const {
    const double w = mean_w_ * std::pow(10.0, q);
    const double cos_theta = 1.0 - 0.5 * w * std::pow(21.0 / kinetic_energy_mev_, 2.0);
    return std::acos(std::clamp(cos_theta, -1.0, 1.0));
  }
  double kinetic_energy_mev_, mean_w_, min_log10_u_, lo_{}, hi_{}, q_step_{};
  bool has_inverse_cdf_;
  std::vector<double> q_, density_, cdf_;
};

// Equation 11 density transformed to solid angle; units are sr^-1. The azimuth
// is uniform. The lower log10(u) cutoff is part of the normalized model.
inline double particle_angle_density_per_solid_angle(double primary_energy_mev,
                                                     double kinetic_energy_mev, double age,
                                                     double theta_rad, double min_log10_u = -12.0) {
  (void)primary_energy_mev;
  const double w = reduced_angle(kinetic_energy_mev, theta_rad);
  if (!(w > 0.0))
    return 0.0;
  const double mean = mean_reduced_angle(kinetic_energy_mev, age);
  const double q = std::log10(w / mean);
  const double p_q = detail::normalized_angle_log_pdf(q, kinetic_energy_mev, mean, min_log10_u);
  if (p_q == 0.0)
    return 0.0;
  return p_q / (2.0 * std::acos(-1.0) * std::log(10.0) * (1.0 - std::cos(theta_rad)));
}

// Equations 13–16. w is the reduced angle from equation 6, not u=w/<w>.
inline LateralScales lateral_scales(double kinetic_energy_mev, double w, double age) {
  detail::require_positive_finite(kinetic_energy_mev,
                                  "particle energy must be positive and finite");
  if (!(w >= 0.0) || !std::isfinite(w) || !(age >= 0.0) || !std::isfinite(age))
    throw std::invalid_argument("reduced angle and shower age must be finite and nonnegative");
  if (w == 0.0 || age == 0.0)
    return {0.0, 0.0, 0.0};
  const double log_e = std::log(kinetic_energy_mev);
  const double energy_factor_x =
      21.0 / kinetic_energy_mev * std::exp(0.47 * log_e - 0.023 * log_e * log_e);
  const double energy_factor_sx =
      21.0 / kinetic_energy_mev * std::exp(0.55 * log_e - 0.028 * log_e * log_e);
  const double energy_factor_sy =
      21.0 / kinetic_energy_mev * std::exp(0.675 * log_e - 0.035 * log_e * log_e);
  const double log_w = std::log(std::max(w, std::numeric_limits<double>::min()));
  const double mean_x = 24.3 * std::exp(0.63 * log_w + 0.025 * log_w * log_w) *
                        (1.0 + 0.2 * std::pow(age, 4.6)) *
                        (-std::expm1(-0.11 * std::pow(age, 0.7))) * energy_factor_x;
  const double sigma_x = 28.7 * std::exp(0.085 * log_w) * (1.0 + 0.9 * std::pow(w, 0.6)) *
                         (1.0 + 0.37 * std::pow(age, 3.9)) *
                         (-std::expm1(-0.03 * std::pow(age, 0.8))) * energy_factor_sx;
  const double sigma_y = 2.65 * std::exp(0.03 * log_w) * (1.0 + 0.51 * std::pow(w, 0.5)) *
                         (1.0 + 0.2 * std::pow(age, 4.5)) * (-std::expm1(-0.2 * age)) *
                         energy_factor_sy;
  return {mean_x, sigma_x, sigma_y};
}

// Symmetric reduced-Y density from equation 18, normalized by numerical
// integration. The density is per unit Yr.
inline double reduced_y_density(double yr) {
  if (!std::isfinite(yr) || std::abs(yr) > 64.0)
    return 0.0;
  const auto unnormalized = [](double y) {
    return std::exp(-2.5 * y * y / (0.2 + std::pow(std::abs(y), 1.4)));
  };
  static const double norm = detail::simpson(unnormalized, -64.0, 64.0, 16384);
  return unnormalized(yr) / norm;
}

namespace detail {
struct ReducedYCdf {
  std::vector<double> x;
  std::vector<double> cdf;
  ReducedYCdf() {
    constexpr int steps = 16384;
    constexpr double lo = -64.0, hi = 64.0;
    const double dx = (hi - lo) / steps;
    x.reserve(steps + 1);
    cdf.reserve(steps + 1);
    x.push_back(lo);
    cdf.push_back(0.0);
    double previous = reduced_y_density(lo);
    for (int i = 1; i <= steps; ++i) {
      const double next_x = lo + i * dx;
      const double next = reduced_y_density(next_x);
      x.push_back(next_x);
      cdf.push_back(cdf.back() + 0.5 * (previous + next) * dx);
      previous = next;
    }
    const double total = cdf.back();
    for (double &p : cdf)
      p /= total;
  }
  double sample(double p) const {
    if (!(p >= 0.0 && p <= 1.0) || !std::isfinite(p))
      throw std::invalid_argument("uniform variate must be in [0,1]");
    const auto it = std::upper_bound(cdf.begin(), cdf.end(), p);
    if (it == cdf.begin())
      return x.front();
    if (it == cdf.end())
      return x.back();
    const auto i = static_cast<std::size_t>(it - cdf.begin() - 1);
    const double f = (p - cdf[i]) / (cdf[i + 1] - cdf[i]);
    return std::lerp(x[i], x[i + 1], f);
  }
};
inline const ReducedYCdf &reduced_y_cdf() {
  static const ReducedYCdf table;
  return table;
}
} // namespace detail

// Figure 8 digitization. Log-count points were traced from the published plot
// over -12 <= Xr <= 12. The negative and positive sides were independently
// rescaled to reproduce the paper's reported mean and RMS, then normalized as
// a piecewise-linear density. Tails outside the plotted range are truncated.
// The table is deliberately versioned: replacing it requires a new artifact
// version and provenance note.
class LateralXCdf {
public:
  struct Point {
    double x;
    double density;
  };

  explicit LateralXCdf(std::span<const Point> points) {
    if (points.size() < 2)
      throw std::invalid_argument("X lateral table needs at least two points");
    x_.reserve(points.size());
    density_.reserve(points.size());
    cdf_.reserve(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
      const auto p = points[i];
      if (!std::isfinite(p.x) || !(p.density >= 0.0) || !std::isfinite(p.density) ||
          (i && !(p.x > points[i - 1].x)))
        throw std::invalid_argument(
            "X lateral table must have increasing x and finite nonnegative density");
      x_.push_back(p.x);
      density_.push_back(p.density);
    }
    cdf_.push_back(0.0);
    for (std::size_t i = 1; i < x_.size(); ++i)
      cdf_.push_back(cdf_.back() + 0.5 * (density_[i - 1] + density_[i]) * (x_[i] - x_[i - 1]));
    const double norm = cdf_.back();
    detail::require_positive_finite(norm, "X lateral density must have positive integral");
    for (double &v : density_)
      v /= norm;
    for (double &v : cdf_)
      v /= norm;
  }

  [[nodiscard]] double pdf(double x) const {
    if (x < x_.front() || x > x_.back())
      return 0.0;
    const auto upper = std::upper_bound(x_.begin(), x_.end(), x);
    if (upper == x_.begin())
      return density_.front();
    if (upper == x_.end())
      return density_.back();
    const auto i = static_cast<std::size_t>(upper - x_.begin() - 1);
    const double f = (x - x_[i]) / (x_[i + 1] - x_[i]);
    return std::lerp(density_[i], density_[i + 1], f);
  }

  [[nodiscard]] double sample(double uniform) const {
    if (!(uniform >= 0.0 && uniform <= 1.0) || !std::isfinite(uniform))
      throw std::invalid_argument("uniform variate must be in [0,1]");
    const double target = uniform;
    const auto upper = std::upper_bound(cdf_.begin(), cdf_.end(), target);
    if (upper == cdf_.begin())
      return x_.front();
    if (upper == cdf_.end())
      return x_.back();
    const auto i = static_cast<std::size_t>(upper - cdf_.begin() - 1);
    const double area = target - cdf_[i];
    const double width = x_[i + 1] - x_[i];
    const double slope = (density_[i + 1] - density_[i]) / width;
    if (std::abs(slope) < 1e-14)
      return x_[i] + area / density_[i];
    const double dx =
        (-density_[i] + std::sqrt(density_[i] * density_[i] + 2.0 * slope * area)) / slope;
    return x_[i] + std::clamp(dx, 0.0, width);
  }

  [[nodiscard]] double mean() const {
    double value = 0.0;
    for (std::size_t i = 1; i < x_.size(); ++i) {
      const double dx = x_[i] - x_[i - 1];
      value += dx / 6.0 *
               (2.0 * x_[i - 1] * density_[i - 1] + x_[i - 1] * density_[i] +
                x_[i] * density_[i - 1] + 2.0 * x_[i] * density_[i]);
    }
    return value;
  }

  [[nodiscard]] double variance() const {
    double second = 0.0;
    for (std::size_t i = 1; i < x_.size(); ++i) {
      const double dx = x_[i] - x_[i - 1];
      const double a = x_[i - 1], b = x_[i];
      const double fa = density_[i - 1], fb = density_[i];
      second +=
          dx / 12.0 * ((3 * a * a + 2 * a * b + b * b) * fa + (a * a + 2 * a * b + 3 * b * b) * fb);
    }
    const double m = mean();
    return second - m * m;
  }

private:
  std::vector<double> x_, density_, cdf_;
};

inline const LateralXCdf &figure8_x_cdf_v1() {
  // Approximate trace of Figure 8's Xr histogram in log10(count) space. The
  // separate side factors (3.35 and 4.88) were fitted with an incorrect second moment;
  // normalization is in LateralXCdf. Truncation limits are the visible figure.
  static constexpr std::array<LateralXCdf::Point, 25> points{
      {{-12, 0.0000335}, {-11, 0.0000335}, {-10, 0.000067}, {-9, 0.0001005}, {-8, 0.0001675},
       {-7, 0.000335},   {-6, 0.00067},    {-5, 0.001675},  {-4, 0.00335},   {-3, 0.0134},
       {-2, 0.1005},     {-1, 0.67},       {0, 1.0},        {0.5, 0.5},      {1, 0.2},
       {2, 0.1952},      {3, 0.0732},      {4, 0.02928},    {5, 0.00976},    {6, 0.00488},
       {7, 0.001464},    {8, 0.000488},    {9, 0.0001464},  {10, 0.0000488}, {12, 0.00000488}}};
  static const LateralXCdf cdf(points);
  return cdf;
}

inline LateralOffset sample_lateral(const LateralScales &scales, double air_density_g_cm3,
                                    const LateralXCdf &x_cdf, double uniform_x, double uniform_y) {
  detail::require_positive_finite(air_density_g_cm3, "air density must be positive and finite");
  detail::require_positive_finite(scales.sigma_x_g_cm2,
                                  "lateral X width must be positive and finite");
  detail::require_positive_finite(scales.sigma_y_g_cm2,
                                  "lateral Y width must be positive and finite");
  constexpr double grammage_to_cm = 1.0; // g cm^-2 / (g cm^-3) = cm
  const double x_cm = (scales.mean_x_g_cm2 + scales.sigma_x_g_cm2 * x_cdf.sample(uniform_x)) /
                      air_density_g_cm3 * grammage_to_cm;
  const double yr = detail::reduced_y_cdf().sample(uniform_y);
  return {x_cm / 100.0, (scales.sigma_y_g_cm2 / air_density_g_cm3) * yr / 100.0};
}

inline double lateral_density_per_m2(const LateralScales &scales, double air_density_g_cm3,
                                     const LateralXCdf &x_cdf, double x_m, double y_m) {
  detail::require_positive_finite(air_density_g_cm3, "air density must be positive and finite");
  detail::require_positive_finite(scales.sigma_x_g_cm2,
                                  "lateral X width must be positive and finite");
  detail::require_positive_finite(scales.sigma_y_g_cm2,
                                  "lateral Y width must be positive and finite");
  const double sx_m = scales.sigma_x_g_cm2 / air_density_g_cm3 / 100.0;
  const double sy_m = scales.sigma_y_g_cm2 / air_density_g_cm3 / 100.0;
  const double xr = (x_m * 100.0 * air_density_g_cm3 - scales.mean_x_g_cm2) / scales.sigma_x_g_cm2;
  const double yr = y_m / sy_m;
  return x_cdf.pdf(xr) * reduced_y_density(yr) / (sx_m * sy_m);
}

} // namespace obdeect::shower
