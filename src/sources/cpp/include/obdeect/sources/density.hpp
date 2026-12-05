#pragma once

// Densities, pulse and spectrum shapes and angular profiles (docs/sources/spec/distributions.md).

#include "obdeect/sources/vec3.hpp"

#include "obdeect/stream/wavelength.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace obdeect::sources {

using Uniforms = std::array<double, 4>;

// FWHM to sigma of a Gaussian.
inline constexpr double fwhm_per_sigma = 2.35482004503095;

// Inverse of the standard normal distribution function (relative error ~1e-15).
inline double normal_quantile(double p) {
  if (!(p > 0.0))
    return p == 0.0 ? -std::numeric_limits<double>::infinity()
                    : std::numeric_limits<double>::quiet_NaN();
  if (!(p < 1.0))
    return p == 1.0 ? std::numeric_limits<double>::infinity()
                    : std::numeric_limits<double>::quiet_NaN();
  constexpr double a[] = {-3.969683028665376e+01, 2.209460984245205e+02,  -2.759285104469687e+02,
                          1.383577518672690e+02,  -3.066479806614716e+01, 2.506628277459239e+00};
  constexpr double b[] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                          6.680131188771972e+01, -1.328068155288572e+01};
  constexpr double c[] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
                          -2.549732539343734e+00, 4.374664141464968e+00,  2.938163982698783e+00};
  constexpr double d[] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
                          3.754408661907416e+00};
  constexpr double p_low = 0.02425;
  double x;
  if (p < p_low) {
    const double q = std::sqrt(-2.0 * std::log(p));
    x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
  } else if (p <= 1.0 - p_low) {
    const double q = p - 0.5;
    const double r = q * q;
    x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
  } else {
    const double q = std::sqrt(-2.0 * std::log(1.0 - p));
    x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
  }
  // Two Halley steps bring the approximation to machine precision.
  for (int step = 0; step < 2; ++step) {
    const double e = 0.5 * std::erfc(-x / std::sqrt(2.0)) - p;
    const double u = e * std::sqrt(two_pi) * std::exp(0.5 * x * x);
    x -= u / (1.0 + 0.5 * x * u);
  }
  return x;
}

// Unnormalised density, piecewise linear between nodes, zero outside [x_0, x_n].
class LinearDensity {
public:
  LinearDensity() = default;
  LinearDensity(std::vector<double> x, std::vector<double> y) : x_(std::move(x)), y_(std::move(y)) {
    if (x_.size() < 2 || x_.size() != y_.size())
      throw std::invalid_argument("a tabulated density needs at least two nodes of equal count");
    for (std::size_t i = 0; i < x_.size(); ++i) {
      if (!std::isfinite(x_[i]) || !std::isfinite(y_[i]))
        throw std::invalid_argument("a tabulated density needs finite values");
      if (y_[i] < 0.0)
        throw std::invalid_argument("a tabulated density needs non-negative values");
      if (i > 0 && !(x_[i] > x_[i - 1]))
        throw std::invalid_argument("the abscissae of a tabulated density must increase");
    }
    cumulative_.assign(x_.size(), 0.0);
    for (std::size_t i = 1; i < x_.size(); ++i) {
      cumulative_[i] = cumulative_[i - 1] + 0.5 * (y_[i] + y_[i - 1]) * (x_[i] - x_[i - 1]);
      maximum_ = std::max(maximum_, y_[i]);
    }
    maximum_ = std::max(maximum_, y_[0]);
    if (!std::isfinite(cumulative_.back()) || !(cumulative_.back() > 0.0))
      throw std::invalid_argument("a tabulated density needs a positive, finite integral");
  }

  [[nodiscard]] bool empty() const { return x_.empty(); }
  [[nodiscard]] double integral() const { return cumulative_.empty() ? 0.0 : cumulative_.back(); }
  [[nodiscard]] double maximum() const { return maximum_; }
  [[nodiscard]] double lower() const { return x_.empty() ? 0.0 : x_.front(); }
  [[nodiscard]] double upper() const { return x_.empty() ? 0.0 : x_.back(); }
  [[nodiscard]] const std::vector<double> &nodes_x() const { return x_; }
  [[nodiscard]] const std::vector<double> &nodes_y() const { return y_; }

  [[nodiscard]] double at(double x) const {
    if (x_.empty() || x < x_.front() || x > x_.back())
      return 0.0;
    const std::size_t i = segment_of(x);
    const double s = x - x_[i];
    return y_[i] + (y_[i + 1] - y_[i]) / (x_[i + 1] - x_[i]) * s;
  }

  // Integral from the first node to x.
  [[nodiscard]] double cdf(double x) const {
    if (x_.empty() || x <= x_.front())
      return 0.0;
    if (x >= x_.back())
      return cumulative_.back();
    const std::size_t i = segment_of(x);
    const double s = x - x_[i];
    const double slope = (y_[i + 1] - y_[i]) / (x_[i + 1] - x_[i]);
    return cumulative_[i] + y_[i] * s + 0.5 * slope * s * s;
  }

  // The x with cdf(x) = p * integral, for p in (0, 1).
  [[nodiscard]] double sample(double p) const {
    if (x_.empty())
      return 0.0;
    const double target = std::clamp(p, 0.0, 1.0) * cumulative_.back();
    // Segment i with cumulative_[i] < target <= cumulative_[i + 1].
    auto it = std::lower_bound(cumulative_.begin(), cumulative_.end(), target);
    std::size_t i =
        it == cumulative_.begin() ? 0 : static_cast<std::size_t>(it - cumulative_.begin()) - 1;
    i = std::min(i, x_.size() - 2);
    const double width = x_[i + 1] - x_[i];
    const double slope = (y_[i + 1] - y_[i]) / width;
    const double r = std::max(0.0, target - cumulative_[i]);
    const double root = std::sqrt(std::max(0.0, y_[i] * y_[i] + 2.0 * slope * r));
    const double denominator = y_[i] + root;
    const double s = denominator > 0.0 ? 2.0 * r / denominator : 0.0;
    return x_[i] + std::clamp(s, 0.0, width);
  }

private:
  [[nodiscard]] std::size_t segment_of(double x) const {
    auto it = std::upper_bound(x_.begin(), x_.end(), x);
    const std::size_t i = it == x_.begin() ? 0 : static_cast<std::size_t>(it - x_.begin()) - 1;
    return std::min(i, x_.size() - 2);
  }

  std::vector<double> x_, y_, cumulative_;
  double maximum_{};
};

// One-dimensional shapes. sample(u) uses u[0] (ComplexPulse u[0..2]).

struct Fixed {
  double value{};
  [[nodiscard]] double sample(const Uniforms &) const { return value; }
  [[nodiscard]] double mean() const { return value; }
  [[nodiscard]] double variance() const { return 0.0; }
};

struct UniformRange {
  double low{}, high{};
  [[nodiscard]] double sample(const Uniforms &u) const { return low + (high - low) * u[0]; }
  [[nodiscard]] double mean() const { return 0.5 * (low + high); }
  [[nodiscard]] double variance() const { return (high - low) * (high - low) / 12.0; }
};

struct GaussianShape {
  double mean_value{}, sigma{};
  [[nodiscard]] double sample(const Uniforms &u) const {
    if (sigma == 0.0)
      return mean_value; // no quantile needed (u is in (0, 1), so the product is never NaN)
    return mean_value + sigma * normal_quantile(u[0]);
  }
  [[nodiscard]] double mean() const { return mean_value; }
  [[nodiscard]] double variance() const { return sigma * sigma; }
};

// Leading edge at mean_value - tau; mean mean_value.
struct Exponential {
  double mean_value{}, tau{};
  [[nodiscard]] double sample(const Uniforms &u) const {
    return mean_value + tau * (-std::log(1.0 - u[0]) - 1.0);
  }
  [[nodiscard]] double mean() const { return mean_value; }
  [[nodiscard]] double variance() const { return tau * tau; }
};

// Flat top, Gaussian smearing and exponential decay, summed.
struct ComplexPulse {
  double flat_width{}, gauss_rms{}, decay{}, delay{};
  [[nodiscard]] double sample(const Uniforms &u) const {
    return delay + flat_width * (u[0] - 0.5) + gauss_rms * normal_quantile(u[1]) +
           decay * (-std::log(1.0 - u[2]) - 1.0);
  }
  [[nodiscard]] double mean() const { return delay; }
  [[nodiscard]] double variance() const {
    return flat_width * flat_width / 12.0 + gauss_rms * gauss_rms + decay * decay;
  }
};

// Density proportional to 1 / lambda^2 on [low, high] (continuous; the draw is shared with
// propagation and ray tracing).
struct InverseSquare {
  double low{}, high{};
  [[nodiscard]] double sample(const Uniforms &u) const {
    return obdeect::stream::inverse_square_wavelength_nm(u[0], low, high);
  }
  [[nodiscard]] double mean() const { return std::log(high / low) / (1.0 / low - 1.0 / high); }
  [[nodiscard]] double variance() const {
    const double m = mean();
    return (high - low) / (1.0 / low - 1.0 / high) - m * m;
  }
};

struct Tabulated {
  LinearDensity density;
  [[nodiscard]] double sample(const Uniforms &u) const { return density.sample(u[0]); }
};

using Spectrum = std::variant<Fixed, UniformRange, InverseSquare, Tabulated>;
using Pulse =
    std::variant<Fixed, UniformRange, GaussianShape, Exponential, ComplexPulse, Tabulated>;

template <class Shape> double sample(const Shape &shape, const Uniforms &u) {
  return std::visit([&u](const auto &s) { return s.sample(u); }, shape);
}

// True when sample(u) does not depend on u, so its draw may be skipped (draws are stateless).
inline bool ignores_draw(const Spectrum &spectrum) {
  return std::holds_alternative<Fixed>(spectrum);
}
inline bool ignores_draw(const Pulse &pulse) {
  if (std::holds_alternative<Fixed>(pulse))
    return true;
  const auto *g = std::get_if<GaussianShape>(&pulse);
  return g != nullptr && g->sigma == 0.0;
}

// Angular profiles in u = 1 - cos(theta), u in [0, 2].

struct Isotropic {
  [[nodiscard]] double intensity(double u) const { return u >= 0.0 && u <= 2.0 ? 1.0 : 0.0; }
  [[nodiscard]] double maximum() const { return 1.0; }
  [[nodiscard]] double integral() const { return 2.0; }
  [[nodiscard]] double cdf(double u) const { return std::clamp(u / 2.0, 0.0, 1.0); }
  [[nodiscard]] double quantile(double p) const { return 2.0 * p; }
  [[nodiscard]] double support() const { return 2.0; }
};

// All photons at exactly one angle: no density.
struct FixedAngle {
  double u0{};
  [[nodiscard]] double intensity(double) const { return 0.0; }
  [[nodiscard]] double maximum() const { return 0.0; }
  [[nodiscard]] double integral() const { return 0.0; }
  [[nodiscard]] double cdf(double u) const { return u >= u0 ? 1.0 : 0.0; }
  [[nodiscard]] double quantile(double) const { return u0; }
  [[nodiscard]] double support() const { return u0; }
};

struct FilledCone {
  double u0{};
  [[nodiscard]] double intensity(double u) const { return u >= 0.0 && u <= u0 ? 1.0 : 0.0; }
  [[nodiscard]] double maximum() const { return 1.0; }
  [[nodiscard]] double integral() const { return u0; }
  [[nodiscard]] double cdf(double u) const { return std::clamp(u / u0, 0.0, 1.0); }
  [[nodiscard]] double quantile(double p) const { return p * u0; }
  [[nodiscard]] double support() const { return u0; }
};

// Intensity proportional to cos(theta) = 1 - u.
struct Lambertian {
  [[nodiscard]] double intensity(double u) const { return u >= 0.0 && u <= 1.0 ? 1.0 - u : 0.0; }
  [[nodiscard]] double maximum() const { return 1.0; }
  [[nodiscard]] double integral() const { return 0.5; }
  [[nodiscard]] double cdf(double u) const {
    const double v = std::clamp(u, 0.0, 1.0);
    return 2.0 * v - v * v;
  }
  [[nodiscard]] double quantile(double p) const { return 1.0 - std::sqrt(1.0 - p); }
  [[nodiscard]] double support() const { return 1.0; }
};

struct TabulatedAngular {
  LinearDensity density;
  [[nodiscard]] double intensity(double u) const { return density.at(u); }
  [[nodiscard]] double maximum() const { return density.maximum(); }
  [[nodiscard]] double integral() const { return density.integral(); }
  [[nodiscard]] double cdf(double u) const { return density.cdf(u) / density.integral(); }
  [[nodiscard]] double quantile(double p) const { return density.sample(p); }
  [[nodiscard]] double support() const { return density.upper(); }
};

using Angular = std::variant<Isotropic, FixedAngle, FilledCone, Lambertian, TabulatedAngular>;

// Resolved profiles for the per-photon samplers. The variants above describe a source; prepare()
// turns each one into a kernel once per emission, so the per-photon code switches on a tag and
// never visits a variant.

// An angular profile resolved to its kind and constants.
class AngularKernel {
public:
  AngularKernel() = default; // Isotropic.

  explicit AngularKernel(const Angular &angular) {
    if (const auto *a = std::get_if<FixedAngle>(&angular)) {
      kind_ = Kind::fixed;
      u0_ = a->u0;
    } else if (const auto *c = std::get_if<FilledCone>(&angular)) {
      kind_ = Kind::cone;
      u0_ = c->u0;
    } else if (std::holds_alternative<Lambertian>(angular)) {
      kind_ = Kind::lambertian;
    } else if (const auto *t = std::get_if<TabulatedAngular>(&angular)) {
      kind_ = Kind::tabulated;
      table_ = t->density;
    }
  }

  // Intensity per solid angle at u = 1 - cos(theta), relative.
  [[nodiscard]] double intensity(double u) const {
    switch (kind_) {
    case Kind::fixed:
      return FixedAngle{u0_}.intensity(u);
    case Kind::cone:
      return FilledCone{u0_}.intensity(u);
    case Kind::lambertian:
      return Lambertian{}.intensity(u);
    case Kind::tabulated:
      return table_.at(u);
    case Kind::isotropic:
      break;
    }
    return Isotropic{}.intensity(u);
  }

  // The u below which a fraction p of the emitted light lies.
  [[nodiscard]] double quantile(double p) const {
    switch (kind_) {
    case Kind::fixed:
      return FixedAngle{u0_}.quantile(p);
    case Kind::cone:
      return FilledCone{u0_}.quantile(p);
    case Kind::lambertian:
      return Lambertian{}.quantile(p);
    case Kind::tabulated:
      return table_.sample(p);
    case Kind::isotropic:
      break;
    }
    return Isotropic{}.quantile(p);
  }

private:
  enum class Kind : std::uint8_t { isotropic, fixed, cone, lambertian, tabulated };
  Kind kind_{Kind::isotropic};
  double u0_{};
  LinearDensity table_;
};

// A one-dimensional shape of a spectrum or a pulse resolved to its kind and constants.
class ShapeKernel {
public:
  ShapeKernel() = default; // Fixed at 0.

  explicit ShapeKernel(const Spectrum &spectrum) {
    if (const auto *f = std::get_if<Fixed>(&spectrum)) {
      set(f);
    } else if (const auto *r = std::get_if<UniformRange>(&spectrum)) {
      set(r);
    } else if (const auto *i = std::get_if<InverseSquare>(&spectrum)) {
      kind_ = Kind::inverse_square;
      inverse_square_ = *i;
    } else if (const auto *t = std::get_if<Tabulated>(&spectrum)) {
      set(t);
    }
  }

  explicit ShapeKernel(const Pulse &pulse) {
    if (const auto *f = std::get_if<Fixed>(&pulse)) {
      set(f);
    } else if (const auto *r = std::get_if<UniformRange>(&pulse)) {
      set(r);
    } else if (const auto *g = std::get_if<GaussianShape>(&pulse)) {
      kind_ = Kind::gaussian;
      gaussian_ = *g;
    } else if (const auto *e = std::get_if<Exponential>(&pulse)) {
      kind_ = Kind::exponential;
      exponential_ = *e;
    } else if (const auto *c = std::get_if<ComplexPulse>(&pulse)) {
      kind_ = Kind::complex;
      complex_ = *c;
    } else if (const auto *t = std::get_if<Tabulated>(&pulse)) {
      set(t);
    }
  }

  [[nodiscard]] double sample(const Uniforms &u) const {
    switch (kind_) {
    case Kind::uniform:
      return uniform_.sample(u);
    case Kind::gaussian:
      return gaussian_.sample(u);
    case Kind::exponential:
      return exponential_.sample(u);
    case Kind::complex:
      return complex_.sample(u);
    case Kind::inverse_square:
      return inverse_square_.sample(u);
    case Kind::tabulated:
      return table_.sample(u[0]);
    case Kind::fixed:
      break;
    }
    return fixed_.value;
  }

  // True when sample(u) does not depend on u, so its draw may be skipped (draws are stateless).
  [[nodiscard]] bool ignores_draw() const {
    return kind_ == Kind::fixed || (kind_ == Kind::gaussian && gaussian_.sigma == 0.0);
  }

private:
  enum class Kind : std::uint8_t {
    fixed,
    uniform,
    gaussian,
    exponential,
    complex,
    inverse_square,
    tabulated
  };

  void set(const Fixed *f) {
    kind_ = Kind::fixed;
    fixed_ = *f;
  }
  void set(const UniformRange *r) {
    kind_ = Kind::uniform;
    uniform_ = *r;
  }
  void set(const Tabulated *t) {
    kind_ = Kind::tabulated;
    table_ = t->density;
  }

  Kind kind_{Kind::fixed};
  Fixed fixed_;
  UniformRange uniform_;
  GaussianShape gaussian_;
  Exponential exponential_;
  ComplexPulse complex_;
  InverseSquare inverse_square_;
  LinearDensity table_;
};

inline double intensity_maximum(const Angular &a) {
  return std::visit([](const auto &x) { return x.maximum(); }, a);
}
inline double integral(const Angular &a) {
  return std::visit([](const auto &x) { return x.integral(); }, a);
}
// Largest u = 1 - cos(theta) with intensity (the profile emits into u in [0, support]).
inline double angle_support(const Angular &a) {
  return std::visit([](const auto &x) { return x.support(); }, a);
}
inline double angle_intensity(const Angular &a, double u) {
  return std::visit([u](const auto &x) { return x.intensity(u); }, a);
}
inline double angle_quantile(const Angular &a, double p) {
  return std::visit([p](const auto &x) { return x.quantile(p); }, a);
}

// u = 1 - cos(theta), evaluated without cancellation for small angles.
inline double u_of_angle(double theta) {
  const double s = std::sin(0.5 * theta);
  return 2.0 * s * s;
}

// Gaussian angular intensity exp(-theta^2 / (2 sigma^2)); sigma is the 2-D r.m.s. in angle.
inline LinearDensity gaussian_angular_table(double sigma_rad) {
  if (!std::isfinite(sigma_rad) || sigma_rad < 1e-12)
    throw std::invalid_argument("the Gaussian angular width must be finite and at least 1e-12 rad");
  const double theta_max = std::min(5.0 * sigma_rad, pi);
  // Nodes every 0.01 sigma: the trapezoid normalisation of the piecewise-linear table is then
  // within 2e-5 of the analytic Gaussian (0.05 sigma gave 4e-4, the error is O(step^2)).
  const double step = 0.01 * sigma_rad;
  std::vector<double> u, y;
  for (double theta = 0.0; theta < theta_max; theta += step) {
    const double ui = u_of_angle(theta);
    if (!u.empty() && !(ui > u.back()))
      continue;
    u.push_back(ui);
    y.push_back(std::exp(-theta * theta / (2.0 * sigma_rad * sigma_rad)));
  }
  const double u_last = u_of_angle(theta_max);
  const double y_last = std::exp(-theta_max * theta_max / (2.0 * sigma_rad * sigma_rad));
  if (!u.empty() && !(u_last > u.back())) {
    u.back() = u_last;
    y.back() = y_last;
  } else {
    u.push_back(u_last);
    y.push_back(y_last);
  }
  return LinearDensity(std::move(u), std::move(y));
}

// Rayleigh scattering intensity 0.5 (1 + cos^2 theta), nodes every degree.
inline LinearDensity rayleigh_angular_table() {
  std::vector<double> u, y;
  for (int degrees = 0; degrees <= 180; ++degrees) {
    const double theta = degrees * pi / 180.0;
    u.push_back(1.0 - std::cos(theta));
    y.push_back(0.5 * (1.0 + std::cos(theta) * std::cos(theta)));
  }
  u.front() = 0.0;
  u.back() = 2.0;
  return LinearDensity(std::move(u), std::move(y));
}

// Two-dimensional tabulated angular profile of a point (PointTable2D;
// docs/sources/spec/distributions.md). The grid gives the intensity per solid angle at the offsets
// (theta_x, theta_y) of the emission direction from the axis, in radians, bilinear between the
// nodes and zero outside the grid. Grids must stay within (-80, 80) deg: the grid is for angles
// well below 90 deg.
inline constexpr double table2d_max_theta = 80.0 * pi / 180.0;

class AngularTable2D {
public:
  AngularTable2D() = default;

  // theta_x and theta_y: strictly increasing node offsets (at least two each). values[j * nx + i]
  // is the intensity at (theta_x[i], theta_y[j]), nx = theta_x.size(). Throws
  // std::invalid_argument.
  AngularTable2D(std::vector<double> theta_x, std::vector<double> theta_y,
                 std::vector<double> values)
      : x_(std::move(theta_x)), y_(std::move(theta_y)), values_(std::move(values)) {
    if (x_.size() < 2 || y_.size() < 2)
      throw std::invalid_argument("table_2d: theta_x_deg and theta_y_deg need at least two nodes");
    check_nodes(x_, "theta_x_deg");
    check_nodes(y_, "theta_y_deg");
    if (values_.size() != x_.size() * y_.size())
      throw std::invalid_argument("table_2d: value needs one row per theta_y_deg node, each with "
                                  "one entry per theta_x_deg node");
    double peak = 0.0;
    for (const double v : values_) {
      if (!std::isfinite(v) || v < 0.0)
        throw std::invalid_argument("table_2d: value must be finite and non-negative");
      peak = std::max(peak, v);
    }
    if (!(peak > 0.0))
      throw std::invalid_argument("table_2d: value must be positive at some node (all-zero table)");
    // The table is relative: scale it to a peak of one, so that no scale can overflow or underflow
    // the envelope and every positive scale gives the same samples.
    for (double &v : values_)
      v /= peak;
    build_envelope();
    if (!(envelope_cdf_.back() > 0.0) || !std::isfinite(envelope_cdf_.back()))
      throw std::invalid_argument("table_2d: the grid cells are too small to sample");
  }

  [[nodiscard]] bool empty() const { return x_.empty(); }
  [[nodiscard]] const std::vector<double> &nodes_x() const { return x_; }
  [[nodiscard]] const std::vector<double> &nodes_y() const { return y_; }

  // Number of grid cells along theta_x (cell index c = j * cells_x() + i).
  [[nodiscard]] std::size_t cells_x() const { return x_.size() - 1; }
  // Envelope of a cell: its maximum density (see density()) and the cumulative envelope masses
  // (cell area times envelope), whose total is envelope_total().
  [[nodiscard]] double cell_maximum(std::size_t cell) const { return cell_maximum_[cell]; }
  [[nodiscard]] double envelope_total() const { return envelope_cdf_.back(); }
  // Cell whose envelope mass contains the fraction u of the total, u in [0, 1).
  [[nodiscard]] std::size_t cell_for(double u) const {
    const auto it =
        std::upper_bound(envelope_cdf_.begin(), envelope_cdf_.end(), u * envelope_total());
    return std::min(static_cast<std::size_t>(it - envelope_cdf_.begin()), envelope_cdf_.size() - 1);
  }

  // Relative intensity per solid angle (peak one), bilinear in (theta_x, theta_y) [rad]; zero
  // outside the grid.
  [[nodiscard]] double intensity(double theta_x, double theta_y) const {
    if (theta_x < x_.front() || theta_x > x_.back() || theta_y < y_.front() || theta_y > y_.back())
      return 0.0;
    const std::size_t i = cell_of(x_, theta_x);
    const std::size_t j = cell_of(y_, theta_y);
    const double sx = (theta_x - x_[i]) / (x_[i + 1] - x_[i]);
    const double sy = (theta_y - y_[j]) / (y_[j + 1] - y_[j]);
    const double low = value(i, j) + (value(i + 1, j) - value(i, j)) * sx;
    const double high = value(i, j + 1) + (value(i + 1, j + 1) - value(i, j + 1)) * sx;
    return low + (high - low) * sy;
  }

  // Solid-angle element per unit (theta_x, theta_y): d(Omega) = solid_angle_factor dtheta_x
  // dtheta_y for the direction axis + tan(theta_x) e_x + tan(theta_y) e_y (normalised). Equal to
  // 1 for small angles.
  [[nodiscard]] static double solid_angle_factor(double theta_x, double theta_y) {
    const double a = std::tan(theta_x) * std::tan(theta_x);
    const double b = std::tan(theta_y) * std::tan(theta_y);
    return (1.0 + a) * (1.0 + b) / std::pow(1.0 + a + b, 1.5);
  }

  // Emitted density per unit (theta_x, theta_y): intensity times the solid-angle factor.
  [[nodiscard]] double density(double theta_x, double theta_y) const {
    return intensity(theta_x, theta_y) * solid_angle_factor(theta_x, theta_y);
  }

private:
  [[nodiscard]] double value(std::size_t i, std::size_t j) const {
    return values_[j * x_.size() + i];
  }

  static void check_nodes(const std::vector<double> &nodes, const char *name) {
    for (std::size_t i = 0; i < nodes.size(); ++i) {
      if (!std::isfinite(nodes[i]))
        throw std::invalid_argument(std::string("table_2d: ") + name + " must be finite");
      if (i > 0 && !(nodes[i] > nodes[i - 1]))
        throw std::invalid_argument(std::string("table_2d: ") + name +
                                    " must be strictly increasing");
      if (!(std::abs(nodes[i]) < table2d_max_theta))
        throw std::invalid_argument(std::string("table_2d: ") + name +
                                    " must lie within (-80, 80) deg (the grid is for angles well "
                                    "below 90 deg)");
    }
  }

  // Index i with nodes[i] <= t <= nodes[i + 1] (the last cell at the upper end).
  static std::size_t cell_of(const std::vector<double> &nodes, double t) {
    const auto it = std::upper_bound(nodes.begin(), nodes.end(), t);
    const std::size_t i =
        it == nodes.begin() ? 0 : static_cast<std::size_t>(it - nodes.begin()) - 1;
    return std::min(i, nodes.size() - 2);
  }

  // Envelope of each cell: the largest corner value (bilinear intensity is monotone in each
  // coordinate, so its maximum over the cell is at a corner) times an upper bound of the
  // solid-angle factor over the cell, ((1 + a)(1 + b))^(1/4) with a, b = tan^2 of the largest
  // |theta| in the cell (1 + a + b >= sqrt((1 + a)(1 + b)) gives the bound).
  void build_envelope() {
    const std::size_t cx = cells_x(), cy = y_.size() - 1;
    cell_maximum_.reserve(cx * cy);
    envelope_cdf_.reserve(cx * cy);
    double cumulative = 0.0;
    for (std::size_t j = 0; j < cy; ++j) {
      for (std::size_t i = 0; i < cx; ++i) {
        const double corner =
            std::max({value(i, j), value(i + 1, j), value(i, j + 1), value(i + 1, j + 1)});
        const double tx = std::tan(std::max(std::abs(x_[i]), std::abs(x_[i + 1])));
        const double ty = std::tan(std::max(std::abs(y_[j]), std::abs(y_[j + 1])));
        const double maximum = corner * std::pow((1.0 + tx * tx) * (1.0 + ty * ty), 0.25);
        cell_maximum_.push_back(maximum);
        cumulative += maximum * (x_[i + 1] - x_[i]) * (y_[j + 1] - y_[j]);
        envelope_cdf_.push_back(cumulative);
      }
    }
  }

  std::vector<double> x_, y_, values_;
  std::vector<double> cell_maximum_, envelope_cdf_;
};

} // namespace obdeect::sources
