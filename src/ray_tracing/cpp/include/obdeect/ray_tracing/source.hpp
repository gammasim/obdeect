#pragma once

#include "obdeect/ray_tracing/random.hpp"
#include "obdeect/ray_tracing/vec.hpp"
#include "obdeect/stream/constants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace obdeect::ray_tracing {

// Light from a star (plane wave) or a point source at a finite distance.
// Target points are uniform on a disk perpendicular to the optical axis,
// centred on the axis at height `disk_z_m`. `distance_m` is measured from
// the disk centre. Each ray then starts where it crosses the plane `start_z_m`, above
// all telescope structure. The disk area is the sampled area for
// effective-area estimates (projected on that plane, not perpendicular to an off-axis direction).
// A finite-distance photon has weight 1: the 1/r^2 fluence variation over the disk, of relative
// order (disk_radius / distance)^2, is not modelled.
struct PointSource {
  Vec3 towards_source{0.0, 0.0, 1.0}; // Unit vector from the telescope to the source.
  double distance_m{std::numeric_limits<double>::infinity()};
  double disk_radius_m{};
  double disk_z_m{};
  double start_z_m{};
  double wavelength_nm{400.0};
  double propagation_group_index{1.0};
};

struct SourcePhoton {
  Ray ray;
  double time_ns{};
};

// Emission times are relative to the wavefront that passes the disk centre at t = 0.
[[nodiscard]] inline SourcePhoton sample_source(const PointSource &source, std::uint64_t photon_id,
                                                std::uint64_t seed) {
  const auto u = uniform4(seed, photon_id, Stream::source);
  const double r = source.disk_radius_m * std::sqrt(u[0]);
  const double phi = 6.283185307179586476925 * u[1];
  const Vec3 centre{0.0, 0.0, source.disk_z_m};
  const Vec3 target{r * std::cos(phi), r * std::sin(phi), source.disk_z_m};
  if (std::isinf(source.distance_m)) {
    const Vec3 direction = -source.towards_source;
    const Vec3 start = target + direction * ((source.start_z_m - target.z) / direction.z);
    return {{start, direction},
            dot(start - centre, direction) * source.propagation_group_index / kSpeedOfLightMPerNs};
  }
  // A source below the start plane emits from its own position.
  const Vec3 position = centre + source.towards_source * source.distance_m;
  const Vec3 direction = normalized(target - position);
  const Vec3 start = position.z <= source.start_z_m
                         ? position
                         : target + direction * ((source.start_z_m - target.z) / direction.z);
  const double time = (norm(start - position) - source.distance_m) *
                      source.propagation_group_index / kSpeedOfLightMPerNs;
  return {{start, direction}, time};
}

// Unnormalised probability density, linear between nodes and zero outside,
// sampled by inverting its cumulative distribution. An empty density is a
// point mass at zero.
class LinearDensity {
public:
  LinearDensity() = default;
  LinearDensity(std::vector<double> x, std::vector<double> y) : x_(std::move(x)), y_(std::move(y)) {
    if (x_.size() < 2 || x_.size() != y_.size())
      throw std::invalid_argument("a density needs at least two nodes and one value per node");
    cdf_.assign(x_.size(), 0.0);
    for (std::size_t i = 0; i < x_.size(); ++i) {
      if (!std::isfinite(x_[i]) || !std::isfinite(y_[i]) || y_[i] < 0.0 ||
          (i > 0 && !(x_[i] > x_[i - 1])))
        throw std::invalid_argument("density nodes must increase and values be finite and >= 0");
      if (i > 0)
        cdf_[i] = cdf_[i - 1] + 0.5 * (y_[i] + y_[i - 1]) * (x_[i] - x_[i - 1]);
    }
    if (!(cdf_.back() > 0.0))
      throw std::invalid_argument("a density must have a positive integral");
    maximum_ = *std::max_element(y_.begin(), y_.end());
  }

  [[nodiscard]] double lower() const { return x_.front(); }
  [[nodiscard]] double integral() const { return cdf_.back(); }
  [[nodiscard]] double maximum() const { return maximum_; }

  [[nodiscard]] double at(double x) const {
    if (x < x_.front() || x > x_.back())
      return 0.0;
    const auto i = segment(x_, x);
    return y_[i] + (y_[i + 1] - y_[i]) * (x - x_[i]) / (x_[i + 1] - x_[i]);
  }

  // The value below which a fraction u in (0, 1) of the density lies.
  [[nodiscard]] double sample(double u) const {
    if (x_.empty())
      return 0.0;
    const double area = u * cdf_.back();
    const auto i = segment(cdf_, area);
    // Solve y_i s + k s^2 / 2 = a for s in the segment, stable for any slope k.
    const double a = area - cdf_[i], k = (y_[i + 1] - y_[i]) / (x_[i + 1] - x_[i]);
    const double root = std::sqrt(std::max(0.0, y_[i] * y_[i] + 2.0 * k * a));
    const double s = y_[i] + root > 0.0 ? 2.0 * a / (y_[i] + root) : 0.0;
    return std::min(x_[i] + s, x_[i + 1]);
  }

private:
  // Segment [i, i + 1] of the nodes containing `value` of an increasing
  // column (x_ or cdf_), clamped to the table.
  [[nodiscard]] static std::size_t segment(const std::vector<double> &column, double value) {
    const auto upper = std::upper_bound(column.begin(), column.end(), value) - column.begin();
    return static_cast<std::size_t>(
        std::clamp<std::ptrdiff_t>(upper - 1, 0, static_cast<std::ptrdiff_t>(column.size()) - 2));
  }

  std::vector<double> x_, y_, cdf_;
  double maximum_{}; // Largest node value, computed once.
};

// Largest mean of one inversion block in poisson_count: exp(-mean) then stays a normal double.
inline constexpr double poisson_block_mean = 500.0;

// Poisson(mean) count from the uniform deviate u in (0, 1), by inversion of the cumulative
// distribution (exact up to rounding; mean <= poisson_block_mean). The search stops at
// mean + 40 sqrt(mean) + 50, far beyond the tail (its probability is negligible there).
[[nodiscard]] inline std::uint64_t poisson_inversion(double mean, double u) {
  if (!(mean > 0.0))
    return 0;
  double term = std::exp(-mean); // P(k) = exp(-mean) mean^k / k!
  double cumulative = term;
  std::uint64_t k = 0;
  const auto limit = static_cast<std::uint64_t>(mean + 40.0 * std::sqrt(mean) + 50.0);
  while (u > cumulative && k < limit) {
    ++k;
    term *= mean / static_cast<double>(k);
    cumulative += term;
  }
  return k;
}

// Poisson(mean) count of the random key (seed, photon_id, Stream::emitter_count): the mean is split
// into blocks of at most poisson_block_mean (a sum of independent Poisson counts is Poisson with
// the summed mean), and block b is inverted from the deviate of counter block b. Deterministic, and
// independent of how the photons are later blocked. Throws std::invalid_argument for a mean that is
// negative or not finite.
[[nodiscard]] inline std::uint64_t poisson_count(double mean, std::uint64_t photon_id,
                                                 std::uint64_t seed) {
  if (!std::isfinite(mean) || mean < 0.0)
    throw std::invalid_argument("a Poisson mean must be finite and not negative");
  check_photon_ids(photon_id, 1);
  const RandomKey key(seed);
  std::uint64_t count = 0;
  double remaining = mean;
  for (std::uint32_t block = 0; remaining > 0.0; ++block) {
    const double part = std::min(remaining, poisson_block_mean);
    remaining -= part;
    count += poisson_inversion(part, uniform4(key, photon_id, Stream::emitter_count, block)[0]);
  }
  return count;
}

// Two-dimensional intensity per solid angle of an Emitter, on a regular grid of the offsets
// (theta_x, theta_y) [rad] of the emission direction from the emitter axis, in the beam frame
// beam_basis(axis): the direction is normalised(axis + tan(theta_x) e_x + tan(theta_y) e_y).
// Bilinear between the nodes and zero outside the grid. Nodes lie within (-80, 80) deg.
inline constexpr double grid_max_theta = 80.0 * obdeect::stream::pi / 180.0;

// Right-handed basis (e_x, e_y) of a unit axis: e_x = normalised(h x axis) with h = y (x when
// |axis.y| >= 0.9) and e_y = axis x e_x. For the z axis: e_x = x and e_y = y.
struct BeamBasis {
  Vec3 e_x, e_y;
};

[[nodiscard]] inline BeamBasis beam_basis(const Vec3 &axis) {
  const Vec3 helper = std::abs(axis.y) < 0.9 ? Vec3{0.0, 1.0, 0.0} : Vec3{1.0, 0.0, 0.0};
  const Vec3 e_x = normalized(cross(helper, axis));
  return {e_x, cross(axis, e_x)};
}

class AngularGrid {
public:
  // values[j * nx + i] is the intensity at (theta_x[i], theta_y[j]). Throws std::invalid_argument.
  AngularGrid(std::vector<double> theta_x, std::vector<double> theta_y, std::vector<double> values)
      : x_(std::move(theta_x)), y_(std::move(theta_y)), values_(std::move(values)) {
    if (x_.size() < 2 || y_.size() < 2)
      throw std::invalid_argument("a 2D intensity needs at least two nodes in x and in y");
    check_nodes(x_);
    check_nodes(y_);
    if (values_.size() != x_.size() * y_.size())
      throw std::invalid_argument("a 2D intensity needs one value per node (rows: y, columns: x)");
    for (const double v : values_)
      if (!std::isfinite(v) || v < 0.0)
        throw std::invalid_argument("2D intensity values must be finite and >= 0");
    const double peak = *std::max_element(values_.begin(), values_.end());
    if (!(peak > 0.0))
      throw std::invalid_argument("a 2D intensity must be positive at some node");
    // The intensity is relative: scale it to a peak of one, so that no scale can overflow or
    // underflow the integral.
    for (double &v : values_)
      v /= peak;
    integral_ = solid_angle_integral();
    if (!std::isfinite(integral_) || !(integral_ > 0.0))
      throw std::invalid_argument("the 2D intensity grid is too small to integrate");
  }

  // Peak of the relative intensity (one).
  [[nodiscard]] double maximum() const { return 1.0; }
  // Integral of the intensity over the sphere (solid angle), see solid_angle_integral.
  [[nodiscard]] double integral() const { return integral_; }

  [[nodiscard]] double at(double theta_x, double theta_y) const {
    if (theta_x < x_.front() || theta_x > x_.back() || theta_y < y_.front() || theta_y > y_.back())
      return 0.0;
    const std::size_t i = cell(x_, theta_x), j = cell(y_, theta_y);
    const double sx = (theta_x - x_[i]) / (x_[i + 1] - x_[i]);
    const double sy = (theta_y - y_[j]) / (y_[j + 1] - y_[j]);
    const double low = value(i, j) + (value(i + 1, j) - value(i, j)) * sx;
    const double high = value(i, j + 1) + (value(i + 1, j + 1) - value(i, j + 1)) * sx;
    return low + (high - low) * sy;
  }

  // Intensity in the direction `direction` (unit vector) for the beam axis `axis` with its basis.
  [[nodiscard]] double at_direction(const Vec3 &direction, const Vec3 &axis,
                                    const BeamBasis &basis) const {
    const double along = dot(direction, axis);
    if (!(along > 0.0))
      return 0.0;
    return at(std::atan2(dot(direction, basis.e_x), along),
              std::atan2(dot(direction, basis.e_y), along));
  }

private:
  [[nodiscard]] double value(std::size_t i, std::size_t j) const {
    return values_[j * x_.size() + i];
  }

  static void check_nodes(const std::vector<double> &nodes) {
    for (std::size_t i = 0; i < nodes.size(); ++i) {
      if (!std::isfinite(nodes[i]) || !(std::abs(nodes[i]) < grid_max_theta))
        throw std::invalid_argument("2D intensity nodes must lie within (-80, 80) deg");
      if (i > 0 && !(nodes[i] > nodes[i - 1]))
        throw std::invalid_argument("2D intensity nodes must be strictly increasing");
    }
  }

  static std::size_t cell(const std::vector<double> &nodes, double t) {
    const auto upper = std::upper_bound(nodes.begin(), nodes.end(), t) - nodes.begin();
    return static_cast<std::size_t>(
        std::clamp<std::ptrdiff_t>(upper - 1, 0, static_cast<std::ptrdiff_t>(nodes.size()) - 2));
  }

  // Integral of the intensity over the solid angle: sum over grid cells of the density
  // I(theta_x, theta_y) K(theta_x, theta_y), K = (1 + X^2)(1 + Y^2) / (1 + X^2 + Y^2)^(3/2),
  // X = tan(theta_x), Y = tan(theta_y). Each cell is split into subcells of at most one degree and
  // each subcell uses a four-point Gauss-Legendre rule in both axes. The error comes from K
  // alone (the intensity is bilinear in each subcell).
  [[nodiscard]] double solid_angle_integral() const {
    constexpr double max_subcell = obdeect::stream::pi / 180.0;
    double total = 0.0;
    for (std::size_t j = 0; j + 1 < y_.size(); ++j) {
      const auto ny = static_cast<int>(std::ceil((y_[j + 1] - y_[j]) / max_subcell));
      const double dy = (y_[j + 1] - y_[j]) / ny;
      for (std::size_t i = 0; i + 1 < x_.size(); ++i) {
        const auto nx = static_cast<int>(std::ceil((x_[i + 1] - x_[i]) / max_subcell));
        const double dx = (x_[i + 1] - x_[i]) / nx;
        for (int b = 0; b < ny; ++b) {
          for (int a = 0; a < nx; ++a) {
            total += subcell_integral(x_[i] + a * dx, dx, y_[j] + b * dy, dy);
          }
        }
      }
    }
    return total;
  }

  // Four-point Gauss-Legendre rule in both axes on the subcell [x0, x0 + dx] x [y0, y0 + dy].
  [[nodiscard]] double subcell_integral(double x0, double dx, double y0, double dy) const {
    constexpr double node[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563,
                                0.8611363115940526};
    constexpr double weight[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461,
                                  0.3478548451374538};
    double sum = 0.0;
    for (int p = 0; p < 4; ++p) {
      const double ty = y0 + 0.5 * dy * (1.0 + node[p]);
      const double tan_y = std::tan(ty);
      for (int q = 0; q < 4; ++q) {
        const double tx = x0 + 0.5 * dx * (1.0 + node[q]);
        const double tan_x = std::tan(tx);
        const double factor = (1.0 + tan_x * tan_x) * (1.0 + tan_y * tan_y) /
                              std::pow(1.0 + tan_x * tan_x + tan_y * tan_y, 1.5);
        sum += weight[p] * weight[q] * at(tx, ty) * factor;
      }
    }
    return 0.25 * sum * dx * dy;
  }

  std::vector<double> x_, y_, values_;
  double integral_{};
};

// A point emitter such as a calibration light source. Its intensity per solid
// angle depends on u = 1 - cos(theta), theta measured from `axis`; emission
// times follow `pulse` [ns]. Only photons crossing a target disk (centre, unit
// normal, radius) are made: target points are uniform on the disk, and the
// weight of a photon is its fluence there relative to the largest possible,
//   w = I(u) / I_max * (h / r)^3,
// with h the distance of the emitter from the disk plane and r from the
// target point. Weights are in [0, 1]; keeping each photon with probability
// w gives the photons crossing the disk, so with a Poisson number of
// candidates (mean: `candidates_per_photon` times the photons emitted) the
// kept photons are Poisson distributed as well.
// With `grid` set, the intensity is that two-dimensional table (beam frame of `axis`) and
// `intensity` is not used.
struct Emitter {
  Vec3 position;
  Vec3 axis{0.0, 0.0, 1.0};
  LinearDensity intensity{}; // Over u = 1 - cos(theta) in [0, 2].
  LinearDensity pulse;       // Over emission time [ns]; empty: all at 0.
  Vec3 disk_centre;
  Vec3 disk_normal{0.0, 0.0, 1.0};
  double disk_radius_m{};
  double wavelength_nm{400.0};
  std::optional<AngularGrid> grid{};

  [[nodiscard]] double disk_distance_m() const {
    return std::abs(dot(disk_centre - position, disk_normal));
  }

  // Mean candidates per emitted photon: the fluence bound times the disk area.
  [[nodiscard]] double candidates_per_photon() const {
    const double per_steradian =
        grid ? grid->maximum() / grid->integral()
             : intensity.maximum() / (6.283185307179586476925 * intensity.integral());
    const double h = disk_distance_m();
    return per_steradian * obdeect::stream::pi * disk_radius_m * disk_radius_m / (h * h);
  }

  // Number of candidate photons of an emission of `emitted` photons: Poisson with mean
  // emitted * candidates_per_photon(), keyed on (seed, photon_id) (see poisson_count).
  [[nodiscard]] std::uint64_t candidate_count(double emitted, std::uint64_t photon_id,
                                              std::uint64_t seed) const {
    return poisson_count(emitted * candidates_per_photon(), photon_id, seed);
  }
};

struct EmittedPhoton {
  Ray ray;
  double time_ns{}, weight{};
};

[[nodiscard]] inline EmittedPhoton sample_emitter(const Emitter &emitter, std::uint64_t photon_id,
                                                  std::uint64_t seed) {
  const auto u = uniform4(seed, photon_id, Stream::source);
  // An orthonormal frame on the disk.
  const Vec3 &n = emitter.disk_normal;
  const Vec3 e1 =
      normalized(std::abs(n.x) < 0.9 ? cross(n, {1.0, 0.0, 0.0}) : cross(n, {0.0, 1.0, 0.0}));
  const Vec3 e2 = cross(n, e1);
  const double r = emitter.disk_radius_m * std::sqrt(u[0]);
  const double phi = 6.283185307179586476925 * u[1];
  const Vec3 target = emitter.disk_centre + e1 * (r * std::cos(phi)) + e2 * (r * std::sin(phi));
  const Vec3 offset = target - emitter.position;
  const double distance = norm(offset);
  const Vec3 direction = offset * (1.0 / distance);
  const double ratio = emitter.disk_distance_m() / distance;
  double relative = 0.0; // Intensity over its maximum.
  if (emitter.grid) {
    relative = emitter.grid->at_direction(direction, emitter.axis, beam_basis(emitter.axis)) /
               emitter.grid->maximum();
  } else {
    const double cosine = std::clamp(dot(direction, emitter.axis), -1.0, 1.0);
    relative = emitter.intensity.at(1.0 - cosine) / emitter.intensity.maximum();
  }
  const double weight = relative * ratio * ratio * ratio;
  return {{emitter.position, direction}, emitter.pulse.sample(u[2]), weight};
}

} // namespace obdeect::ray_tracing
