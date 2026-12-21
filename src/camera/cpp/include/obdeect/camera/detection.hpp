#pragma once

// Photon detection: photons in the camera frame (C) to primary photoelectrons (PEs) of one
// telescope and event. The kernel is a template on a pixel lookup, so it does not depend on the
// geometry implementation: `locate(x, y, z, cx, cy, cz)` returns the pixel a photon reaches (see
// PixelIndex::locate, a PixelLanding) with -1 for a gap. The photon starts at (x, y, z) in the C
// frame: z is the optional z column of the chunk (hit height on a curved focal surface), 0 when the
// column is absent (a hit on the camera plane).
//
// Sampling contract (per photon row, weight w, detection probability p):
//   - w an integer n <= 2048 (a bunch of n photons): Binomial(n, p) by n Bernoulli trials, one
//     uniform deviate per trial (four per Philox block of the photon).
//   - w an integer n > 2048: Binomial(n, p) by inversion of the cumulative distribution, one
//     uniform deviate of the photon.
//   - a fractional weight (for example efficiency-corrected weights): Poisson(w p) by inversion
//     of the cumulative distribution, one uniform deviate of the photon.
//   Random numbers are keyed on the photon identity (chunk.first_index + row), so the PEs do not
//   depend on chunking or ordering. Mean and variance against an unthinned control are checked
//   in test_statistics.cpp.
//
// Units: lengths m, times ns, wavelengths nm, angles rad. Weights are photons.

#include "obdeect/camera/geometry.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/stream/constants.hpp"
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::camera {

// Speed of light in vacuum (m/ns), the stream component's constant.
inline constexpr double speed_of_light = obdeect::stream::speed_of_light_m_per_ns;

// Largest mean photoelectron count of one photon row that the kernel samples.
inline constexpr double max_photoelectron_mean = 1e6;

// Primary photoelectrons of one telescope and event (SoA). `photon` is the stream row index
// (chunk.first_index + row) of the photon that produced it: truth, kept separate from NSB.
struct PhotoElectrons {
  std::vector<std::uint32_t> pixel;
  std::vector<double> time; // ns, arrival at the photosensor incl. pixel time offset
  std::vector<std::uint64_t> photon;

  void clear() {
    pixel.clear();
    time.clear();
    photon.clear();
  }
  [[nodiscard]] std::size_t size() const { return pixel.size(); }
  void reserve(std::size_t n) {
    pixel.reserve(n);
    time.reserve(n);
    photon.reserve(n);
  }
};

// Loss accounting, in photon weight (sum of w) per reason, plus counts.
//
// weight_in is the sum of w over all rows. weight_gap, weight_masked and weight_back cover photons
// outside all pixels, in disabled pixels, and arriving from behind the pixel surface (incidence
// cosine d . n <= 0). The remaining weight reaches a sensitive pixel.
struct DetectionCounts {
  std::uint64_t rows{};   // photon rows seen
  double weight_in{};     // sum of w
  double weight_gap{};    // not in any pixel
  double weight_masked{}; // in a disabled pixel
  double weight_back{};   // incidence cosine <= 0
  std::uint64_t photoelectrons{};
  // sum of w * qe_weight(wavelength) over all photons: the angle-independent efficiency-weighted
  // photon sum, before the pixel-level and angle-dependent detection factors. Written as
  // photons_atm_qe in EventIO (interop name); the npz key is weight_qe.
  double weight_qe{};

  void add(const DetectionCounts &other) {
    rows += other.rows;
    weight_in += other.weight_in;
    weight_gap += other.weight_gap;
    weight_masked += other.weight_masked;
    weight_back += other.weight_back;
    weight_qe += other.weight_qe;
    photoelectrons += other.photoelectrons;
  }
};

// Angle between a photon direction and the camera axis (rad): atan2(sqrt(cx^2 + cy^2), |cz|).
// This is the angle of the camera filter. |cz| makes it the same for the photons of a dual mirror
// in the T frame (cz < 0) as for the photons with cz > 0 of the other cameras.
// atan2 stays exact at grazing incidence.
[[nodiscard]] inline double camera_filter_angle_axis(double cx, double cy, double cz) {
  return std::atan2(std::sqrt(cx * cx + cy * cy), std::fabs(cz));
}

// True when the camera-frame photons of this camera travel towards -z (cz < 0): the T frame of a
// dual mirror (pixel_frame "T", mirror_class 2). Otherwise they travel towards +z (cz > 0).
[[nodiscard]] inline bool photons_have_negative_cz(const CameraModel &m) {
  return m.pixel_frame == PixelFrame::T && m.mirror_class.value_or(0) == 2;
}

// Cover projection of a filter table: the maximum over the incidence angle of the transmission at
// each wavelength node, a curve over wavelength (nm). This is the angle-independent envelope of a
// 2-D camera filter. It is used only for the photon sum of the quantum efficiency (qe_weight);
// detection_probability applies the full table q(theta, lambda) per photon.
[[nodiscard]] inline Curve filter_cover(const Table2D &filter) {
  Curve cover;
  cover.x = filter.v;
  cover.y.assign(filter.v.size(), 0.0);
  const std::size_t nv = filter.v.size();
  for (std::size_t i = 0; i < filter.u.size(); ++i) {
    for (std::size_t j = 0; j < nv; ++j) {
      cover.y[j] = std::max(cover.y[j], filter.values[i * nv + j]);
    }
  }
  return cover;
}

// Angle-independent filter envelope of a camera model (filter_cover of its filter table), or an
// empty curve when the model has no filter. CompiledCamera precomputes it once.
[[nodiscard]] inline Curve camera_filter_envelope(const CameraModel &m) {
  return m.detection.filter.u.empty() ? Curve{} : filter_cover(m.detection.filter);
}

// Efficiency bound of a factor at a wavelength (nm). The factor is applied divided by it, so the
// bound must be positive there; a wavelength outside the bound throws std::out_of_range.
[[nodiscard]] inline double bound_at(const Curve &bound, double wavelength_nm, const char *factor) {
  const double b = bound.at(wavelength_nm);
  if (!(b > 0.0)) {
    throw std::out_of_range(std::string("obdeect::camera: photon wavelength is outside the "
                                        "efficiency bound of the ") +
                            factor);
  }
  return b;
}

// Photon-sum weight of one photon of wavelength (nm): QE(lambda) x envelope(lambda) x
// collection_efficiency x camera_transmission, the angle-independent efficiency of the photon
// (the photons_atm_qe field of the sim_telarray EventIO output; weight_qe is the npz key).
// The light-guide and the angle-dependent filter factor are not included. Efficiency bounds
// (the photons were thinned upstream by them) divide the weight, as in detection_probability, so
// the sum does not depend on whether the stream was thinned. An empty envelope is
// factor 1. The envelope is evaluated at the wavelength clamped to its range, as
// detection_probability clamps the filter.
[[nodiscard]] inline double qe_weight(const CameraModel &m, const Curve &envelope,
                                      double wavelength_nm) {
  double q = m.detection.quantum_efficiency.at(wavelength_nm) * m.detection.collection_efficiency *
             m.detection.camera_transmission;
  if (!envelope.x.empty()) {
    q *= envelope.at(std::clamp(wavelength_nm, envelope.x.front(), envelope.x.back()));
  }
  if (q == 0.0) {
    return 0.0; // no detection, so the bounds (possibly zero there) do not matter
  }
  if (!m.detection.quantum_efficiency_bound.x.empty()) {
    q /= bound_at(m.detection.quantum_efficiency_bound, wavelength_nm, "quantum efficiency");
  }
  if (!m.detection.filter.u.empty() && !m.detection.filter_bound.x.empty()) {
    q /= bound_at(m.detection.filter_bound, wavelength_nm, "filter");
  }
  return q;
}

// Detection probability of one photon of wavelength (nm) arriving at pixel i: qe(lambda) *
// qe_scale[i] * filter(angle, lambda) * light_guide(theta_normal) * collection_efficiency *
// camera_transmission, where
// the filter angle is theta_normal (pixel_normal) or theta_axis (camera_axis; see
// camera_filter_angle_axis). theta_normal is the angle between the direction and the pixel normal
// (rad). An empty filter or light guide gives factor 1. Outside the tabulated ranges the curves are
// zero. A QE or filter factor with an efficiency bound (detection.*_bound) is divided by the bound
// at the wavelength (the photons were thinned upstream by the bound). Throws std::out_of_range for
// a bad pixel, and std::invalid_argument when the camera-axis filter is used without a finite
// theta_axis.
[[nodiscard]] inline double detection_probability(const CameraModel &m, std::size_t pixel,
                                                  double wavelength_nm, double theta_normal,
                                                  double theta_axis) {
  if (pixel >= m.pixels.size()) {
    throw std::out_of_range("obdeect::camera: pixel index out of range");
  }
  double p = m.detection.quantum_efficiency.at(wavelength_nm) * m.pixels.qe_scale[pixel] *
             m.detection.collection_efficiency * m.detection.camera_transmission;
  if (!m.detection.quantum_efficiency_bound.x.empty()) {
    p /= bound_at(m.detection.quantum_efficiency_bound, wavelength_nm, "quantum efficiency");
  }
  if (!m.detection.filter.u.empty()) {
    double theta = theta_normal;
    if (m.detection.filter_angle == FilterAngle::camera_axis) {
      if (!std::isfinite(theta_axis)) {
        throw std::invalid_argument("obdeect::camera: the camera-axis filter needs the camera-axis "
                                    "angle of the photon");
      }
      theta = theta_axis;
    }
    // Outside the table the edge values apply; the QE curve still limits the wavelength range.
    const Table2D &f = m.detection.filter;
    p *= f.at(std::clamp(theta, f.u.front(), f.u.back()),
              std::clamp(wavelength_nm, f.v.front(), f.v.back()));
    if (!m.detection.filter_bound.x.empty()) {
      p /= bound_at(m.detection.filter_bound, wavelength_nm, "filter");
    }
  }
  if (!m.detection.light_guide.x.empty()) {
    p *= m.detection.light_guide.at(theta_normal);
  }
  return p;
}

// Pixel-normal form: the camera-axis angle is not needed (pixel_normal filters only).
[[nodiscard]] inline double detection_probability(const CameraModel &m, std::size_t pixel,
                                                  double wavelength_nm, double theta_normal) {
  return detection_probability(m, pixel, wavelength_nm, theta_normal,
                               std::numeric_limits<double>::quiet_NaN());
}

namespace detail {

// Largest integer weight (photons) that is sampled as a bunch of Bernoulli trials. Dimensionless
// count; larger integer weights use the binomial inversion.
inline constexpr double max_bunch_weight = 2048.0;

// Half-width of the Poisson inversion window: sqrt(mu) multiples (standard deviations) plus a
// constant (both dimensionless). 12 sigma leaves a tail mass below 1e-30.
inline constexpr double poisson_window_sigmas = 12.0;
inline constexpr double poisson_window_offset = 10.0;

// Direction cosine of the photon along the camera axis (the cz column; detect() requires it).
inline double photon_cz(const obdeect::stream::PhotonChunk &chunk, std::size_t i) {
  return chunk[obdeect::stream::Column::cz][i];
}

// Poisson(mu) by inversion of the cumulative distribution, from a window of 12 standard
// deviations (+10) around mu: the mass outside it is below 1e-30. The log of the first pmf keeps
// large means in range. Returns 0 for mu <= 0. Cost is about 24 sqrt(mu) steps.
inline std::uint64_t poisson_inversion(double mu, double u) {
  if (!(mu > 0.0)) {
    return 0;
  }
  const double half = poisson_window_sigmas * std::sqrt(mu) + poisson_window_offset;
  const auto lo = static_cast<std::uint64_t>(std::max(0.0, std::floor(mu - half)));
  const auto hi = static_cast<std::uint64_t>(std::floor(mu + half));
  double pmf = std::exp(-mu + static_cast<double>(lo) * std::log(mu) -
                        std::lgamma(static_cast<double>(lo) + 1.0));
  double cdf = 0.0;
  for (std::uint64_t k = lo; k < hi; ++k) {
    cdf += pmf;
    if (u <= cdf) {
      return k;
    }
    pmf *= mu / static_cast<double>(k + 1);
  }
  return hi;
}

// Binomial(n, p) by inversion of the cumulative distribution, from a window of 12 standard
// deviations (+10) around n p (mass outside below 1e-30). Cost is about 24 sqrt(n p (1 - p))
// steps. Returns 0 for p <= 0 and n for p >= 1.
inline std::uint64_t binomial_inversion(std::uint64_t n, double p, double u) {
  if (!(p > 0.0) || n == 0) {
    return 0;
  }
  if (!(p < 1.0)) {
    return n;
  }
  const double nd = static_cast<double>(n);
  const double mu = nd * p;
  const double half = poisson_window_sigmas * std::sqrt(mu * (1.0 - p)) + poisson_window_offset;
  const auto lo = static_cast<std::uint64_t>(std::max(0.0, std::floor(mu - half)));
  const auto hi = std::min(n, static_cast<std::uint64_t>(std::floor(mu + half)));
  const double kd = static_cast<double>(lo);
  double pmf = std::exp(std::lgamma(nd + 1.0) - std::lgamma(kd + 1.0) - std::lgamma(nd - kd + 1.0) +
                        kd * std::log(p) + (nd - kd) * std::log1p(-p));
  const double odds = p / (1.0 - p);
  double cdf = 0.0;
  for (std::uint64_t k = lo; k < hi; ++k) {
    cdf += pmf;
    if (u <= cdf) {
      return k;
    }
    pmf *= (nd - static_cast<double>(k)) / static_cast<double>(k + 1) * odds;
  }
  return hi;
}

} // namespace detail

// Input checks of a photon chunk for detection (camera frame, required columns, valid values,
// the sign of cz (cz < 0 when negative_cz, else cz > 0), weights >= 0). Throws
// std::invalid_argument before any output is written. Used by detect and, for events skipped by
// the skip cut, before the event is skipped.
inline void check_photons(const obdeect::stream::PhotonChunk &chunk, bool negative_cz = false) {
  using obdeect::stream::Column;
  const std::size_t n = chunk.rows();
  if (chunk.frame != obdeect::stream::Frame::camera) {
    throw std::invalid_argument(
        "obdeect::camera::detect: photon chunk must be in the camera frame");
  }
  if (n > 0 && !chunk.has(Column::wavelength)) {
    throw std::invalid_argument(
        "obdeect::camera::detect: photon chunk lacks the wavelength column");
  }
  // Without a cz column the stream format means downward photons; camera-frame photons travel
  // towards the camera (cz > 0, or cz < 0 for a dual mirror in the T frame), so the column is
  // required.
  if (n > 0 && !chunk.has(Column::cz)) {
    throw std::invalid_argument(
        std::string("obdeect::camera::detect: photon chunk lacks the cz column (camera-frame "
                    "photons need cz ") +
        (negative_cz ? "< 0: dual mirror, T frame)" : "> 0: single mirror)"));
  }
  chunk.validate();
  obdeect::stream::validate_photon_values(chunk, true);
  for (std::size_t i = 0; i < n; ++i) {
    if (!(chunk[Column::w][i] >= 0.0)) {
      throw std::invalid_argument("obdeect::camera::detect: photon weight must be >= 0");
    }
    const double cz = detail::photon_cz(chunk, i);
    if (negative_cz ? !(cz < 0.0) : !(cz > 0.0)) {
      throw std::invalid_argument(
          std::string("obdeect::camera::detect: photon with cz ") +
          (negative_cz ? ">= 0 does not travel towards the camera (mirror class 2, T frame: cz < 0 "
                         "is required)"
                       : "<= 0 is not towards the camera (single mirror: cz > 0 is required)"));
    }
  }
}

// Photon chunk in the C frame -> primary photoelectrons appended to `out`; loss accounting added
// to `counts`. Throws std::invalid_argument for a chunk outside the camera frame, a chunk without
// the wavelength column (when rows > 0), a photon with the wrong sign of cz (see check_photons), a
// negative weight, a detection probability below 0 or above 1, or a mean above
// max_photoelectron_mean. Input checks run before any output is written, so `out` and `counts`
// change only for valid chunks.
//
// All PEs of one photon share its arrival time: t + path / c + time_offset[pixel], with the path
// (PixelLanding::path) from the photon's start point along its direction to the sensitive surface
// of its pixel.
// `envelope` is camera_filter_envelope(m), passed in so that a camera computes it once.
template <class Locate>
void detect(const CameraModel &m, const Curve &envelope, const Locate &locate,
            const obdeect::stream::PhotonChunk &chunk, const EventKey &key, PhotoElectrons &out,
            DetectionCounts &counts) {
  using obdeect::stream::Column;
  check_photons(chunk, photons_have_negative_cz(m));
  const std::size_t n = chunk.rows();
  const std::size_t n_pixels = m.pixels.size();
  for (std::size_t i = 0; i < n; ++i) {
    const double w = chunk[Column::w][i];
    const double x = chunk[Column::x][i];
    const double y = chunk[Column::y][i];
    const double cx = chunk[Column::cx][i];
    const double cy = chunk[Column::cy][i];
    const double cz = detail::photon_cz(chunk, i);
    const double z = chunk.has(Column::z) ? static_cast<double>(chunk[Column::z][i]) : 0.0;
    const double t = chunk[Column::t][i];
    const double wavelength = chunk[Column::wavelength][i];
    ++counts.rows;
    counts.weight_in += w;
    counts.weight_qe += w * qe_weight(m, envelope, wavelength);

    const PixelLanding hit = locate(x, y, z, cx, cy, cz);
    if (hit.pixel < 0) {
      counts.weight_gap += w;
      continue;
    }
    if (static_cast<std::size_t>(hit.pixel) >= n_pixels) {
      throw std::out_of_range(
          "obdeect::camera::detect: lookup returned a pixel outside the camera");
    }
    const auto pixel = static_cast<std::size_t>(hit.pixel);
    if (m.pixels.enabled[pixel] == 0) {
      counts.weight_masked += w;
      continue;
    }

    const double cos_theta = std::clamp(
        cx * m.pixels.nx[pixel] + cy * m.pixels.ny[pixel] + cz * m.pixels.nz[pixel], -1.0, 1.0);
    if (cos_theta <= 0.0) {
      counts.weight_back += w;
      continue;
    }
    const double theta_axis = m.detection.filter_angle == FilterAngle::camera_axis
                                  ? camera_filter_angle_axis(cx, cy, cz)
                                  : std::numeric_limits<double>::quiet_NaN();
    double p = detection_probability(m, pixel, wavelength, std::acos(cos_theta), theta_axis);
    if (!(p >= 0.0)) {
      throw std::invalid_argument("obdeect::camera::detect: detection probability must be >= 0");
    }
    // Rounding in the table products may exceed 1 by a few ulp; larger values are a model error.
    if (p > 1.0 + 1e-12) {
      throw std::invalid_argument("obdeect::camera::detect: detection probability exceeds 1 "
                                  "(check the QE, filter, light-guide and collection tables)");
    }
    p = std::min(p, 1.0);

    const std::uint64_t photon = chunk.first_index + i;
    std::uint64_t n_pe = 0;
    if (w == std::floor(w) && w <= detail::max_bunch_weight) {
      // Bunch of photons: Binomial(w, p), one uniform per trial.
      const auto trials = static_cast<std::uint32_t>(w);
      for (std::uint32_t j = 0; j < trials; j += 4) {
        const auto u = photon_uniforms(key, Stream::detection, photon, j / 4);
        for (std::uint32_t q = 0; q < 4 && j + q < trials; ++q) {
          if (u[q] < p) {
            ++n_pe;
          }
        }
      }
    } else {
      const double mu = w * p;
      if (mu > max_photoelectron_mean) {
        throw std::invalid_argument("obdeect::camera::detect: mean photoelectron count of one "
                                    "photon row exceeds 1e6");
      }
      const double u = photon_uniforms(key, Stream::detection, photon)[0];
      if (w == std::floor(w)) {
        // Large integer bunch: Binomial(w, p) by inversion.
        n_pe = detail::binomial_inversion(static_cast<std::uint64_t>(w), p, u);
      } else {
        // Fractional weight: Poisson(w p) by inversion.
        n_pe = detail::poisson_inversion(mu, u);
      }
    }

    // Flight from the start point to the pixel surface, then the pixel time offset.
    const double arrival = t + hit.path / speed_of_light + m.pixels.time_offset[pixel];
    for (std::uint64_t k = 0; k < n_pe; ++k) {
      out.pixel.push_back(static_cast<std::uint32_t>(pixel));
      out.time.push_back(arrival);
      out.photon.push_back(photon);
    }
    counts.photoelectrons += n_pe;
  }
}

// detect with the filter envelope computed from the model (one chunk; a camera passes its
// precomputed envelope to the overload above).
template <class Locate>
void detect(const CameraModel &m, const Locate &locate, const obdeect::stream::PhotonChunk &chunk,
            const EventKey &key, PhotoElectrons &out, DetectionCounts &counts) {
  detect(m, camera_filter_envelope(m), locate, chunk, key, out, counts);
}

} // namespace obdeect::camera
