#pragma once

#include "obdeect/ray_tracing/bounds.hpp"
#include "obdeect/ray_tracing/source.hpp"
#include "obdeect/ray_tracing/trace.hpp"
#include "obdeect/stream/random.hpp"
#include "obdeect/stream/wavelength.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace obdeect::ray_tracing {

// Photon bunches of an air shower (SoA, n entries). A bunch is `size` photons
// that share position, direction, time, emission height and wavelength. Lengths
// are in input units (BunchFrame::length_unit_m). Without `cz` the photons move
// towards -z in the input frame: cz = -sqrt(max(0, 1 - cx^2 - cy^2)). With `cz`
// (either sign, never 0 without z) a bunch with cz < 0 moves down and starts on
// BunchFrame::plane_z; one with cz > 0 moves up and starts on
// BunchFrame::lower_plane_z, below the optics.
//
// With `z` (sphere rows, docs/ray-tracing/simulation.md) every bunch starts at its own
// point (x, y, z[i]) in the input frame, whatever its direction, so `cz` is required and may be
// 0; then the input planes are not used and `time_ns` is the time at that point.
struct BunchBlock {
  const float *x{}, *y{}, *cx{}, *cy{}, *time_ns{}, *zem{}, *size{}, *wavelength_nm{};
  const std::uint64_t *bunch_id{}; // Unique per bunch for one seed.
  std::size_t n{};
  const float *cz{}; // Optional vertical direction cosine (either sign; 0 only with z).
  const float *z{};  // Optional start height per bunch (input units); null: on the input plane.
  // Optional path [m] from the emission to each start point; null: not carried to the output.
  const double *path_m{};
};

// Input frame to telescope frame: p = R (u x, u y, u plane_z) + offset and
// d = R (cx, cy, cz). `rotation` is row-major and must be orthonormal.
struct BunchFrame {
  double rotation[9]{1, 0, 0, 0, 1, 0, 0, 0, 1};
  double offset_m[3]{};
  double length_unit_m{1.0}; // Metres per input length unit.
  double plane_z{};          // Input units: the input plane of bunches moving down.
  // Input units: the input plane of bunches moving up (below all optics). NaN when unused;
  // then bunches with cz > 0 are rejected.
  double lower_plane_z{std::numeric_limits<double>::quiet_NaN()};
};

// Wavelength of bunches with wavelength 0: density proportional to 1/lambda^2
// on [lo_nm, hi_nm], continuous.
struct InverseSquareLaw {
  double lo_nm{};
  double hi_nm{};
};

// An efficiency bound E(lambda) in (0, 1] with which the photons were thinned upstream, for a
// factor that the trace applies: piecewise linear over increasing nodes [nm], constant outside
// them (callers check that the wavelengths lie inside).
struct EfficiencyBound {
  std::vector<double> nodes_nm, values;

  [[nodiscard]] bool valid() const {
    if (nodes_nm.empty() || nodes_nm.size() != values.size())
      return false;
    for (std::size_t i = 0; i < nodes_nm.size(); ++i) {
      if (!std::isfinite(nodes_nm[i]) || (i > 0 && nodes_nm[i] <= nodes_nm[i - 1]))
        return false;
      if (!(values[i] > 0.0 && values[i] <= 1.0))
        return false;
    }
    return true;
  }

  [[nodiscard]] double at(double lambda) const {
    if (nodes_nm.size() == 1 || lambda <= nodes_nm.front())
      return values.front();
    if (lambda >= nodes_nm.back())
      return values.back();
    const auto above = std::upper_bound(nodes_nm.begin(), nodes_nm.end(), lambda);
    const auto j = static_cast<std::size_t>(above - nodes_nm.begin()) - 1;
    const double slope = (values[j + 1] - values[j]) / (nodes_nm[j + 1] - nodes_nm[j]);
    return slope * (lambda - nodes_nm[j]) + values[j];
  }
};

struct BunchOptions {
  // Acceptance outside the telescope as a function of wavelength [nm] (x) and
  // emission height [m] (y), values in [0, 1]; null means 1.
  const Map2D *acceptance{};
  const LinearDensity *wavelength_density{}; // Over nm, for bunches of wavelength 0.
  bool unweighting{true};                    // Survivors: integer weight (else the ratio).
  bool classify_losses{true};
  // Efficiency bounds already used upstream for factors the trace applies; null or empty: none.
  // With their product D the photons are kept before tracing with min(1, B / D) instead of the
  // response bound B, so that a factor is not thinned twice; the output weights stay unbiased.
  const std::vector<EfficiencyBound> *upstream_bounds{};
  // Output weights and bound relative to the telescope transmission's on-axis value.
  bool normalise_transmission{false};
  // Alternative to wavelength_density for bunches of wavelength 0 (not both).
  const InverseSquareLaw *wavelength_law{};
  // trace_photon's direct path for sources inside the telescope: every bunch starts at its own
  // point (BunchBlock::z required) on the leg to the focal surface; no mirror and no telescope
  // transmission act, and the response bound is that of the direct path.
  bool direct{false};
};

// Output columns, with room for the rows the allocator was asked for. Vectors
// are (rows, 3) row-major.
struct BunchResult {
  double *position_m{}, *direction{}, *time_ns{}, *weight{}, *wavelength_nm{};
  std::uint64_t *bunch_index{}; // Input row of the bunch.
  std::uint32_t *sub_photon{};  // Photon number within the bunch.
  // Path [m] from the emission to the output point, when BunchBlock::path_m is given: the input
  // path plus the traced path length. Null when not requested.
  double *path_m{};
};

namespace detail {

inline void validate_frame(const BunchFrame &f) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double s = 0.0;
      for (int k = 0; k < 3; ++k)
        s += f.rotation[3 * i + k] * f.rotation[3 * j + k];
      if (!(std::abs(s - (i == j ? 1.0 : 0.0)) < 1e-12))
        throw std::invalid_argument("bunch frame: rotation is not orthonormal");
    }
  if (!(f.length_unit_m > 0.0) || !std::isfinite(f.length_unit_m) || !std::isfinite(f.plane_z) ||
      !std::isfinite(f.offset_m[0]) || !std::isfinite(f.offset_m[1]) ||
      !std::isfinite(f.offset_m[2]) || std::isinf(f.lower_plane_z))
    throw std::invalid_argument("bunch frame: invalid length unit, plane or offset");
}

inline void validate_acceptance(const Map2D &a) {
  if (a.x_m.empty() || a.y_m.empty() || a.values.size() != a.x_m.size() * a.y_m.size())
    throw std::invalid_argument("bunch acceptance: inconsistent map");
  for (const double v : a.values)
    if (!(v >= 0.0 && v <= 1.0))
      throw std::invalid_argument("bunch acceptance: values must lie in [0, 1]");
  for (const auto *axis : {&a.x_m, &a.y_m})
    for (std::size_t i = 0; i < axis->size(); ++i)
      if (!std::isfinite((*axis)[i]) || (i > 0 && !((*axis)[i] > (*axis)[i - 1])))
        throw std::invalid_argument("bunch acceptance: axes must be finite and increase");
}

// Largest bunch size: the sub-photon index is the random-counter block, limited to
// obdeect::stream::max_block (2^24 - 1), so a bunch holds at most 2^24 photons.
inline constexpr double kMaxBunchSize = static_cast<double>(obdeect::stream::max_block) + 1.0;

// Photons in a bunch of this size.
[[nodiscard]] inline std::size_t sub_photons(float size) {
  return static_cast<std::size_t>(std::ceil(static_cast<double>(size)));
}

// The work of one trace_bunches call.
class BunchTask {
public:
  BunchTask(const OpticalModel &model, const BunchBlock &in, const BunchFrame &frame,
            const BunchOptions &options, const RandomKey &seed)
      : model_(model), in_(in), frame_(frame), options_(options), seed_(seed),
        bound_(model, options.direct) {
    if (in.z && !in.cz)
      throw std::invalid_argument("bunches: start heights z need the direction column cz");
    if (options.direct && !in.z)
      throw std::invalid_argument("bunches: the direct path needs the start heights z");
    for (std::size_t k = 0; k < in.n; ++k)
      check_photon_ids(in.bunch_id[k], 1);
  }

  // Rows that chunk c can write at most (ceil of the sizes); sets `bad` for an
  // invalid bunch.
  std::size_t rows_max(std::size_t begin, std::size_t end, bool &bad) const {
    std::size_t rows = 0;
    for (std::size_t i = begin; i < end; ++i) {
      const double size = in_.size[i];
      const double lambda = in_.wavelength_nm[i];
      if (!(size > 0.0 && size <= kMaxBunchSize) || !std::isfinite(lambda) || lambda < 0.0 ||
          (lambda == 0.0 && !options_.wavelength_density && !options_.wavelength_law) ||
          !std::isfinite(in_.x[i]) || !std::isfinite(in_.y[i]) || !std::isfinite(in_.cx[i]) ||
          !std::isfinite(in_.cy[i]) ||
          !(static_cast<double>(in_.cx[i]) * in_.cx[i] +
                static_cast<double>(in_.cy[i]) * in_.cy[i] <=
            1.0 + 1e-6) ||
          (in_.cz &&
           (!std::isfinite(static_cast<double>(in_.cz[i])) || (in_.cz[i] == 0.0F && !in_.z) ||
            (in_.cz[i] > 0.0F && !in_.z && !std::isfinite(frame_.lower_plane_z)) ||
            std::abs(static_cast<double>(in_.cx[i]) * in_.cx[i] +
                     static_cast<double>(in_.cy[i]) * in_.cy[i] +
                     static_cast<double>(in_.cz[i]) * in_.cz[i] - 1.0) > 1e-5)) ||
          // Without cz the derived cz is -sqrt(1 - cx^2 - cy^2): zero for a horizontal bunch.
          (!in_.cz && !(static_cast<double>(in_.cx[i]) * in_.cx[i] +
                            static_cast<double>(in_.cy[i]) * in_.cy[i] <
                        1.0)) ||
          (in_.path_m && (!std::isfinite(in_.path_m[i]) || in_.path_m[i] < 0.0)) ||
          (in_.z && !std::isfinite(static_cast<double>(in_.z[i]))) ||
          !std::isfinite(in_.time_ns[i]) || !std::isfinite(in_.zem[i]))
        bad = true;
      else
        rows += sub_photons(in_.size[i]);
    }
    return rows;
  }

  // Trace the bunches [begin, end), writing rows from `row` on; returns the
  // number of rows written.
  std::size_t run(std::size_t begin, std::size_t end, const BunchResult &out, std::size_t row,
                  std::uint8_t *keep_flags, std::vector<double> &unweighting_draws,
                  bool thinning) const {
    const std::size_t first = row;
    const double u = frame_.length_unit_m;
    const double *r = frame_.rotation;
    // Position and direction in the telescope frame, computed for the first
    // photon of a bunch that survives the thinning. A bunch moving up starts on the
    // lower plane.
    // The model's axes offset O displaces the optical origin: P is traced at R P - O.
    const auto &axes = model_.axes_offset_m;
    const auto transform = [&](std::size_t i) {
      // The start height: the row's own z (sphere rows), else the input plane of its direction.
      const double plane_z = in_.z                        ? static_cast<double>(in_.z[i])
                             : in_.cz && in_.cz[i] > 0.0F ? frame_.lower_plane_z
                                                          : frame_.plane_z;
      const double x = u * in_.x[i], y = u * in_.y[i], z = u * plane_z;
      double cx = in_.cx[i], cy = in_.cy[i];
      double cz = in_.cz ? in_.cz[i] : -std::sqrt(std::max(0.0, 1.0 - cx * cx - cy * cy));
      if (in_.cz) {
        const double norm = std::sqrt(cx * cx + cy * cy + cz * cz);
        cx /= norm;
        cy /= norm;
        cz /= norm;
      }
      return Ray{{r[0] * x + r[1] * y + r[2] * z + frame_.offset_m[0] - axes[0],
                  r[3] * x + r[4] * y + r[5] * z + frame_.offset_m[1] - axes[1],
                  r[6] * x + r[7] * y + r[8] * z + frame_.offset_m[2] - axes[2]},
                 {r[0] * cx + r[1] * cy + r[2] * cz, r[3] * cx + r[4] * cy + r[5] * cz,
                  r[6] * cx + r[7] * cy + r[8] * cz}};
    };
    // Divisor of the bound and of the output weight: the on-axis transmission t0 if
    // normalise_transmission is set, else 1. With normalisation, the weights and bounds are
    // relative to t0, so the caller multiplies the output weights by t0.
    const double norm = options_.normalise_transmission && model_.telescope_transmission &&
                                model_.telescope_transmission->on_axis > 0.0
                            ? model_.telescope_transmission->on_axis
                            : 1.0;
    // Keep probability before tracing and the divisor of the traced weight (both relative to
    // norm), and the acceptance of the last wavelength (and height): showers have many bunches
    // of one wavelength. Without upstream bounds (D = 1) the keep probability is the response
    // bound B and the divisor is B; with them it is q = min(1, B / D) and the divisor D q.
    double cached_lambda = -1.0, cached_zem = 0.0, cached_keep = 0.0, cached_divisor = 0.0,
           cached_acceptance = 1.0;
    const auto response = [&](double lambda, double zem_m) {
      if (lambda != cached_lambda) {
        cached_lambda = lambda;
        double upstream = 1.0;
        if (options_.upstream_bounds)
          for (const auto &table : *options_.upstream_bounds)
            upstream *= table.at(lambda);
        const double bound = bound_.at(lambda) / norm;
        cached_keep = upstream == 1.0 ? bound : std::min(1.0, bound / upstream);
        cached_divisor = upstream * cached_keep;
        cached_zem = std::numeric_limits<double>::quiet_NaN();
      }
      if (zem_m != cached_zem) {
        cached_zem = zem_m;
        cached_acceptance = options_.acceptance ? options_.acceptance->at(lambda, zem_m) : 1.0;
      }
    };
    std::size_t candidate = 0, survivor = 0;
    for (std::size_t i = begin; i < end; ++i) {
      const double zem_m = u * in_.zem[i];
      const double size = in_.size[i], time = in_.time_ns[i];
      const std::uint64_t id = in_.bunch_id[i];
      const std::size_t n_sub = sub_photons(in_.size[i]);
      const bool fixed = in_.wavelength_nm[i] > 0.0;
      double lambda = in_.wavelength_nm[i];
      if (fixed)
        response(lambda, zem_m);
      bool placed = false;
      Ray ray;
      for (std::size_t k = 0; k < n_sub; ++k) {
        const auto sub = static_cast<std::uint32_t>(k);
        const std::size_t flag = candidate++;
        if (!thinning && !keep_flags[flag])
          continue;
        const double frac = static_cast<double>(k + 1) <= size ? 1.0 : size - std::floor(size);
        if (!fixed) {
          if (options_.wavelength_law) {
            // Inverse transform of 1/lambda^2 (continuous), lambda in [lo, hi).
            const auto &law = *options_.wavelength_law;
            const double u = uniform4(seed_, id, Stream::wavelength, sub)[0];
            lambda = obdeect::stream::inverse_square_wavelength_nm(u, law.lo_nm, law.hi_nm);
          } else {
            lambda = options_.wavelength_density->sample(
                uniform4(seed_, id, Stream::wavelength, sub)[0]);
          }
          response(lambda, zem_m);
        }
        const double keep = frac * cached_acceptance * cached_keep;
        if (thinning) {
          const auto draw = uniform4(seed_, id, Stream::thinning, sub);
          keep_flags[flag] = draw[0] < keep;
          if (keep_flags[flag]) {
            unweighting_draws.push_back(draw[1]);
            ++row;
          }
          continue;
        }
        const double unweighting_draw = unweighting_draws[survivor++];
        if (!placed) {
          ray = transform(i);
          placed = true;
        }
        // The trace branch follows the direction in the traced frame: a photon that moves
        // towards +z there (also a G photon with cz < 0 at a large zenith angle, which arrives
        // from behind the dish) takes the first-hit path. The start plane follows cz.
        const bool from_below = moves_up_from_below(ray.direction.z);
        const auto t = trace_photon(model_, ray, lambda, time, 1.0, id, seed_,
                                    {.direct = options_.direct,
                                     .incidence_angles = false,
                                     .classify_losses = options_.classify_losses,
                                     .sub_photon = sub,
                                     .from_below = from_below});
        if (t.status != Status::detected)
          continue;
        // ratio = weight / bound may exceed one (see response_bound): such a photon is kept
        // with probability one and carries the excess in its weight, so the expected weight is
        // the traced weight (unbiased). Sequential photons have ratio <= 1: unchanged. With the
        // unweighting the excess is rounded stochastically to an integer weight (floor(ratio), plus
        // one with probability ratio - floor(ratio)): the expectation is unchanged and the
        // weights stay integers. The unweighting draw is free for this: a photon with ratio >= 1
        // passes the unweighting whatever the draw.
        const double ratio = (t.weight / norm) / cached_divisor;
        if (options_.unweighting && !(unweighting_draw < std::min(1.0, ratio)))
          continue;
        out.position_m[3 * row] = t.position.x;
        out.position_m[3 * row + 1] = t.position.y;
        out.position_m[3 * row + 2] = t.position.z;
        out.direction[3 * row] = t.direction.x;
        out.direction[3 * row + 1] = t.direction.y;
        out.direction[3 * row + 2] = t.direction.z;
        out.time_ns[row] = t.time_ns;
        double output_weight = ratio;
        if (options_.unweighting) {
          const double whole = std::floor(ratio);
          output_weight =
              ratio <= 1.0 ? 1.0 : whole + (unweighting_draw < ratio - whole ? 1.0 : 0.0);
        }
        out.weight[row] = output_weight;
        out.wavelength_nm[row] = lambda;
        out.bunch_index[row] = i;
        out.sub_photon[row] = sub;
        if (out.path_m)
          out.path_m[row] = (in_.path_m ? in_.path_m[i] : 0.0) + t.path_length_m;
        ++row;
      }
    }
    return row - first;
  }

private:
  const OpticalModel &model_;
  BunchBlock in_;
  BunchFrame frame_;
  BunchOptions options_;
  RandomKey seed_;
  ResponseBound bound_; // Per-wavelength bound, the degradation maxima computed once.
};

} // namespace detail

// Trace photon bunches through the optical model. Each photon of a bunch is
// kept with probability size-fraction x acceptance x response bound, traced
// with its own random numbers (seed, bunch_id, sub-photon), and, with
// `unweighting`, kept again with probability min(1, weight / bound) and output
// with weight 1, or, when weight / bound exceeds one, with that ratio rounded stochastically to
// an integer (unbiased). Without `unweighting` the output weight is
// weight / bound. Either way the expected output weight is the weight a full
// trace would give, also for a photon whose weight exceeds the bound. The results do not depend on
// the thread count, the chunking or the order of the bunches; bunch ids must be
// unique per seed.
//
// Bunches moving up (cz > 0) start on BunchFrame::lower_plane_z and are traced
// with trace_photon's from_below path; they are never detected unless their first
// hit is the reflecting face of the primary (see trace_photon).
//
// With BunchOptions::direct every bunch starts at its own point (z) inside the telescope and is
// traced with trace_photon's direct path (obscurers of the leg to the focal surface, the camera
// window and the camera transmission; no mirror, no telescope transmission).
//
// Invalid input (a non-orthonormal frame, acceptance outside [0, 1], a bunch of
// wavelength 0 without a density or law, bad sizes, cz = 0 without z or an upward bunch
// without lower_plane_z, the direct path without z or with normalise_transmission) throws
// std::invalid_argument before any tracing; so does a
// transmission without a known maximum (ModelError).
//
// `allocate(rows)` is called once, after validation, with the number
// of thinning survivors, and returns the output columns for that many
// rows. Returns the rows written; they come first, in input order, bunch by
// bunch and sub-photon by sub-photon.
template <class Allocate>
std::size_t trace_bunches(const OpticalModel &model, const BunchBlock &in, const BunchFrame &frame,
                          const BunchOptions &options, const RandomKey &seed, ThreadPool &pool,
                          Allocate &&allocate) {
  detail::validate_frame(frame);
  if (options.acceptance)
    detail::validate_acceptance(*options.acceptance);
  if (options.upstream_bounds)
    for (const auto &bound : *options.upstream_bounds)
      if (!bound.valid())
        throw std::invalid_argument("upstream efficiency bound: expected nonempty, equally sized "
                                    "finite increasing wavelengths and values in (0, 1]");
  if (options.wavelength_density && !(options.wavelength_density->lower() > 0.0))
    throw std::invalid_argument("bunch wavelength density: nodes must start above 0 nm");
  if (options.wavelength_law) {
    const auto &law = *options.wavelength_law;
    // lo_nm >= 1 keeps the wavelength positive and 1 / lo_nm finite.
    if (!std::isfinite(law.lo_nm) || !std::isfinite(law.hi_nm) || !(law.lo_nm >= 1.0) ||
        !(law.hi_nm >= law.lo_nm))
      throw std::invalid_argument("bunch wavelength law: need finite 1 <= lo_nm <= hi_nm");
    if (options.wavelength_density)
      throw std::invalid_argument("bunch wavelength: set one wavelength law");
  }
  if (options.direct && options.normalise_transmission)
    throw std::invalid_argument("bunches: the direct path has no telescope transmission to "
                                "normalise");
  validate_bound_support(model); // Throws ModelError for an unsupported transmission.
  const detail::BunchTask task(model, in, frame, options, seed);

  // First pass: the most rows each chunk can write (and the input check).
  const std::size_t chunks = (in.n + kChunkSize - 1) / kChunkSize;
  std::vector<std::size_t> start(chunks + 1, 0), found(chunks, 0);
  std::vector<char> bad(chunks, 0);
  pool.run(chunks, [&](std::size_t c) {
    bool b = false;
    start[c + 1] = task.rows_max(c * kChunkSize, std::min(in.n, (c + 1) * kChunkSize), b);
    bad[c] = b;
  });
  if (std::find(bad.begin(), bad.end(), char{1}) != bad.end())
    throw std::invalid_argument("bunches: invalid size, position, direction, time or wavelength "
                                "(wavelength 0 needs a wavelength density or law; a bunch size "
                                "is at most 16777216)");
  for (std::size_t c = 0; c < chunks; ++c)
    start[c + 1] += start[c];

  // Record thinning once, including the unweighting draw needed after tracing.
  std::vector<std::uint8_t> keep_flags(start.back());
  std::vector<std::vector<double>> unweighting_draws(chunks);
  pool.run(chunks, [&](std::size_t c) {
    found[c] = task.run(c * kChunkSize, std::min(in.n, (c + 1) * kChunkSize), BunchResult{}, 0,
                        keep_flags.data() + start[c], unweighting_draws[c], true);
  });
  std::vector<std::size_t> output_start(chunks + 1, 0);
  for (std::size_t c = 0; c < chunks; ++c)
    output_start[c + 1] = output_start[c] + found[c];
  const BunchResult out = allocate(output_start.back());

  // Trace survivors into their chunk's allocated range.
  pool.run(chunks, [&](std::size_t c) {
    found[c] = task.run(c * kChunkSize, std::min(in.n, (c + 1) * kChunkSize), out, output_start[c],
                        keep_flags.data() + start[c], unweighting_draws[c], false);
  });

  std::vector<detail::Column> columns;
  detail::add_column(columns, out.position_m, 3);
  detail::add_column(columns, out.direction, 3);
  detail::add_column(columns, out.time_ns, 1);
  detail::add_column(columns, out.weight, 1);
  detail::add_column(columns, out.wavelength_nm, 1);
  detail::add_column(columns, out.bunch_index, 1);
  detail::add_column(columns, out.sub_photon, 1);
  detail::add_column(columns, out.path_m, 1);
  output_start.pop_back();
  return detail::compact_chunks(
      columns, output_start, found,
      [&](std::size_t count, const auto &each) { pool.run(count, each); });
}

} // namespace obdeect::ray_tracing
