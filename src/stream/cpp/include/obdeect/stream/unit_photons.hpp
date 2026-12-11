#pragma once
// Weighted photon rows to unit-weight photons (obdeect stream to-photons). Header-only.
//
// A row of weight w stands for w photons. Each row inside the field of view is written
// n times with weight 1, where n is a Poisson draw with mean w * keep: the thinning by `keep`
// and the sampling of the weights are one step. The mean is exact (E[n] = w * keep); the
// variance is Poisson. For a mean of 20 or more the draw is the rounded Gaussian approximation.
// The draws are counter based (stage_unit_photons, event, telescope, row index of the stream):
// the output does not depend on the chunking of the input.
//
// The run record of the output gets `photon_fraction = keep` (times the value of the input, if it
// has one); `to-grisu` writes it as the `R` line
// unless `--qe` is given.
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/photons.hpp"
#include "obdeect/stream/random.hpp"
#include "obdeect/stream/stages.hpp"
#include "obdeect/stream/stream.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <istream>
#include <map>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace obdeect::stream {

struct UnitPhotonOptions {
  double keep{1.0};                     // fraction of the photons kept, in (0, 1]
  std::optional<double> fov_radius_deg; // keep photons within this angle of the pointing
  // Telescope pointing as in the sources presets: zenith from up and astronomical azimuth
  // (clockwise from north) of the direction the telescope points to.
  std::optional<double> telescope_zenith_deg;
  std::optional<double> telescope_azimuth_deg;
  std::uint64_t seed{1};
  double max_photons{1e8}; // error when the output would hold more photons than this
  std::string producer{"obdeect stream to-photons"};
};

namespace unit_photons_detail {

inline constexpr double gaussian_from = 20.0;

// Poisson draw from two uniform deviates in (0, 1).
// The count is a double: a mean beyond the range of an integer is checked before any conversion.
inline double poisson(double mean, double u1, double u2) {
  if (!(mean > 0.0)) {
    return 0.0;
  }
  if (mean < gaussian_from) {
    double p = std::exp(-mean);
    double cumulative = p;
    double k = 0.0;
    while (u1 > cumulative && k < 200.0) {
      k += 1.0;
      p *= mean / k;
      cumulative += p;
    }
    return k;
  }
  const double z = std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * std::numbers::pi * u2);
  const double n = std::floor(mean + std::sqrt(mean) * z + 0.5);
  return n > 0.0 ? n : 0.0;
}

} // namespace unit_photons_detail

class UnitPhotons {
public:
  UnitPhotons(Writer &writer, UnitPhotonOptions options) : writer_(writer), options_(options) {
    if (!(options_.keep > 0.0 && options_.keep <= 1.0)) {
      throw std::invalid_argument("the kept fraction must be in (0, 1]");
    }
    if (options_.fov_radius_deg) {
      if (!(*options_.fov_radius_deg > 0.0 && *options_.fov_radius_deg <= 180.0)) {
        throw std::invalid_argument("the field-of-view radius must be in (0, 180] degrees");
      }
      if (!options_.telescope_zenith_deg || !options_.telescope_azimuth_deg) {
        throw std::invalid_argument("a field-of-view radius needs the pointing zenith and azimuth");
      }
      if (!(*options_.telescope_zenith_deg >= 0.0 && *options_.telescope_zenith_deg <= 90.0) ||
          !std::isfinite(*options_.telescope_azimuth_deg)) {
        throw std::invalid_argument("the pointing zenith must be between 0 and 90 degrees");
      }
      const double rad = std::numbers::pi / 180.0;
      const double ze = *options_.telescope_zenith_deg * rad;
      const double az = *options_.telescope_azimuth_deg * rad;
      // Sky frame (x north, y west): the light travels opposite to the pointing direction.
      axis_ = {-std::sin(ze) * std::cos(az), std::sin(ze) * std::sin(az), -std::cos(ze)};
      cos_fov_ = std::cos(*options_.fov_radius_deg * rad);
    }
    if (!(options_.max_photons > 0.0)) {
      throw std::invalid_argument("the photon limit must be positive");
    }
  }

  // One record of the input; the stream header and the end are the writer's.
  void write(const Record &record) {
    switch (record.type) {
    case RecordType::stream:
    case RecordType::stream_end:
      return;
    case RecordType::photons:
      photons(record.chunk);
      return;
    case RecordType::blob:
      writer_.write_blob(record.blob_eventio_type, record.blob_eventio_id, record.blob);
      return;
    case RecordType::run: {
      Metadata run = record.metadata;
      // The kept fractions of successive thinning steps multiply.
      double fraction = options_.keep;
      if (const auto it = run.find("photon_fraction"); it != run.end()) {
        if (const auto *value = std::get_if<double>(&it->second)) {
          fraction *= *value;
        } else {
          throw std::invalid_argument(
              "obdeect stream to-photons: the run key photon_fraction is not a float");
        }
      }
      run["photon_fraction"] = fraction;
      writer_.write_metadata(record.type, run);
      return;
    }
    case RecordType::telescope:
      telescope_sum_ = 0.0;
      writer_.write_metadata(record.type, record.metadata);
      return;
    case RecordType::telescope_end: {
      // `photons` is the sum of the weights of the block: now the number of output rows.
      // `photons_fiducial` (the photons before the thinning) is passed through.
      Metadata end = record.metadata;
      if (end.find("photons") != end.end()) {
        end["photons"] = telescope_sum_;
      }
      writer_.write_metadata(record.type, end);
      return;
    }
    case RecordType::event:
      event_ = event_started_ ? event_ + 1 : 0;
      event_started_ = true;
      next_index_.clear();
      [[fallthrough]];
    default:
      writer_.write_metadata(record.type, record.metadata);
      return;
    }
  }

  void finish() { writer_.finish(); }

  [[nodiscard]] double photons_written() const { return written_; }

private:
  void photons(const PhotonChunk &in) {
    if (in.rows() == 0) {
      return;
    }
    if (cos_fov_ && in.frame != Frame::sky && in.frame != Frame::ground) {
      throw std::invalid_argument("obdeect stream to-photons: a field-of-view cut needs photons in "
                                  "the sky or ground frame, not the telescope or camera frame");
    }
    out_.telescope_id = in.telescope_id;
    out_.frame = in.frame;
    const std::uint32_t mask = in.mask();
    std::uint64_t &next = next_index_[in.telescope_id];
    buffered_ = 0;
    out_.resize(max_chunk_rows, mask);
    const bool has_cz = in.has(Column::cz);
    for (std::size_t i = 0; i < in.rows(); ++i) {
      const double weight = in[Column::w][i];
      if (!std::isfinite(weight) || weight < 0.0) {
        throw std::invalid_argument("obdeect stream to-photons: photon weight must be finite and "
                                    "non-negative");
      }
      if (cos_fov_) {
        const double cx = in[Column::cx][i];
        const double cy = in[Column::cy][i];
        const double cz =
            has_cz ? in[Column::cz][i] : -std::sqrt(std::max(0.0, 1.0 - cx * cx - cy * cy));
        const double norm = std::sqrt(cx * cx + cy * cy + cz * cz);
        if (!(norm > 0.0) || (cx * axis_[0] + cy * axis_[1] + cz * axis_[2]) / norm < *cos_fov_) {
          continue;
        }
      }
      const auto u = uniform4(
          {options_.seed, stage_unit_photons, event_, in.telescope_id, in.first_index + i, 0});
      const double n = unit_photons_detail::poisson(weight * options_.keep, u[0], u[1]);
      if (!(written_ + n <= options_.max_photons)) {
        throw std::runtime_error("obdeect stream to-photons: more than " +
                                 std::to_string(static_cast<std::uint64_t>(options_.max_photons)) +
                                 " photons (--max-photons); narrow the field of view or raise "
                                 "the limit");
      }
      for (double k = 0.0; k < n; k += 1.0) {
        copy_row(in, i, mask);
        written_ += 1.0;
        telescope_sum_ += 1.0;
        if (buffered_ == max_chunk_rows) {
          flush(next);
          out_.resize(max_chunk_rows, mask);
        }
      }
    }
    flush(next);
  }

  void copy_row(const PhotonChunk &in, std::size_t row, std::uint32_t mask) {
    for (std::uint32_t c = 0; c < n_columns; ++c) {
      if ((mask >> c) & 1U) {
        out_.columns[c][buffered_] = in.columns[c][row];
      }
    }
    out_[Column::w][buffered_] = 1.0F;
    ++buffered_;
  }

  void flush(std::uint64_t &next) {
    if (buffered_ == 0) {
      return;
    }
    out_.truncate(buffered_);
    out_.first_index = next;
    writer_.write_chunk(out_);
    next += buffered_;
    buffered_ = 0;
  }

  Writer &writer_;
  UnitPhotonOptions options_;
  std::array<double, 3> axis_{};
  std::optional<double> cos_fov_;
  PhotonChunk out_;
  std::size_t buffered_{};
  std::uint32_t event_{};
  bool event_started_{};
  std::map<std::uint32_t, std::uint64_t> next_index_;
  double written_{};
  double telescope_sum_{};
};

// Photon stream from `in` to unit-weight photons on `out`; returns the number of photons.
inline double stream_to_unit_photons(std::istream &in, std::ostream &out,
                                     UnitPhotonOptions options) {
  Writer writer(out, options.producer);
  UnitPhotons converter{writer, std::move(options)};
  Reader reader{in};
  Record record;
  while (reader.next(record)) {
    converter.write(record);
  }
  if (!reader.ended()) {
    throw std::runtime_error("obdeect stream: no stream_end (truncated stream)");
  }
  if (in.peek() != std::char_traits<char>::eof()) {
    throw std::runtime_error("obdeect stream: data after stream_end");
  }
  converter.finish();
  return converter.photons_written();
}

} // namespace obdeect::stream
