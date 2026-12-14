#pragma once

// One telescope event of a camera: the photons of a telescope block through detection, electronics,
// local trigger and readout. No Python and no I/O: the bindings and the command-line tool share it.
// Errors are std::invalid_argument.

#include "obdeect/camera/model.hpp"
#include "obdeect/camera/realize.hpp"
#include "obdeect/camera/telescope.hpp"
#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace obdeect::camera {

// A photon column of the camera frame: a read-only float array of `rows` values.
struct PhotonColumnView {
  obdeect::stream::Column column{};
  const float *data{};
};

// The columns of one telescope event (all of the same length). The caller keeps the memory alive.
struct PhotonColumns {
  std::vector<PhotonColumnView> arrays;
  std::size_t rows{};
};

// Rows [begin, begin + rows) of the photon columns as a camera-frame chunk with photon identities
// first_index + row.
[[nodiscard]] inline obdeect::stream::PhotonChunk photon_chunk(const PhotonColumns &cols,
                                                               std::size_t begin, std::size_t rows,
                                                               std::uint64_t first_index,
                                                               std::uint32_t telescope) {
  obdeect::stream::PhotonChunk chunk;
  chunk.telescope_id = telescope;
  chunk.frame = obdeect::stream::Frame::camera;
  chunk.first_index = first_index;
  std::uint32_t mask = 0;
  for (const auto &item : cols.arrays) {
    mask |= 1U << static_cast<std::uint32_t>(item.column);
  }
  chunk.resize(rows, mask);
  for (const auto &item : cols.arrays) {
    const float *values = item.data + begin;
    std::copy(values, values + rows, chunk[item.column].begin());
  }
  return chunk;
}

// The model to compile: the nominal model, or realize_run for (seed, run, telescope). A model with
// active run-level variations (or a pixel current limit) needs its realization; the nominal model
// is compiled only when asked for explicitly.
[[nodiscard]] inline CameraModel model_to_compile(CameraModel m, std::optional<std::uint64_t> seed,
                                                  std::optional<std::uint32_t> run,
                                                  std::optional<std::uint32_t> telescope,
                                                  bool nominal, double nsb_scale) {
  const bool any = seed || run || telescope;
  const bool all = seed && run && telescope;
  if (any && !all) {
    throw std::invalid_argument("seed, run and telescope must be given together");
  }
  if (all && nominal) {
    throw std::invalid_argument("nominal cannot be combined with seed, run and telescope");
  }
  if (!std::isfinite(nsb_scale) || nsb_scale < 0.0) {
    throw std::invalid_argument("nsb_scale must be a finite number >= 0");
  }
  // The scale multiplies the nominal NSB rates before the run realization, so the realized rates
  // (and the pixel DC-current limit that uses them) carry it.
  if (nsb_scale != 1.0) {
    for (double &rate : m.pixels.nsb_rate) {
      rate *= nsb_scale;
    }
  }
  if (all) {
    return realize_run(m, *seed, *run, *telescope);
  }
  if (!nominal && (m.variations.run_level_active() || m.electronics.pixel_current.active)) {
    throw std::invalid_argument(
        "the camera model has active run-level variations or a pixel current limit: seed, run "
        "and telescope are required to realize them (nominal=True compiles the nominal model)");
  }
  return m;
}

// Efficiency bounds of the camera factors from the efficiency status ({factor: (wavelength_nm,
// bound)}): factor "qe" bounds the QE table, "camera_filter" the filter table (the model must have
// one). The bounds must be valid curves with positive values; they are not part of the model file.
using EfficiencyBounds = std::map<std::string, std::pair<std::vector<double>, std::vector<double>>>;

[[nodiscard]] inline CameraModel with_bounds(CameraModel m, const EfficiencyBounds &envelopes) {
  for (const auto &[name, pair] : envelopes) {
    Curve bound{pair.first, pair.second};
    bound.validate("efficiency bound of " + name);
    for (const double value : bound.y) {
      if (!(value > 0.0)) {
        throw std::invalid_argument("efficiency bound of " + name + ": values must be positive");
      }
    }
    if (name == "qe") {
      m.detection.quantum_efficiency_bound = std::move(bound);
    } else if (name == "camera_filter") {
      if (m.detection.filter.u.empty()) {
        throw std::invalid_argument(
            "efficiency bound of camera_filter: the camera model has no filter");
      }
      m.detection.filter_bound = std::move(bound);
    } else {
      throw std::invalid_argument("unsupported efficiency bound '" + name +
                                  "': the camera applies qe and camera_filter");
    }
  }
  return m;
}

// NSB scale of a telescope: an explicit `nsb_scale`, the zenith auto-scale of the model for
// `zenith_rad`, or 1. Giving both is an error; so is an active auto-scale without a zenith.
[[nodiscard]] inline double nsb_scale_of(const CameraModel &m, std::optional<double> nsb_scale,
                                         std::optional<double> zenith_rad) {
  if (nsb_scale && zenith_rad) {
    throw std::invalid_argument("give nsb_scale or zenith, not both");
  }
  if (zenith_rad) {
    return nsb_autoscale(m, *zenith_rad);
  }
  if (nsb_scale) {
    if (!std::isfinite(*nsb_scale) || *nsb_scale < 0.0) {
      throw std::invalid_argument("nsb_scale must be a finite number >= 0, not " +
                                  std::to_string(*nsb_scale));
    }
    return *nsb_scale;
  }
  if (m.electronics.nsb_autoscale_airmass[0] != 0.0) {
    throw std::invalid_argument(
        "the model has an NSB zenith auto-scale (electronics.nsb_autoscale_airmass): "
        "give the telescope zenith (zenith, rad) or nsb_scale");
  }
  return 1.0;
}

// Per-pixel truth of one telescope event, one entry per model pixel: primary photoelectrons
// (from the detection), NSB photoelectrons and the earliest primary arrival time after jitter
// (ns; NaN for none). Linear in the photoelectrons and pulses; no random draws.
struct PixelTruth {
  std::vector<std::uint32_t> primary;
  std::vector<std::uint32_t> nsb;
  std::vector<double> first_time;
};

[[nodiscard]] inline PixelTruth pixel_truth(const CompiledCamera &cam,
                                            const TelescopeWorkspace &ws) {
  const std::size_t n_pix = cam.model().pixels.size();
  PixelTruth out{std::vector<std::uint32_t>(n_pix), std::vector<std::uint32_t>(n_pix),
                 std::vector<double>(n_pix, std::numeric_limits<double>::infinity())};
  for (const std::uint32_t pixel : ws.photoelectrons.pixel) {
    ++out.primary[pixel];
  }
  for (std::size_t p = 0; p < n_pix; ++p) {
    for (std::uint32_t j = ws.pulses.offsets[p]; j < ws.pulses.offsets[p + 1]; ++j) {
      if (ws.pulses.is_nsb[j] != 0) {
        ++out.nsb[p];
      } else {
        out.first_time[p] = std::min(out.first_time[p], ws.pulses.time[j]);
      }
    }
    if (std::isinf(out.first_time[p])) {
      out.first_time[p] = std::numeric_limits<double>::quiet_NaN();
    }
  }
  return out;
}

// Sum of the photon weights (the photons entering the camera, before detection). Throws
// std::invalid_argument for a negative or NaN weight, as detection does.
[[nodiscard]] inline double photon_weight_sum(const PhotonColumns &cols) {
  double total = 0.0;
  for (const auto &item : cols.arrays) {
    if (item.column != obdeect::stream::Column::w) {
      continue;
    }
    for (std::size_t i = 0; i < cols.rows; ++i) {
      if (!(item.data[i] >= 0.0F)) {
        throw std::invalid_argument("photon weight must be >= 0");
      }
      total += static_cast<double>(item.data[i]);
    }
  }
  return total;
}

// Photons that entered the camera for the skip cut. A stream thinned by efficiency bounds keeps a
// photon with the probability bound_qe(lambda) x bound_filter(lambda), so each kept photon stands
// for 1 / (bound_qe x bound_filter) photons of the unthinned stream, which is what the minimum
// photon count of the model refers to. Without bounds this is the sum of the weights.
[[nodiscard]] inline double photons_before_thinning(const CompiledCamera &cam,
                                                    const PhotonColumns &cols) {
  const Detection &d = cam.model().detection;
  const bool qe = !d.quantum_efficiency_bound.x.empty();
  const bool filter = !d.filter_bound.x.empty();
  if (!qe && !filter) {
    return photon_weight_sum(cols);
  }
  const float *w = nullptr;
  const float *wavelength = nullptr;
  for (const auto &item : cols.arrays) {
    if (item.column == obdeect::stream::Column::w) {
      w = item.data;
    } else if (item.column == obdeect::stream::Column::wavelength) {
      wavelength = item.data;
    }
  }
  if (w == nullptr || wavelength == nullptr) {
    return photon_weight_sum(cols);
  }
  double total = 0.0;
  for (std::size_t i = 0; i < cols.rows; ++i) {
    if (!(w[i] >= 0.0F)) {
      throw std::invalid_argument("photon weight must be >= 0");
    }
    double keep = 1.0;
    if (qe) {
      keep *= bound_at(d.quantum_efficiency_bound, static_cast<double>(wavelength[i]),
                       "quantum efficiency");
    }
    if (filter) {
      keep *= bound_at(d.filter_bound, static_cast<double>(wavelength[i]), "filter");
    }
    total += static_cast<double>(w[i]) / keep;
  }
  return total;
}

// Photons of a skipped chunk are not detected, but photons_atm_qe still counts them: adds the
// sum of w * qe_weight(wavelength) of the chunk to counts.weight_qe, as detect() does. The chunk
// has passed check_photons.
inline void add_skipped_qe(const CompiledCamera &cam, const obdeect::stream::PhotonChunk &chunk,
                           DetectionCounts &counts) {
  using obdeect::stream::Column;
  for (std::size_t i = 0; i < chunk.rows(); ++i) {
    const double w = chunk[Column::w][i];
    const double wavelength = chunk[Column::wavelength][i];
    counts.weight_qe += w * qe_weight(cam.model(), cam.filter_envelope(), wavelength);
  }
}

// Per-pixel truth of a skipped event: the primary photoelectrons of the detection (none when the
// photons were not detected); no NSB photoelectrons and no pulse times.
[[nodiscard]] inline PixelTruth detected_truth(const CompiledCamera &cam,
                                               const TelescopeWorkspace &ws) {
  const std::size_t n_pix = cam.model().pixels.size();
  PixelTruth out{std::vector<std::uint32_t>(n_pix), std::vector<std::uint32_t>(n_pix),
                 std::vector<double>(n_pix, std::numeric_limits<double>::quiet_NaN())};
  for (const std::uint32_t pixel : ws.photoelectrons.pixel) {
    ++out.primary[pixel];
  }
  return out;
}

// Inputs of one telescope event besides the camera and the photons.
struct EventOptions {
  std::uint64_t seed{};
  std::uint32_t event{};
  std::uint32_t telescope{};
  std::uint32_t reuse{};
  std::uint64_t first_index{};
  bool include_nsb{false};
  bool with_readout{true};
  std::optional<double> forced_readout_time; // ns, ADC frame
  bool calibration{false};
  std::uint32_t chunk_rows{obdeect::stream::max_chunk_rows};
  bool allow_weighted{false};
  // Photons of the telescope at the fiducial sphere (telescope_end photons_fiducial, before mirrors
  // and QE), used for the skip cut when given; absent: photons_before_thinning(cam, cols).
  std::optional<double> photons_fiducial;
};

// The result of one telescope event. Times are in the ADC frame of the event: relative to
// `time_origin` (the photon-frame time origin t0); NaN stays NaN.
struct EventResult {
  LocalTrigger local; // trigger.group_time already relative to time_origin
  DetectionCounts counts;
  PixelTruth truth;
  double time_origin{};
  double grid_origin{}; // relative to time_origin
  bool skipped{false};
  bool read{false};
  double photons_fiducial{std::numeric_limits<double>::quiet_NaN()}; // the given value, or NaN
  double readout_start{std::numeric_limits<double>::quiet_NaN()};    // relative to time_origin
  std::vector<std::uint16_t> samples; // [gain][pixel][sample] when read
  // Photo-electron list (sim_telarray store_photoelectrons), when pe_list is set: the primary
  // photo-electrons of the event, sorted by pixel then time. pe_time is the absolute arrival time
  // (ns) at the photosensor, as sim_telarray writes it (not relative to time_origin). Only kept
  // for an event with at least max(min_photoelectrons, store_photoelectrons) of them;
  // photon-skipped events have none.
  bool pe_list{false};
  std::vector<std::uint32_t> pe_pixel;
  std::vector<float> pe_time;
};

[[nodiscard]] inline EventResult
simulate_event(const CompiledCamera &cam, const PhotonColumns &cols, const EventOptions &options) {
  if (options.reuse > max_reuse) {
    throw std::invalid_argument("reuse must be 0 to 4095");
  }
  if (options.chunk_rows == 0 || options.chunk_rows > obdeect::stream::max_chunk_rows) {
    throw std::invalid_argument("chunk_rows must be 1 to 65536");
  }
  if (options.forced_readout_time && !std::isfinite(*options.forced_readout_time)) {
    throw std::invalid_argument("forced_readout_time must be finite");
  }
  if (options.calibration && !options.forced_readout_time) {
    throw std::invalid_argument("calibration readout needs forced_readout_time");
  }
  if (options.photons_fiducial &&
      !(*options.photons_fiducial >= 0.0 && std::isfinite(*options.photons_fiducial))) {
    throw std::invalid_argument("photons_fiducial must be finite and >= 0");
  }
  const EventKey key{options.seed, options.event, options.telescope, options.reuse};
  const std::size_t chunk_rows = options.chunk_rows;

  TelescopeWorkspace ws;
  EventResult out;
  begin_task(ws);
  // Skip cut (trigger.min_photons, trigger.min_photoelectrons): a skipped event has no
  // electronics, no NSB, no trigger and no readout. The photons are checked, but not detected,
  // when the photon count is below the minimum. Calibration events are never skipped.
  const Trigger &trig = cam.model().trigger;
  const bool cut = !options.calibration;
  const double photons_in = photon_weight_sum(cols);
  // The skip cut counts the photons at the fiducial sphere when the input gives them; otherwise the
  // photons entering the camera (weight sum, corrected for efficiency bounds).
  const bool fiducial = options.photons_fiducial.has_value();
  const bool photon_skipped =
      cut && below_min_photons(trig, fiducial ? *options.photons_fiducial
                                              : photons_before_thinning(cam, cols));
  if (photon_skipped) {
    for (std::size_t begin = 0; begin < cols.rows; begin += chunk_rows) {
      const std::size_t rows = std::min<std::size_t>(chunk_rows, cols.rows - begin);
      const auto chunk =
          photon_chunk(cols, begin, rows, options.first_index + begin, options.telescope);
      check_photons(chunk, photons_have_negative_cz(cam.model()));
      add_skipped_qe(cam, chunk, ws.counts);
    }
    ws.counts.rows = cols.rows;
    ws.counts.weight_in = photons_in;
    out.skipped = true;
  } else {
    for (std::size_t begin = 0; begin < cols.rows; begin += chunk_rows) {
      const std::size_t rows = std::min<std::size_t>(chunk_rows, cols.rows - begin);
      const auto chunk =
          photon_chunk(cols, begin, rows, options.first_index + begin, options.telescope);
      add_photons(cam, chunk, key, ws, options.allow_weighted);
    }
    out.skipped = cut && below_min_photoelectrons(trig, ws.photoelectrons.size());
  }
  double start = std::numeric_limits<double>::quiet_NaN();
  if (out.skipped) {
    out.local.primary_photoelectrons = ws.photoelectrons.size();
    out.local.trigger.group_fired.assign(trig.groups.size(), 0);
    out.local.trigger.group_time.assign(trig.groups.size(),
                                        std::numeric_limits<double>::quiet_NaN());
    out.truth = detected_truth(cam, ws);
  } else {
    out.local = local_trigger(cam, key, options.include_nsb, ws, options.calibration);
    out.truth = pixel_truth(cam, ws);
    // A forced readout (untriggered telescope, or every event of a calibration run) is read out
    // at forced_readout_time (ADC frame); a triggered telescope otherwise at its trigger time.
    // The readout works in the photon frame, where the time origin is local.time_origin.
    const bool forced = options.forced_readout_time.has_value() &&
                        (options.calibration || !out.local.trigger.triggered);
    if (options.with_readout && (out.local.trigger.triggered || forced)) {
      const double trigger_time =
          forced ? out.local.time_origin + *options.forced_readout_time : out.local.trigger.time;
      start = readout_start(cam.model().electronics, ws.pulses.grid_origin, trigger_time);
      obdeect::camera::readout(cam, key, trigger_time, ws, out.samples);
      out.read = true;
    }
  }
  // Times leave the kernel in the ADC frame of the event: relative to the time origin t0.
  out.time_origin = out.local.time_origin;
  for (double &t : out.local.trigger.group_time) {
    t -= out.time_origin;
  }
  out.counts = ws.counts;
  if (fiducial) {
    out.photons_fiducial = *options.photons_fiducial;
  }
  out.grid_origin = ws.pulses.grid_origin - out.time_origin;
  if (out.read) {
    out.readout_start = start - out.time_origin;
  }
  // Photo-electron list (see EventResult): the primary photo-electrons, sorted by pixel then time.
  const std::size_t n_pe = ws.photoelectrons.size();
  if (!photon_skipped && trig.store_photoelectrons >= 0) {
    const std::uint64_t store = static_cast<std::uint64_t>(trig.store_photoelectrons);
    const std::uint64_t need = std::max(cut ? trig.min_photoelectrons : std::uint64_t{0}, store);
    if (n_pe >= need) {
      const PhotoElectrons &pe = ws.photoelectrons;
      std::vector<std::size_t> order(n_pe);
      std::iota(order.begin(), order.end(), std::size_t{0});
      std::sort(order.begin(), order.end(), [&pe](std::size_t a, std::size_t b) {
        if (pe.pixel[a] != pe.pixel[b]) {
          return pe.pixel[a] < pe.pixel[b];
        }
        if (pe.time[a] != pe.time[b]) {
          return pe.time[a] < pe.time[b];
        }
        return a < b;
      });
      out.pe_list = true;
      out.pe_pixel.reserve(n_pe);
      out.pe_time.reserve(n_pe);
      for (const std::size_t i : order) {
        out.pe_pixel.push_back(pe.pixel[i]);
        out.pe_time.push_back(static_cast<float>(pe.time[i]));
      }
    }
  }
  return out;
}

} // namespace obdeect::camera
