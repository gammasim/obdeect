#pragma once

// The run of `obdeect camera run`: the telescope events of a camera-frame photon stream through
// the camera model(s). No command line and no output format here.

#include "obdeect/camera/run_stream.hpp"
#include "obdeect/camera/simulate.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <future>
#include <iostream>
#include <istream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace obdeect::camera::run {

// Offset of the event key of the pedestal events (the event numbers of these events are 0, 1, ...;
// their random keys never share a key with a stream event of the same run).
inline constexpr std::uint32_t pedestal_event_offset = 1U << 31;

struct Options {
  std::uint64_t seed{};
  std::size_t workers{1};
  std::set<std::uint32_t> telescopes; // empty: all
  bool nsb{false};
  std::optional<double> nsb_scale;
  std::optional<double> zenith_deg;
  std::optional<std::array<double, 2>> pointing; // zenith, azimuth [rad]; explicit
  bool nominal{false};
  bool allow_weighted{false};
  bool readout_all{false};
  std::optional<double> forced_readout_time;
  std::uint32_t pedestal_events{0};
  // No photon stream: only the pedestal events are simulated, with run number run_number (the key
  // of the run-level variations).
  bool no_stream{false};
  std::uint32_t run_number{1};
  // Keep only the trigger results of every event: the samples and the per-pixel photoelectron
  // arrays are dropped as soon as the event is simulated, so memory does not grow with the
  // number of triggered events (--trigger-only).
  bool trigger_only{false};
  // The memory of a run grows with the telescope events it keeps. true (the default; the npz output
  // and --keep-all-events): every measurement of every telescope event is kept. false: what no
  // output reads is freed as soon as it is known (see release_unwritten and Run::simulate): the
  // per-pixel truth and the per-group trigger arrays of every event, the samples of an event that
  // is not triggered, and, once its array event is decided, the readout of a telescope that the
  // decision does not read out.
  bool keep_all_events{true};
  // With keep_all_events false: the EventIO output is written, so the readout, the trigger pixels
  // and the photoelectron list of the events stay until the array decision (without it, nothing
  // reads them and they are freed with the rest).
  bool eventio_output{false};
};

// The camera model of each telescope: --telescope-model ID=FILE, else the default. Each model
// comes with the canonical text of its file (json_model::canonical_text), by which the telescopes
// tell whether they share one model.
class Models {
public:
  struct Entry {
    std::shared_ptr<const CameraModel> model;
    std::string canonical;
  };
  void set_default(Entry entry) { default_ = std::move(entry); }
  void set(std::uint32_t telescope, Entry entry) { by_id_[telescope] = std::move(entry); }
  [[nodiscard]] const CameraModel &at(std::uint32_t telescope) const {
    const auto it = by_id_.find(telescope);
    if (it != by_id_.end()) {
      return *it->second.model;
    }
    if (!default_.model) {
      throw std::invalid_argument("no camera model for telescope " + std::to_string(telescope) +
                                  ": give --telescope-model " + std::to_string(telescope) +
                                  "=FILE (or a positional model for all telescopes)");
    }
    return *default_.model;
  }
  // The one camera model of the run (the npz output holds one camera only).
  [[nodiscard]] const CameraModel &single() const {
    std::vector<const Entry *> all;
    if (default_.model) {
      all.push_back(&default_);
    }
    for (const auto &item : by_id_) {
      all.push_back(&item.second);
    }
    if (all.empty()) {
      throw std::invalid_argument("no camera model");
    }
    for (const Entry *entry : all) {
      if (entry->canonical != all.front()->canonical) {
        throw std::invalid_argument("the npz output (--output) needs one camera model for all "
                                    "telescopes; mixed arrays write EventIO (--eventio) only");
      }
    }
    return *all.front()->model;
  }

private:
  Entry default_;
  std::map<std::uint32_t, Entry> by_id_;
};

// A compiled camera with what the output needs to know of its compilation.
// Removes what --trigger-only does not keep: the readout (samples, readout start) and the
// per-pixel photoelectron arrays. The trigger decision and the counts stay.
inline void drop_readout_data(EventResult &e) {
  e.read = false;
  e.readout_start = std::numeric_limits<double>::quiet_NaN();
  std::vector<std::uint16_t>().swap(e.samples);
  e.truth = PixelTruth{};
}

// Frees what the EventIO output and the counts of the run do not read, as the event is simulated
// (keep_all_events false). The EventIO writer and the array decision read: the trigger decision
// and times, the counts, the photoelectron list (pe_list) and, of the telescopes that the decision
// reads out (triggered telescopes only), the samples and the trigger pixels. The `read` flag and
// readout_start stay (the run reports the number of events read out).
inline void release_unwritten(EventResult &e, bool eventio_output) {
  e.truth = PixelTruth{};
  std::vector<std::uint8_t>().swap(e.local.trigger.group_fired);
  std::vector<double>().swap(e.local.trigger.group_time);
  if (!eventio_output || !e.local.trigger.triggered) {
    std::vector<std::uint16_t>().swap(e.samples);
    std::vector<std::uint8_t>().swap(e.local.trigger.pixel_fired);
  }
  if (!eventio_output) {
    e.pe_list = false;
    std::vector<std::uint32_t>().swap(e.pe_pixel);
    std::vector<float>().swap(e.pe_time);
  }
}

struct Camera {
  std::shared_ptr<const CompiledCamera> compiled;
  double nsb_scale{1.0};
  bool realized{false};
};

// One simulated telescope event.
struct EventRecord {
  std::uint32_t event{};
  std::uint32_t telescope{};
  std::uint32_t reuse{};
  double nsb_scale{1.0};
  bool pedestal{false};
  // hessio calibration type of a pedestal event: 1 pedestal (with NSB), 0 dark (without).
  std::uint32_t calibration_type{};
  EventResult result;
};

class Run {
public:
  Run(Options options, Models models) : options_(std::move(options)), models_(std::move(models)) {}

  // Receives the telescope events in stream order (pedestal events follow, if asked).
  using RecordSink = std::function<void(EventRecord &&)>;

  // Simulates the stream; returns the records in stream order (pedestal events follow, if asked).
  std::vector<EventRecord> simulate(std::istream &in) {
    std::vector<EventRecord> records;
    simulate_to(in, [&records](EventRecord &&record) { records.push_back(std::move(record)); });
    return records;
  }

  // Simulates the stream and passes each telescope event to `sink`, in stream order, without
  // keeping it. `stream_done` (optional) is called after the last stream event, before the
  // pedestal events. `strict_events`: see RunInfo. With Options::no_stream, `in` is not read.
  void simulate_to(std::istream &in, const RecordSink &sink,
                   const std::function<void()> &stream_done = {}, bool strict_events = false) {
    info_.strict_events = strict_events;
    std::size_t emitted = 0;
    const auto append = [&](EventRecord &&record) {
      ++emitted;
      sink(std::move(record));
    };
    std::deque<std::future<EventRecord>> pending;
    std::set<std::tuple<std::uint32_t, std::uint32_t, std::uint32_t>> seen;
    const auto drain = [&](std::size_t keep) {
      while (pending.size() > keep) {
        append(pending.front().get());
        pending.pop_front();
      }
    };
    const auto handle = [&](Block &&block) {
      const auto key = std::make_tuple(block.event, block.telescope, block.reuse);
      if (!seen.insert(key).second) {
        throw std::invalid_argument("event " + std::to_string(block.event) + ": telescope " +
                                    std::to_string(block.telescope) + " with array index " +
                                    std::to_string(block.reuse) + " occurs twice in the stream");
      }
      if (options_.pedestal_events > 0 && block.event >= pedestal_event_offset) {
        throw std::invalid_argument(
            "event " + std::to_string(block.event) +
            ": stream event numbers must be below 2^31 when pedestal events are requested (their "
            "random numbers use the event keys from 2^31)");
      }
      if (block.position) {
        positions_.emplace(block.telescope, *block.position);
      }
      stream_telescopes_.insert(block.telescope);
      const auto pointing = this->pointing();
      const std::optional<double> zenith =
          pointing ? std::optional<double>((*pointing)[0]) : std::nullopt;
      if (block.status.empty()) {
        throw std::invalid_argument(
            "telescope " + std::to_string(block.telescope) +
            ": the stream has no efficiency_status record; without it the camera cannot tell "
            "whether extinction (atmosphere) and mirror reflectivity were applied to the photons "
            "and they would be silently missing. Write the efficiency status upstream "
            "(docs/stream/efficiency-status.md)");
      }
      const auto envelopes = envelopes_of(block.status, block.telescope, wavelength_range(block));
      const bool upstream = applied_upstream(block.status, camera_transmission);
      const bool window = applied_upstream(block.status, "camera_window");
      const Camera camera = camera_of(block.telescope, zenith, envelopes, upstream, window);
      EventOptions eo;
      eo.seed = options_.seed;
      eo.event = block.event;
      eo.telescope = block.telescope;
      eo.reuse = block.reuse;
      eo.first_index = block.first_index;
      eo.include_nsb = options_.nsb;
      eo.allow_weighted = options_.allow_weighted;
      eo.photons_fiducial = block.photons_fiducial;
      if (options_.readout_all) {
        eo.forced_readout_time = forced_readout_time(models_.at(block.telescope));
      }
      auto task = [camera, eo, trigger_only = options_.trigger_only,
                   keep_all = options_.keep_all_events, eventio = options_.eventio_output,
                   block = std::make_shared<Block>(std::move(block))]() {
        EventRecord record;
        record.event = eo.event;
        record.telescope = eo.telescope;
        record.reuse = eo.reuse;
        record.nsb_scale = camera.nsb_scale;
        record.result = simulate_event(*camera.compiled, block->photons, eo);
        if (trigger_only) {
          drop_readout_data(record.result);
        } else if (!keep_all) {
          release_unwritten(record.result, eventio);
        }
        return record;
      };
      if (options_.workers > 1) {
        pending.push_back(std::async(std::launch::async, std::move(task)));
        drain(options_.workers - 1);
      } else {
        append(task());
      }
    };
    if (options_.no_stream) {
      info_.run = options_.run_number;
    } else {
      read_blocks(in, options_.telescopes, info_, handle);
    }
    drain(0);
    stream_records_ = emitted;
    if (stream_done) {
      stream_done();
    }
    if (options_.pedestal_events > 0) {
      simulate_pedestals(sink);
    }
  }

  [[nodiscard]] const RunInfo &info() const { return info_; }
  [[nodiscard]] std::size_t stream_records() const { return stream_records_; }
  [[nodiscard]] const std::set<std::uint32_t> &stream_telescopes() const {
    return stream_telescopes_;
  }
  [[nodiscard]] const std::map<std::uint32_t, std::array<double, 3>> &positions() const {
    return positions_;
  }
  // The telescope pointing (zenith, azimuth) [rad]: explicit, else the run record's.
  [[nodiscard]] std::optional<std::array<double, 2>> pointing() const {
    return options_.pointing ? options_.pointing : info_.run_pointing;
  }
  // True if every camera of the run was realized (run-level variations drawn).
  [[nodiscard]] bool realized() const {
    return !cameras_.empty() && std::all_of(cameras_.begin(), cameras_.end(),
                                            [](const auto &item) { return item.second.realized; });
  }

private:
  using CameraKey =
      std::tuple<std::uint32_t,
                 std::vector<std::tuple<std::string, std::vector<double>, std::vector<double>>>,
                 bool, bool>;

  [[nodiscard]] double forced_readout_time(const CameraModel &model) const {
    return options_.forced_readout_time ? *options_.forced_readout_time
                                        : model.electronics.trace_start;
  }

  // The compiled camera of one telescope (compiled once per telescope, efficiency bounds and
  // upstream factors; the NSB scale follows --nsb-scale, --zenith-deg or the pointing).
  Camera camera_of(std::uint32_t telescope, std::optional<double> zenith,
                   const EfficiencyBounds &envelopes, bool upstream, bool window) {
    CameraKey key{telescope, {}, upstream, window};
    for (const auto &[name, nodes] : envelopes) {
      std::get<1>(key).emplace_back(name, nodes.first, nodes.second);
    }
    if (const auto it = cameras_.find(key); it != cameras_.end()) {
      return it->second;
    }
    CameraModel model = models_.at(telescope);
    if (upstream) {
      model.detection.camera_transmission = 1.0;
    }
    if (window) {
      model.detection.filter = {};
    }
    if (options_.zenith_deg) {
      zenith = *options_.zenith_deg * std::numbers::pi / 180.0;
    }
    if (options_.nsb_scale) {
      zenith.reset();
    }
    const double scale = nsb_scale_of(model, options_.nsb_scale, zenith);
    Camera out;
    out.nsb_scale = scale;
    const auto run = info_.run;
    if (options_.nominal) {
      model =
          model_to_compile(std::move(model), std::nullopt, std::nullopt, std::nullopt, true, scale);
    } else if (!run) {
      // Without a run number only a model without active variations compiles (nominal).
      model = model_to_compile(std::move(model), std::nullopt, std::nullopt, std::nullopt, false,
                               scale);
    } else {
      model = model_to_compile(std::move(model), options_.seed, *run, telescope, false, scale);
      out.realized = true;
    }
    out.compiled = std::make_shared<const CompiledCamera>(with_bounds(std::move(model), envelopes));
    cameras_.emplace(std::move(key), out);
    return out;
  }

  // Pedestal events of the telescopes in --telescope: no photons, read out at the forced time.
  void simulate_pedestals(const RecordSink &sink) {
    const auto pointing = this->pointing();
    const std::optional<double> zenith =
        pointing ? std::optional<double>((*pointing)[0]) : std::nullopt;
    PhotonColumns none;
    static constexpr std::array<obdeect::stream::Column, 8> required{
        obdeect::stream::Column::x,  obdeect::stream::Column::y,
        obdeect::stream::Column::cx, obdeect::stream::Column::cy,
        obdeect::stream::Column::cz, obdeect::stream::Column::t,
        obdeect::stream::Column::w,  obdeect::stream::Column::wavelength};
    for (const auto c : required) {
      none.arrays.push_back({c, nullptr});
    }
    for (const std::uint32_t telescope : options_.telescopes) {
      const auto envelopes = envelopes_of(info_.run_status, telescope, std::nullopt);
      const bool upstream = applied_upstream(info_.run_status, camera_transmission);
      const bool window = applied_upstream(info_.run_status, "camera_window");
      const Camera camera = camera_of(telescope, zenith, envelopes, upstream, window);
      const double forced = forced_readout_time(models_.at(telescope));
      for (std::uint32_t number = 0; number < options_.pedestal_events; ++number) {
        EventOptions eo;
        eo.seed = options_.seed;
        eo.event = pedestal_event_offset + number;
        eo.telescope = telescope;
        eo.include_nsb = options_.nsb;
        eo.forced_readout_time = forced;
        eo.calibration = true;
        EventRecord record;
        record.event = number;
        record.telescope = telescope;
        record.nsb_scale = camera.nsb_scale;
        record.pedestal = true;
        record.calibration_type = options_.nsb ? 1U : 0U;
        record.result = simulate_event(*camera.compiled, none, eo);
        sink(std::move(record));
      }
    }
  }

  Options options_;
  Models models_;
  RunInfo info_;
  std::map<CameraKey, Camera> cameras_;
  std::map<std::uint32_t, std::array<double, 3>> positions_;
  std::set<std::uint32_t> stream_telescopes_;
  std::size_t stream_records_{0};
};

} // namespace obdeect::camera::run
