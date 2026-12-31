#pragma once

// The streaming output of `obdeect camera run` with --array-config: the telescope events of a
// shower are decided, masked and written as soon as the shower is complete, then freed, so the
// memory does not grow with the number of showers (the buffered path keeps all telescope events
// until the end). The bytes written are those of the buffered path (write_eventio, write_npz).
//
//   ShowerPipeline   groups the records by shower, decides each shower (decide_events,
//                    array_fields, apply_readout_mask) and passes it on;
//   EventioStreamWriter  writes the events of the showers to a temporary body file; finish() writes
//                    the file head (it needs all event records of the stream: the MC run header,
//                    and the CORSIKA cards, which may follow the first event) and the body in this
//                    order to the output, which is therefore written sequentially (a pipe works);
//   NpzSpooler       spools every column of the npz to a temporary file; finish() writes the
//                    archive from the spool files (the number of rows is known only then).
//
// The temporary files are in a directory of its own (TempDir) that is removed when the object is
// destroyed, on success and on error.

#include "obdeect/camera/npz.hpp"
#include "obdeect/camera/run_eventio.hpp"
#include "obdeect/camera/run_output.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace obdeect::camera::run {

// A directory for temporary files, created in `base` with a random name and removed (with its
// files) by the destructor.
class TempDir {
public:
  explicit TempDir(const std::filesystem::path &base) {
    std::random_device random;
    for (int attempt = 0; attempt < 100; ++attempt) {
      const std::uint64_t number = (static_cast<std::uint64_t>(random()) << 32) | random();
      char name[40];
      std::snprintf(name, sizeof name, ".obdeect-camera-tmp-%016llx",
                    static_cast<unsigned long long>(number));
      const std::filesystem::path candidate = (base.empty() ? "." : base) / name;
      std::error_code error;
      if (std::filesystem::create_directory(candidate, error)) {
        path_ = candidate;
        return;
      }
      if (error) {
        throw std::runtime_error("cannot create a temporary directory in '" + base.string() +
                                 "': " + error.message() + " (set --tmpdir)");
      }
    }
    throw std::runtime_error("cannot create a temporary directory in '" + base.string() + "'");
  }
  TempDir(const TempDir &) = delete;
  TempDir &operator=(const TempDir &) = delete;
  ~TempDir() {
    std::error_code error;
    std::filesystem::remove_all(path_, error);
  }
  [[nodiscard]] std::filesystem::path file(const std::string &name) const { return path_ / name; }
  [[nodiscard]] const std::filesystem::path &path() const { return path_; }

private:
  std::filesystem::path path_;
};

namespace streaming_detail {

// The directory for the temporary files: --tmpdir, else $TMPDIR, else the directory of the output.
inline std::filesystem::path temp_base(const std::optional<std::string> &tmpdir,
                                       const std::filesystem::path &output) {
  if (tmpdir) {
    return *tmpdir;
  }
  if (const char *env = std::getenv("TMPDIR"); env != nullptr && *env != '\0') {
    return env;
  }
  return output.has_parent_path() ? output.parent_path() : std::filesystem::path(".");
}

// One column of the npz on disk: the little-endian bytes of the elements pushed, in order.
template <class T> class Column {
public:
  Column() = default;
  Column(const std::filesystem::path &path) : path_(path), buffer_(1U << 16), out_() {
    out_.rdbuf()->pubsetbuf(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
    out_.open(path, std::ios::binary | std::ios::trunc);
    if (!out_) {
      throw std::runtime_error("cannot create temporary file " + path.string());
    }
  }
  void push(T value) {
    unsigned char bytes[sizeof(T)];
    npz::detail::encode_le(std::span<const T>(&value, 1), 0, 1, bytes);
    out_.write(reinterpret_cast<const char *>(bytes), sizeof bytes);
  }
  void close() {
    out_.close();
    if (out_.fail()) {
      throw std::runtime_error("write failed: " + path_.string());
    }
  }
  [[nodiscard]] const std::filesystem::path &path() const { return path_; }

private:
  std::filesystem::path path_;
  std::vector<char> buffer_;
  std::ofstream out_;
};

} // namespace streaming_detail

// The npz output, row by row. add() takes one record (with its array fields) like one row of
// write_npz; finish() writes the archive with the same members, in the same order and bytes.
class NpzSpooler {
public:
  NpzSpooler(std::filesystem::path path, const TempDir &temp, const CameraModel &model,
             std::uint64_t seed)
      : path_(std::move(path)), seed_(seed), name_(model.name),
        pixel_id_(model.pixels.id.begin(), model.pixels.id.end()),
        groups_(model.trigger.groups.size()), n_pixels_(model.pixels.id.size()),
        n_gains_(model.electronics.gains.size()), n_samples_(model.electronics.n_samples) {
    const auto at = [&](const char *name) { return temp.file(std::string("npz-") + name); };
    nsb_scale_ = {at("nsb_scale")};
    event_ = {at("event")};
    telescope_ = {at("telescope")};
    reuse_ = {at("reuse")};
    pedestal_ = {at("pedestal")};
    triggered_ = {at("triggered")};
    skipped_ = {at("skipped")};
    time_origin_ = {at("time_origin")};
    trigger_time_ = {at("trigger_time")};
    first_group_ = {at("first_group")};
    group_fired_ = {at("group_fired")};
    group_time_ = {at("group_time")};
    rows_ = {at("rows")};
    weight_in_ = {at("weight_in")};
    photons_fiducial_ = {at("photons_fiducial")};
    weight_gap_ = {at("weight_gap")};
    weight_masked_ = {at("weight_masked")};
    weight_back_ = {at("weight_back")};
    pe_primary_ = {at("photoelectrons_primary")};
    pe_nsb_ = {at("photoelectrons_nsb")};
    pe_pixel_ = {at("pe_pixel")};
    pe_nsb_pixel_ = {at("pe_nsb_pixel")};
    pe_first_time_ = {at("pe_first_time")};
    readout_start_ = {at("readout_start")};
    readout_forced_ = {at("readout_forced")};
    readout_index_ = {at("readout_index")};
    samples_ = {at("samples")};
    accepted_ = {at("array_accepted")};
    in_coincidence_ = {at("array_in_coincidence")};
    readout_ = {at("array_readout")};
    central_time_ = {at("array_central_time")};
  }

  // One telescope event. `array`: the array fields of the event (null for a pedestal event: false
  // and NaN).
  struct ArrayRow {
    bool accepted{false};
    bool in_coincidence{false};
    bool readout{false};
    double central_time{std::numeric_limits<double>::quiet_NaN()};
  };

  void add(const EventRecord &r, const ArrayRow &array) {
    const EventResult &e = r.result;
    nsb_scale_.push(r.nsb_scale);
    event_.push(r.event);
    telescope_.push(r.telescope);
    reuse_.push(r.reuse);
    pedestal_.push(r.pedestal);
    triggered_.push(e.local.trigger.triggered);
    skipped_.push(e.skipped);
    time_origin_.push(e.time_origin);
    trigger_time_.push(e.local.trigger.time - e.time_origin);
    first_group_.push(e.local.trigger.first_group);
    for (std::size_t g = 0; g < groups_; ++g) {
      group_fired_.push(e.local.trigger.group_fired.at(g) != 0);
      group_time_.push(e.local.trigger.group_time.at(g));
    }
    rows_.push(static_cast<std::int64_t>(e.counts.rows));
    weight_in_.push(e.counts.weight_in);
    photons_fiducial_.push(e.photons_fiducial);
    any_fiducial_ = any_fiducial_ || !std::isnan(e.photons_fiducial);
    weight_gap_.push(e.counts.weight_gap);
    weight_masked_.push(e.counts.weight_masked);
    weight_back_.push(e.counts.weight_back);
    pe_primary_.push(static_cast<std::int64_t>(e.local.primary_photoelectrons));
    pe_nsb_.push(static_cast<std::int64_t>(e.local.nsb_photoelectrons));
    for (std::size_t p = 0; p < n_pixels_; ++p) {
      pe_pixel_.push(e.truth.primary.at(p));
      pe_nsb_pixel_.push(e.truth.nsb.at(p));
      pe_first_time_.push(static_cast<float>(e.truth.first_time.at(p)));
    }
    readout_start_.push(e.read ? e.readout_start + e.time_origin
                               : std::numeric_limits<double>::quiet_NaN());
    readout_forced_.push(e.read && (r.pedestal || !e.local.trigger.triggered));
    if (e.read) {
      readout_index_.push(static_cast<std::int64_t>(n_read_++));
      const std::size_t sample_size = n_gains_ * n_pixels_ * n_samples_;
      const std::size_t have = std::min(e.samples.size(), sample_size);
      for (std::size_t i = 0; i < have; ++i) {
        samples_.push(e.samples[i]);
      }
      for (std::size_t i = have; i < sample_size; ++i) {
        samples_.push(0);
      }
    } else {
      readout_index_.push(-1);
    }
    accepted_.push(array.accepted);
    in_coincidence_.push(array.in_coincidence);
    readout_.push(array.readout);
    central_time_.push(array.central_time);
    ++n_;
  }

  [[nodiscard]] std::size_t rows() const { return n_; }

  // Writes the archive; `realized`: every camera of the run was realized; `run`: the run number of
  // the stream (-1 when it has none).
  void finish(bool realized, std::optional<std::uint32_t> run) {
    close_all();
    const std::size_t n = n_;
    npz::Writer w(path_);
    w.add("seed", seed_);
    w.add("realized", realized);
    w.add("run", static_cast<std::int64_t>(run ? static_cast<std::int64_t>(*run) : -1));
    w.add_file<double>("nsb_scale", nsb_scale_.path(), {n});
    w.add("camera_name", std::string_view(name_));
    w.add("pixel_id", std::span<const std::int64_t>(pixel_id_), {n_pixels_});
    w.add_file<std::int64_t>("event", event_.path(), {n});
    w.add_file<std::int64_t>("telescope", telescope_.path(), {n});
    w.add_file<std::int64_t>("reuse", reuse_.path(), {n});
    w.add_file<bool>("pedestal", pedestal_.path(), {n});
    w.add_file<bool>("triggered", triggered_.path(), {n});
    w.add_file<bool>("skipped", skipped_.path(), {n});
    w.add_file<double>("time_origin", time_origin_.path(), {n});
    w.add_file<double>("trigger_time", trigger_time_.path(), {n});
    w.add_file<std::int64_t>("first_group", first_group_.path(), {n});
    w.add_file<bool>("group_fired", group_fired_.path(), {n, groups_});
    w.add_file<double>("group_time", group_time_.path(), {n, groups_});
    w.add_file<std::int64_t>("rows", rows_.path(), {n});
    w.add_file<double>("weight_in", weight_in_.path(), {n});
    if (any_fiducial_) {
      w.add_file<double>("photons_fiducial", photons_fiducial_.path(), {n});
    }
    w.add_file<double>("weight_gap", weight_gap_.path(), {n});
    w.add_file<double>("weight_masked", weight_masked_.path(), {n});
    w.add_file<double>("weight_back", weight_back_.path(), {n});
    w.add_file<std::int64_t>("photoelectrons_primary", pe_primary_.path(), {n});
    w.add_file<std::int64_t>("photoelectrons_nsb", pe_nsb_.path(), {n});
    w.add_file<std::uint32_t>("pe_pixel", pe_pixel_.path(), {n, n_pixels_});
    w.add_file<std::uint32_t>("pe_nsb_pixel", pe_nsb_pixel_.path(), {n, n_pixels_});
    w.add_file<float>("pe_first_time", pe_first_time_.path(), {n, n_pixels_});
    w.add_file<double>("readout_start", readout_start_.path(), {n});
    w.add_file<bool>("readout_forced", readout_forced_.path(), {n});
    w.add_file<std::int64_t>("readout_index", readout_index_.path(), {n});
    w.add_file<std::uint16_t>("samples", samples_.path(),
                              {n_read_, n_gains_, n_pixels_, n_samples_});
    w.add_file<bool>("array_accepted", accepted_.path(), {n});
    w.add_file<bool>("array_in_coincidence", in_coincidence_.path(), {n});
    w.add_file<bool>("array_readout", readout_.path(), {n});
    w.add_file<double>("array_central_time", central_time_.path(), {n});
    w.finish();
  }

private:
  void close_all() {
    for (auto *c :
         {&nsb_scale_, &time_origin_, &trigger_time_, &group_time_, &weight_in_, &photons_fiducial_,
          &weight_gap_, &weight_masked_, &weight_back_, &readout_start_, &central_time_}) {
      c->close();
    }
    for (auto *c : {&event_, &telescope_, &reuse_, &first_group_, &rows_, &pe_primary_, &pe_nsb_,
                    &readout_index_}) {
      c->close();
    }
    for (auto *c : {&pedestal_, &triggered_, &skipped_, &group_fired_, &readout_forced_, &accepted_,
                    &in_coincidence_, &readout_}) {
      c->close();
    }
    pe_pixel_.close();
    pe_nsb_pixel_.close();
    pe_first_time_.close();
    samples_.close();
  }

  template <class T> using Column = streaming_detail::Column<T>;

  std::filesystem::path path_;
  std::uint64_t seed_;
  std::string name_;
  std::vector<std::int64_t> pixel_id_;
  std::size_t groups_, n_pixels_, n_gains_, n_samples_;
  std::size_t n_{0}, n_read_{0};
  bool any_fiducial_{false};
  Column<double> nsb_scale_, time_origin_, trigger_time_, group_time_, weight_in_,
      photons_fiducial_, weight_gap_, weight_masked_, weight_back_, readout_start_, central_time_;
  Column<std::int64_t> event_, telescope_, reuse_, first_group_, rows_, pe_primary_, pe_nsb_,
      readout_index_;
  Column<bool> pedestal_, triggered_, skipped_, group_fired_, readout_forced_, accepted_,
      in_coincidence_, readout_;
  Column<std::uint32_t> pe_pixel_, pe_nsb_pixel_;
  Column<float> pe_first_time_;
  Column<std::uint16_t> samples_;
};

// The EventIO output, shower by shower (see the head of this file).
class EventioStreamWriter {
public:
  EventioStreamWriter(std::filesystem::path path, const TempDir &temp, const ArrayConfig &array,
                      const Models &models, std::optional<double> focal_length,
                      const eventio_output::HistoryMetadata *history)
      : path_(std::move(path)), array_(array), models_(models), focal_length_(focal_length),
        history_(history), body_path_(temp.file("eventio-body")),
        calibration_path_(temp.file("eventio-calibration")),
        body_(body_path_, std::ios::binary | std::ios::trunc),
        calibration_(calibration_path_, std::ios::binary | std::ios::trunc) {
    if (!body_) {
      throw std::runtime_error("cannot create temporary file " + body_path_.string());
    }
    if (!calibration_) {
      throw std::runtime_error("cannot create temporary file " + calibration_path_.string());
    }
  }

  // One pedestal event; the calibration events precede the events of the showers in the output.
  void add_calibration(const EventRecord &record, const ArrayTriggerConfig &config) {
    write_calibration(calibration_, record, config, models_, state_);
  }

  // The telescope events of one shower with their array events (indices into `records`).
  void add_shower(std::uint32_t shower, const std::vector<EventRecord> &records,
                  const std::vector<ArrayEvent> &events, const ArrayTriggerConfig &config,
                  const RunInfo &info) {
    std::vector<const ArrayEvent *> pointers;
    for (const ArrayEvent &event : events) {
      pointers.push_back(&event);
    }
    write_slots(shower_slots(shower, pointers, info.events), records, config, info);
    with_events_.insert(shower);
  }

  // The showers without telescope events, the head of the file, the body; returns the number of
  // array events written.
  std::size_t finish(const ArrayTriggerConfig &config, const RunInfo &info) {
    const std::vector<EventRecord> none;
    for (const auto &[shower, record] : info.events) {
      if (with_events_.count(shower) == 0) { // ascending: std::map order
        write_slots(shower_slots(shower, {}, info.events), none, config, info);
      }
    }
    close(body_, body_path_);
    close(calibration_, calibration_path_);
    std::ifstream calibration = reopen(calibration_path_);
    std::ifstream body = reopen(body_path_);
    std::ofstream out(path_, std::ios::binary);
    if (!out) {
      throw std::invalid_argument("cannot open EventIO file '" + path_.string() + "' for writing");
    }
    write_eventio_prefix(out, config, info, models_, focal_length_, history_);
    append(out, calibration, calibration_path_);
    append(out, body, body_path_);
    out.close();
    if (!out) {
      throw std::runtime_error("write failed: " + path_.string());
    }
    return state_.written;
  }

private:
  static void close(std::ofstream &file, const std::filesystem::path &path) {
    file.close();
    if (file.fail()) {
      throw std::runtime_error("write failed: " + path.string());
    }
  }

  static std::ifstream reopen(const std::filesystem::path &path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
      throw std::runtime_error("cannot read temporary file " + path.string());
    }
    return in;
  }

  static void append(std::ostream &out, std::ifstream &in, const std::filesystem::path &path) {
    std::vector<char> buffer(1U << 20);
    for (;;) {
      in.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
      if (in.gcount() > 0) {
        out.write(buffer.data(), in.gcount());
      }
      if (!in) {
        break;
      }
    }
    if (!in.eof()) { // a read error, not the end of the file
      throw std::runtime_error("read failed: " + path.string());
    }
  }

  void write_slots(const std::vector<Slot> &slots, const std::vector<EventRecord> &records,
                   const ArrayTriggerConfig &config, const RunInfo &info) {
    bool first = true;
    for (const Slot &slot : slots) {
      write_slot(body_, slot, first, records, config, array_, info, models_, state_);
      first = false;
    }
  }

  std::filesystem::path path_;
  const ArrayConfig &array_;
  const Models &models_;
  std::optional<double> focal_length_;
  const eventio_output::HistoryMetadata *history_;
  std::filesystem::path body_path_;
  std::filesystem::path calibration_path_;
  std::ofstream body_;
  std::ofstream calibration_;
  EventioState state_;
  std::set<std::uint32_t> with_events_;
};

// Groups the records of the stream by shower (they must follow each other), decides each shower
// as the buffered path decides all (decide_events, array_fields, apply_readout_mask) and passes it
// to the outputs. Errors that the buffered path reports after the run (telescopes that are not in
// the array, no pointing) are kept and thrown by finish(), in the same order, so their messages
// are the same.
class ShowerPipeline {
public:
  using PointingSource = std::function<std::optional<std::array<double, 2>>()>;

  ShowerPipeline(const ArrayConfig &array, PointingSource pointing, const RunInfo &info,
                 EventioStreamWriter *eventio, NpzSpooler *npz)
      : array_(array), pointing_(std::move(pointing)), info_(info), eventio_(eventio), npz_(npz) {
    for (const ArrayTelescope &t : array.decide.telescopes) {
      known_.insert(t.telescope);
    }
  }

  void operator()(EventRecord &&record) {
    if (record.pedestal) {
      close_shower();
      count(record);
      if (npz_ != nullptr) {
        npz_->add(record, {});
      }
      if (eventio_ != nullptr) {
        add_calibration(record);
      }
      return;
    }
    if (shower_ && *shower_ != record.event) {
      close_shower();
    }
    if (closed_.count(record.event) != 0) {
      throw std::invalid_argument(
          "event " + std::to_string(record.event) +
          ": the telescope events of a shower are not contiguous in the stream; run with "
          "--buffered");
    }
    shower_ = record.event;
    group_.push_back(std::move(record));
  }

  // The last shower; call when the stream records are done (before the pedestal events).
  void close_shower() {
    if (!shower_) {
      return;
    }
    const std::uint32_t shower = *shower_;
    shower_.reset();
    closed_.insert(shower);
    process(shower);
    group_.clear();
  }

  // Throws what the buffered path throws after the run.
  void finish() {
    close_shower();
    if (!absent_.empty()) {
      throw std::invalid_argument(
          "--array-config lacks telescopes " +
          id_list(std::vector<std::uint32_t>(absent_.begin(), absent_.end())) + " of the stream");
    }
    if (no_pointing_) {
      (void)require_pointing(std::nullopt, "the array decision");
    }
  }

  // The array configuration with the pointing, once the pointing is known.
  [[nodiscard]] std::optional<ArrayTriggerConfig> config() const { return config_; }
  [[nodiscard]] std::size_t records() const { return n_; }
  [[nodiscard]] std::size_t triggered() const { return triggered_; }
  [[nodiscard]] std::size_t skipped() const { return skipped_; }
  [[nodiscard]] std::size_t read_out() const { return read_out_; }

private:
  void count(const EventRecord &r) {
    ++n_;
    triggered_ += r.result.local.trigger.triggered ? 1 : 0;
    skipped_ += r.result.skipped ? 1 : 0;
    read_out_ += r.result.read ? 1 : 0;
  }

  void add_calibration(const EventRecord &record) {
    const auto pointing = pointing_();
    if (!pointing) {
      no_pointing_ = true;
      return;
    }
    if (!absent_.empty()) {
      return; // finish() throws
    }
    if (!config_) {
      config_ = decision_config(array_, *pointing);
    }
    eventio_->add_calibration(record, *config_);
  }

  void process(std::uint32_t shower) {
    for (const EventRecord &r : group_) {
      if (known_.count(r.telescope) == 0) {
        absent_.insert(r.telescope);
      }
    }
    const auto pointing = pointing_();
    if (!pointing) {
      no_pointing_ = true;
    }
    if (!absent_.empty() || no_pointing_) {
      for (const EventRecord &r : group_) {
        count(r);
      }
      return;
    }
    if (!config_) {
      config_ = decision_config(array_, *pointing);
    }
    const std::vector<ArrayEvent> events =
        decide_events(array_, group_, 0, group_.size(), *pointing);
    const ArrayFields fields = array_fields(array_, group_, events);
    apply_readout_mask(group_, group_.size(), fields);
    for (std::size_t i = 0; i < group_.size(); ++i) {
      count(group_[i]);
      if (npz_ != nullptr) {
        npz_->add(group_[i], {fields.accepted[i] != 0, fields.in_coincidence[i] != 0,
                              fields.readout[i] != 0, fields.central_time[i]});
      }
    }
    if (eventio_ != nullptr) {
      eventio_->add_shower(shower, group_, events, *config_, info_);
    }
  }

  const ArrayConfig &array_;
  PointingSource pointing_;
  const RunInfo &info_;
  EventioStreamWriter *eventio_;
  NpzSpooler *npz_;
  std::set<std::uint32_t> known_, absent_, closed_;
  std::optional<std::uint32_t> shower_;
  std::vector<EventRecord> group_;
  std::optional<ArrayTriggerConfig> config_;
  bool no_pointing_{false};
  std::size_t n_{0}, triggered_{0}, skipped_{0}, read_out_{0};
};

} // namespace obdeect::camera::run
