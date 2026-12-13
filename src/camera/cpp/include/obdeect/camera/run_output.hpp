#pragma once

// The npz output of `obdeect camera run` (layout in the RUN_EPILOG of
// python/obdeect/camera/cli.py): one row per telescope event, one array per quantity.

#include "obdeect/camera/npz.hpp"
#include "obdeect/camera/run.hpp"
#include "obdeect/camera/run_eventio.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace obdeect::camera::run {

namespace output_detail {

// A bool array that numpy reads as '|b1' (std::vector<bool> is not contiguous).
class Flags {
public:
  explicit Flags(std::size_t n) : data_(std::make_unique<bool[]>(n)), size_(n) {}
  bool &operator[](std::size_t i) { return data_[i]; }
  [[nodiscard]] std::span<const bool> span() const { return {data_.get(), size_}; }

private:
  std::unique_ptr<bool[]> data_;
  std::size_t size_;
};

} // namespace output_detail

// Writes the results to `path`. `realized`: every camera of the run was realized; `run`: the run
// number of the stream (-1 when it has none). One camera model for all telescopes. `array`: the
// array fields of --array-config (array_* arrays), or null. `trigger_only`: the records come from
// --trigger-only; the per-pixel arrays (pe_pixel, pe_nsb_pixel, pe_first_time) are not written
// and samples is empty.
inline void write_npz(const std::filesystem::path &path, const std::vector<EventRecord> &records,
                      const CameraModel &model, std::uint64_t seed, bool realized,
                      std::optional<std::uint32_t> run, const ArrayFields *array = nullptr,
                      bool trigger_only = false) {
  using output_detail::Flags;
  const std::size_t n = records.size();
  const std::size_t groups = model.trigger.groups.size();
  const std::size_t n_pixels = model.pixels.id.size();
  const std::size_t n_gains = model.electronics.gains.size();
  const std::size_t n_samples = model.electronics.n_samples;

  std::vector<std::int64_t> readout_index(n, -1);
  std::size_t n_read = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (records[i].result.read) {
      readout_index[i] = static_cast<std::int64_t>(n_read++);
    }
  }
  const std::size_t sample_size = n_gains * n_pixels * n_samples;
  std::vector<std::uint16_t> samples(n_read * sample_size);
  for (std::size_t i = 0; i < n; ++i) {
    if (records[i].result.read) {
      const auto &s = records[i].result.samples;
      std::copy(s.begin(), s.end(),
                samples.begin() + static_cast<std::ptrdiff_t>(
                                      static_cast<std::size_t>(readout_index[i]) * sample_size));
    }
  }

  std::vector<std::int64_t> pixel_id(model.pixels.id.begin(), model.pixels.id.end());
  std::vector<double> nsb_scale(n), time_origin(n), trigger_time(n), weight_in(n), weight_gap(n),
      weight_masked(n), weight_back(n), readout_start(n);
  std::vector<std::int64_t> event(n), telescope(n), reuse(n), first_group(n), rows(n),
      pe_primary(n), pe_nsb(n);
  Flags pedestal(n), triggered(n), skipped(n), forced(n), group_fired(n * groups);
  std::vector<double> group_time(n * groups);
  const std::size_t pixel_events = trigger_only ? 0 : n;
  std::vector<std::uint32_t> pe_pixel(pixel_events * n_pixels),
      pe_nsb_pixel(pixel_events * n_pixels);
  std::vector<float> pe_first_time(pixel_events * n_pixels);
  // The photons_fiducial array is written only when the stream gives it (NaN for the others).
  const bool has_photons_fiducial =
      std::any_of(records.begin(), records.end(),
                  [](const EventRecord &r) { return !std::isnan(r.result.photons_fiducial); });
  std::vector<double> photons_fiducial(has_photons_fiducial ? n : 0);
  for (std::size_t i = 0; i < n; ++i) {
    const EventRecord &r = records[i];
    const EventResult &e = r.result;
    nsb_scale[i] = r.nsb_scale;
    event[i] = r.event;
    telescope[i] = r.telescope;
    reuse[i] = r.reuse;
    pedestal[i] = r.pedestal;
    triggered[i] = e.local.trigger.triggered;
    skipped[i] = e.skipped;
    time_origin[i] = e.time_origin;
    trigger_time[i] = e.local.trigger.time - e.time_origin;
    first_group[i] = e.local.trigger.first_group;
    for (std::size_t g = 0; g < groups; ++g) {
      group_fired[i * groups + g] = e.local.trigger.group_fired.at(g) != 0;
      group_time[i * groups + g] = e.local.trigger.group_time.at(g);
    }
    rows[i] = static_cast<std::int64_t>(e.counts.rows);
    weight_in[i] = e.counts.weight_in;
    if (has_photons_fiducial) {
      photons_fiducial[i] = e.photons_fiducial;
    }
    weight_gap[i] = e.counts.weight_gap;
    weight_masked[i] = e.counts.weight_masked;
    weight_back[i] = e.counts.weight_back;
    pe_primary[i] = static_cast<std::int64_t>(e.local.primary_photoelectrons);
    pe_nsb[i] = static_cast<std::int64_t>(e.local.nsb_photoelectrons);
    for (std::size_t p = 0; p < n_pixels && !trigger_only; ++p) {
      pe_pixel[i * n_pixels + p] = e.truth.primary.at(p);
      pe_nsb_pixel[i * n_pixels + p] = e.truth.nsb.at(p);
      pe_first_time[i * n_pixels + p] = static_cast<float>(e.truth.first_time.at(p));
    }
    readout_start[i] =
        e.read ? e.readout_start + e.time_origin : std::numeric_limits<double>::quiet_NaN();
    forced[i] = e.read && (r.pedestal || !e.local.trigger.triggered);
  }

  npz::Writer w(path);
  w.add("seed", seed);
  w.add("realized", realized);
  w.add("run", static_cast<std::int64_t>(run ? static_cast<std::int64_t>(*run) : -1));
  w.add("nsb_scale", std::span<const double>(nsb_scale), {n});
  w.add("camera_name", std::string_view(model.name));
  w.add("pixel_id", std::span<const std::int64_t>(pixel_id), {n_pixels});
  w.add("event", std::span<const std::int64_t>(event), {n});
  w.add("telescope", std::span<const std::int64_t>(telescope), {n});
  w.add("reuse", std::span<const std::int64_t>(reuse), {n});
  w.add("pedestal", pedestal.span(), {n});
  w.add("triggered", triggered.span(), {n});
  w.add("skipped", skipped.span(), {n});
  w.add("time_origin", std::span<const double>(time_origin), {n});
  w.add("trigger_time", std::span<const double>(trigger_time), {n});
  w.add("first_group", std::span<const std::int64_t>(first_group), {n});
  w.add("group_fired", group_fired.span(), {n, groups});
  w.add("group_time", std::span<const double>(group_time), {n, groups});
  w.add("rows", std::span<const std::int64_t>(rows), {n});
  w.add("weight_in", std::span<const double>(weight_in), {n});
  if (has_photons_fiducial) {
    w.add("photons_fiducial", std::span<const double>(photons_fiducial), {n});
  }
  w.add("weight_gap", std::span<const double>(weight_gap), {n});
  w.add("weight_masked", std::span<const double>(weight_masked), {n});
  w.add("weight_back", std::span<const double>(weight_back), {n});
  w.add("photoelectrons_primary", std::span<const std::int64_t>(pe_primary), {n});
  w.add("photoelectrons_nsb", std::span<const std::int64_t>(pe_nsb), {n});
  if (!trigger_only) {
    w.add("pe_pixel", std::span<const std::uint32_t>(pe_pixel), {n, n_pixels});
    w.add("pe_nsb_pixel", std::span<const std::uint32_t>(pe_nsb_pixel), {n, n_pixels});
    w.add("pe_first_time", std::span<const float>(pe_first_time), {n, n_pixels});
  }
  w.add("readout_start", std::span<const double>(readout_start), {n});
  w.add("readout_forced", forced.span(), {n});
  w.add("readout_index", std::span<const std::int64_t>(readout_index), {n});
  w.add("samples", std::span<const std::uint16_t>(samples), {n_read, n_gains, n_pixels, n_samples});
  if (array != nullptr) {
    Flags accepted(n), in_coincidence(n), readout(n);
    for (std::size_t i = 0; i < n; ++i) {
      accepted[i] = array->accepted[i] != 0;
      in_coincidence[i] = array->in_coincidence[i] != 0;
      readout[i] = array->readout[i] != 0;
    }
    w.add("array_accepted", accepted.span(), {n});
    w.add("array_in_coincidence", in_coincidence.span(), {n});
    w.add("array_readout", readout.span(), {n});
    w.add("array_central_time", std::span<const double>(array->central_time), {n});
  }
  w.finish();
}

} // namespace obdeect::camera::run
