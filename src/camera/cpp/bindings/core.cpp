// nanobind extension obdeect.camera._core: the only C++ file that depends on Python.
//
// The Python side passes a model dictionary checked by obdeect.camera.model.check; it is
// converted to obdeect::camera::CameraModel here, with the key path in every error message,
// and validated by CameraModel::validate.

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include "obdeect/camera/array_trigger.hpp"
#include "obdeect/camera/eventio_input.hpp"
#include "obdeect/camera/eventio_output.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/model_json.hpp"
#include "obdeect/camera/model_source.hpp"
#include "obdeect/camera/realize.hpp"
#include "obdeect/camera/simulate.hpp"
#include "obdeect/camera/telescope.hpp"
#include "obdeect/stream/photons.hpp"
#include "obdeect/stream/version.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace nb = nanobind;
using namespace obdeect::camera;

namespace {

using obdeect::camera::source::bad;
using obdeect::camera::source::integer_in_range;

class Section {
public:
  Section(nb::handle h, std::string path) : path_(std::move(path)) {
    if (!nb::isinstance<nb::dict>(h))
      bad(path_, "expected a dictionary");
    dict_ = nb::borrow<nb::dict>(h);
  }

  [[nodiscard]] std::string where(const char *key) const { return path_ + "." + key; }

  [[nodiscard]] bool has_value(const char *key) const {
    return dict_.contains(nb::str(key)) && !dict_[nb::str(key)].is_none();
  }

  [[nodiscard]] nb::object get(const char *key) const {
    if (!dict_.contains(nb::str(key)))
      bad(where(key), "missing");
    return dict_[nb::str(key)];
  }

  [[nodiscard]] Section section(const char *key) const { return {get(key), where(key)}; }

  [[nodiscard]] double real(const char *key) const { return to_real(get(key), where(key)); }

  [[nodiscard]] std::int64_t integer(const char *key) const {
    return to_integer(get(key), where(key));
  }

  [[nodiscard]] std::string text(const char *key) const {
    const nb::object v = get(key);
    if (!nb::isinstance<nb::str>(v))
      bad(where(key), "expected a string");
    return nb::cast<std::string>(v);
  }

  [[nodiscard]] std::vector<double> reals(const char *key) const {
    std::vector<double> out;
    const std::string w = where(key);
    for (nb::handle item : list(key))
      out.push_back(to_real(item, w));
    return out;
  }

  template <class Int> [[nodiscard]] std::vector<Int> integers(const char *key) const {
    std::vector<Int> out;
    const std::string w = where(key);
    for (nb::handle item : list(key)) {
      out.push_back(integer_in_range<Int>(to_integer(item, w), w));
    }
    return out;
  }

  [[nodiscard]] std::vector<std::int64_t> signed_integers(const char *key) const {
    std::vector<std::int64_t> out;
    const std::string w = where(key);
    for (nb::handle item : list(key))
      out.push_back(to_integer(item, w));
    return out;
  }

  [[nodiscard]] bool flag(const char *key) const {
    const nb::object v = get(key);
    if (!nb::isinstance<nb::bool_>(v))
      bad(where(key), "expected true or false");
    return nb::cast<bool>(v);
  }

  // Element i of the list at key, as an object (path key[i]).
  [[nodiscard]] Section element(const char *key, std::size_t i) const {
    const nb::list items = list(key);
    const nb::object item = items[i];
    return {item, where(key) + "[" + std::to_string(i) + "]"};
  }

  [[nodiscard]] std::size_t count(const char *key) const { return list(key).size(); }

  // Size of element i of the list at key, which must itself be a list.
  [[nodiscard]] std::size_t member_count(const char *key, std::size_t i) const {
    const nb::object m = list(key)[i];
    if (!nb::isinstance<nb::list>(m))
      bad(where(key), "expected a list per member");
    return nb::len(m);
  }

  // Integer j of element i of the list at key.
  [[nodiscard]] std::int64_t member_integer(const char *key, std::size_t i, std::size_t j) const {
    const nb::list member = nb::borrow<nb::list>(list(key)[i]);
    const nb::object item = member[j];
    return to_integer(item, where(key));
  }

  [[nodiscard]] nb::list list(const char *key) const {
    const nb::object v = get(key);
    if (!nb::isinstance<nb::list>(v))
      bad(where(key), "expected a list");
    return nb::borrow<nb::list>(v);
  }

  [[nodiscard]] Curve curve(const char *key) const {
    const Section c = section(key);
    return Curve{c.reals("x"), c.reals("y")};
  }

private:
  static double to_real(nb::handle v, const std::string &w) {
    if (nb::isinstance<nb::bool_>(v) ||
        !(nb::isinstance<nb::int_>(v) || nb::isinstance<nb::float_>(v)))
      bad(w, "expected a number");
    const double out = nb::cast<double>(v);
    if (!std::isfinite(out))
      bad(w, "expected a finite number");
    return out;
  }

  static std::int64_t to_integer(nb::handle v, const std::string &w) {
    if (nb::isinstance<nb::bool_>(v) || !nb::isinstance<nb::int_>(v))
      bad(w, "expected an integer");
    std::int64_t out{};
    if (!nb::try_cast(v, out))
      bad(w, "integer out of range");
    return out;
  }

  nb::dict dict_;
  std::string path_;
};

} // namespace

CameraModel to_model(nb::handle h) {
  return obdeect::camera::source::to_model(Section(h, "model"));
}

// ---- Simulation: one telescope (simulate_telescope) and the array decision (decide_array) ----

namespace {

using Photons = nb::ndarray<const float, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

// Every accepted column is required, including cz for the camera-frame direction.
constexpr std::array<const char *, 8> kSimulationColumns{"x",  "y", "cx", "cy",
                                                         "cz", "t", "w",  "wavelength"};
// Optional photon column: hit height on a curved focal surface (0 on the camera plane when absent).
constexpr const char *kOptionalPhotonColumn = "z";

bool in_list(const std::string &name, const auto &names) {
  return std::find(names.begin(), names.end(), name) != names.end();
}

std::optional<obdeect::stream::Column> column_of(const std::string &name) {
  for (std::uint32_t i = 0; i < obdeect::stream::n_columns; ++i) {
    const auto column = static_cast<obdeect::stream::Column>(i);
    if (name == obdeect::stream::column_name(column)) {
      return column;
    }
  }
  return std::nullopt;
}

// The photon columns of one simulate_telescope call: the Python arrays, which the call keeps alive.
struct PyPhotonColumns {
  std::vector<std::pair<obdeect::stream::Column, Photons>> arrays;
  std::size_t rows{};
};

PyPhotonColumns photon_columns(const nb::dict &photons) {
  PyPhotonColumns out;
  bool have_rows = false;
  for (auto item : photons) {
    const auto name = nb::cast<std::string>(item.first);
    const auto column = column_of(name);
    if ((!in_list(name, kSimulationColumns) && name != kOptionalPhotonColumn) || !column) {
      throw nb::value_error(("unknown photon column '" + name + "'").c_str());
    }
    Photons array;
    if (!nb::try_cast(nb::handle(item.second), array, false)) {
      throw nb::type_error(
          ("photon column '" + name + "' must be a 1-D C-contiguous float32 numpy array").c_str());
    }
    if (!have_rows) {
      out.rows = array.shape(0);
      have_rows = true;
    } else if (array.shape(0) != out.rows) {
      throw nb::value_error("photon columns differ in length");
    }
    out.arrays.emplace_back(*column, array);
  }
  for (const char *name : kSimulationColumns) {
    const bool present = std::any_of(out.arrays.begin(), out.arrays.end(), [&](const auto &item) {
      return std::string(obdeect::stream::column_name(item.first)) == name;
    });
    if (!present) {
      throw nb::value_error(("photon columns lack '" + std::string(name) + "'").c_str());
    }
  }
  return out;
}

// The columns as the plain view of the shared simulation code (the arrays stay alive in `cols`).
obdeect::camera::PhotonColumns column_view(const PyPhotonColumns &cols) {
  obdeect::camera::PhotonColumns view;
  view.rows = cols.rows;
  for (const auto &item : cols.arrays) {
    view.arrays.push_back({item.first, item.second.data()});
  }
  return view;
}

// A NumPy array that owns a copy of `values`, with the given shape.
template <class T>
nb::object numpy_array(std::vector<T> &&values, std::initializer_list<std::size_t> shape) {
  auto *owned = new std::vector<T>(std::move(values));
  nb::capsule owner(owned, [](void *p) noexcept { delete static_cast<std::vector<T> *>(p); });
  return nb::cast(nb::ndarray<nb::numpy, T>(owned->data(), shape, owner));
}

// {factor: (wavelength_nm, bound)} of the Python dictionary; the checks are in with_bounds.
EfficiencyBounds efficiency_bounds(const std::optional<nb::dict> &envelopes) {
  EfficiencyBounds out;
  if (!envelopes) {
    return out;
  }
  for (const auto item : *envelopes) {
    const std::string name = nb::cast<std::string>(item.first);
    const nb::tuple pair = nb::cast<nb::tuple>(item.second);
    if (pair.size() != 2) {
      throw nb::value_error(
          ("efficiency bound of " + name + ": give (wavelength_nm, bound)").c_str());
    }
    out[name] = {nb::cast<std::vector<double>>(pair[0]), nb::cast<std::vector<double>>(pair[1])};
  }
  return out;
}

// The compiled camera: validated model, pixel index and SPE sampler, shared read-only. Realized
// cameras carry the (seed, run, telescope) of their realization; nominal ones have none.
class PyCompiledCamera {
public:
  PyCompiledCamera(nb::dict model, std::optional<std::uint64_t> seed,
                   std::optional<std::uint32_t> run, std::optional<std::uint32_t> telescope,
                   bool nominal, double nsb_scale, std::optional<nb::dict> envelopes)
      : camera_(
            with_bounds(model_to_compile(to_model(model), seed, run, telescope, nominal, nsb_scale),
                        efficiency_bounds(envelopes))),
        realized_(seed.has_value()), run_(run), telescope_(telescope), nsb_scale_(nsb_scale) {}
  [[nodiscard]] double nsb_scale() const { return nsb_scale_; }
  [[nodiscard]] const CompiledCamera &camera() const { return camera_; }
  [[nodiscard]] bool realized() const { return realized_; }
  [[nodiscard]] std::optional<std::uint32_t> run() const { return run_; }
  [[nodiscard]] std::optional<std::uint32_t> telescope() const { return telescope_; }

private:
  CompiledCamera camera_;
  bool realized_;
  std::optional<std::uint32_t> run_;
  std::optional<std::uint32_t> telescope_;
  double nsb_scale_;
};

nb::dict simulate_telescope(const PyCompiledCamera &camera, nb::dict photons, std::uint64_t seed,
                            std::uint32_t event, std::uint32_t telescope, std::uint32_t reuse,
                            std::uint64_t first_index, bool include_nsb, bool with_readout,
                            std::optional<double> forced_readout_time, bool calibration,
                            std::uint32_t chunk_rows, bool allow_weighted,
                            std::optional<double> photons_fiducial) {
  const PyPhotonColumns py_cols = photon_columns(photons);
  const obdeect::camera::PhotonColumns cols = column_view(py_cols);
  const CompiledCamera &cam = camera.camera();
  EventOptions options;
  options.seed = seed;
  options.event = event;
  options.telescope = telescope;
  options.reuse = reuse;
  options.first_index = first_index;
  options.include_nsb = include_nsb;
  options.with_readout = with_readout;
  options.forced_readout_time = forced_readout_time;
  options.calibration = calibration;
  options.chunk_rows = chunk_rows;
  options.allow_weighted = allow_weighted;
  options.photons_fiducial = photons_fiducial;
  EventResult result;
  {
    nb::gil_scoped_release release;
    result = simulate_event(cam, cols, options);
  }
  LocalTrigger &local = result.local;
  const std::size_t n_groups = local.trigger.group_fired.size();
  nb::dict trigger;
  trigger["triggered"] = nb::bool_(local.trigger.triggered);
  trigger["time"] = nb::float_(local.trigger.time - result.time_origin);
  trigger["first_group"] = nb::int_(local.trigger.first_group);
  trigger["group_fired"] = numpy_array(
      std::vector<std::uint8_t>(local.trigger.group_fired.begin(), local.trigger.group_fired.end()),
      {n_groups});
  trigger["group_time"] = numpy_array(std::move(local.trigger.group_time), {n_groups});
  // Majority trigger only: per pixel, 1 if its discriminator fired (empty for the other kinds).
  trigger["pixel_fired"] = numpy_array(
      std::vector<std::uint8_t>(local.trigger.pixel_fired.begin(), local.trigger.pixel_fired.end()),
      {local.trigger.pixel_fired.size()});

  nb::dict counts;
  counts["rows"] = nb::int_(result.counts.rows);
  counts["weight_in"] = nb::float_(result.counts.weight_in);
  counts["weight_gap"] = nb::float_(result.counts.weight_gap);
  counts["weight_masked"] = nb::float_(result.counts.weight_masked);
  counts["weight_back"] = nb::float_(result.counts.weight_back);
  counts["weight_qe"] = nb::float_(result.counts.weight_qe);
  counts["photoelectrons_primary"] = nb::int_(local.primary_photoelectrons);
  counts["photoelectrons_nsb"] = nb::int_(local.nsb_photoelectrons);

  nb::dict out;
  const std::size_t n_pix = cam.model().pixels.size();
  out["trigger"] = trigger;
  out["counts"] = counts;
  out["photons_fiducial"] = nb::float_(result.photons_fiducial);
  out["pixel_photoelectrons"] = numpy_array(std::move(result.truth.primary), {n_pix});
  out["pixel_nsb_photoelectrons"] = numpy_array(std::move(result.truth.nsb), {n_pix});
  out["pixel_first_time"] = numpy_array(std::move(result.truth.first_time), {n_pix});
  // Frame of the reported times: t0 (time_origin) is photon frame; the FADC grid origin, the
  // readout start and the trigger times are relative to t0 (trace_start is the grid origin).
  out["time_origin"] = nb::float_(result.time_origin);
  out["skipped"] = nb::bool_(result.skipped);
  out["grid_origin"] = nb::float_(result.grid_origin);
  // Photo-electron list (store_photoelectrons): None, or the primary photo-electrons sorted by
  // pixel then time; time (ns, float32) is the absolute arrival time at the photosensor in the
  // photon frame, not relative to time_origin.
  if (result.pe_list) {
    nb::dict pe;
    const std::size_t n_pe = result.pe_pixel.size();
    pe["pixel"] = numpy_array(std::move(result.pe_pixel), {n_pe});
    pe["time"] = numpy_array(std::move(result.pe_time), {n_pe});
    out["photoelectrons"] = pe;
  } else {
    out["photoelectrons"] = nb::none();
  }
  if (result.read) {
    const Electronics &e = cam.model().electronics;
    out["readout_start"] = nb::float_(result.readout_start);
    out["samples"] = numpy_array(std::move(result.samples),
                                 {e.gains.size(), cam.model().pixels.size(), e.n_samples});
  } else {
    out["readout_start"] = nb::none();
    out["samples"] = nb::none();
  }
  return out;
}

// Keys of a config or summary dictionary: anything else is rejected, never discarded.
void only_keys(nb::handle h, const std::string &path, std::initializer_list<const char *> allowed) {
  for (auto item : nb::borrow<nb::dict>(h)) {
    const auto key = nb::cast<std::string>(item.first);
    if (std::find_if(allowed.begin(), allowed.end(),
                     [&](const char *name) { return key == name; }) == allowed.end()) {
      bad(path, "unknown key '" + key + "'");
    }
  }
}

std::uint32_t uint32_of(const Section &s, const char *key) {
  const std::int64_t v = s.integer(key);
  if (v < 0 || v > static_cast<std::int64_t>(UINT32_MAX)) {
    bad(s.where(key), "expected an integer from 0 to 2^32 - 1");
  }
  return static_cast<std::uint32_t>(v);
}

bool flag_of(const Section &s, const char *key) {
  const nb::object v = s.get(key);
  if (!nb::isinstance<nb::bool_>(v)) {
    bad(s.where(key), "expected true or false");
  }
  return nb::cast<bool>(v);
}

bool flag_or(const Section &s, const char *key, bool fallback) {
  return s.has_value(key) ? flag_of(s, key) : fallback;
}

ArrayTriggerConfig array_trigger_config(nb::handle h) {
  const Section top(h, "config");
  only_keys(h, "config",
            {"telescopes", "groups", "pointing_azimuth", "pointing_zenith", "wavefront_speed"});
  ArrayTriggerConfig c;
  std::size_t i = 0;
  for (nb::handle item : top.list("telescopes")) {
    const std::string path = top.where("telescopes") + "[" + std::to_string(i++) + "]";
    const Section t(item, path);
    only_keys(item, path, {"telescope", "x", "y", "z"});
    c.telescopes.push_back(
        ArrayTelescope{uint32_of(t, "telescope"), t.real("x"), t.real("y"), t.real("z")});
  }
  i = 0;
  for (nb::handle item : top.list("groups")) {
    const std::string path = top.where("groups") + "[" + std::to_string(i++) + "]";
    const Section g(item, path);
    only_keys(item, path,
              {"telescopes", "multiplicity", "window", "hard_stereo", "min_separation"});
    CoincidenceGroup group;
    group.telescopes = g.integers<std::uint32_t>("telescopes");
    group.multiplicity = uint32_of(g, "multiplicity");
    group.window = g.real("window");
    group.hard_stereo = flag_or(g, "hard_stereo", false);
    group.min_separation = g.has_value("min_separation") ? g.real("min_separation") : 0.0;
    c.groups.push_back(std::move(group));
  }
  c.pointing_azimuth = top.real("pointing_azimuth");
  c.pointing_zenith = top.real("pointing_zenith");
  if (top.has_value("wavefront_speed")) {
    c.wavefront_speed = top.real("wavefront_speed");
  }
  return c;
}

std::vector<TelescopeSummary> summaries_of(nb::handle h) {
  if (!nb::isinstance<nb::list>(h)) {
    bad("summaries", "expected a list");
  }
  std::vector<TelescopeSummary> out;
  std::size_t i = 0;
  for (nb::handle item : nb::borrow<nb::list>(h)) {
    const std::string path = "summaries[" + std::to_string(i++) + "]";
    const Section s(item, path);
    only_keys(item, path,
              {"telescope", "status", "triggered", "trigger_bits", "trigger_time", "time_origin",
               "delay", "mono"});
    TelescopeSummary x;
    x.telescope = uint32_of(s, "telescope");
    const std::string status = s.has_value("status") ? s.text("status") : "completed";
    if (status == "completed") {
      x.status = TelescopeStatus::completed;
    } else if (status == "skipped") {
      x.status = TelescopeStatus::skipped;
    } else if (status == "failed") {
      x.status = TelescopeStatus::failed;
    } else {
      bad(s.where("status"), "expected 'completed', 'skipped' or 'failed'");
    }
    x.triggered = flag_of(s, "triggered");
    x.trigger_bits = s.has_value("trigger_bits") ? uint32_of(s, "trigger_bits") : 0U;
    // Times are required for a triggered telescope and optional otherwise.
    if (x.triggered || s.has_value("trigger_time")) {
      x.trigger_time = s.real("trigger_time");
    }
    if (x.triggered || s.has_value("time_origin")) {
      x.time_origin = s.real("time_origin");
    }
    if (x.triggered || s.has_value("delay")) {
      x.delay = s.real("delay");
    }
    x.mono = flag_or(s, "mono", false);
    out.push_back(x);
  }
  return out;
}

// Readouts of the telescopes of one array event: dictionaries with telescope, local_count,
// start_bin, readout_time and relative_trigger_time (ns, as eventio_output.hpp) and samples, a
// uint16 array (gains, pixels, samples), high gain first.
std::vector<eventio_output::TelescopeReadout> readouts_of(nb::handle h) {
  if (!nb::isinstance<nb::list>(h)) {
    bad("readouts", "expected a list");
  }
  using Samples = nb::ndarray<const std::uint16_t, nb::ndim<3>, nb::c_contig, nb::device::cpu>;
  std::vector<eventio_output::TelescopeReadout> out;
  std::size_t i = 0;
  for (nb::handle item : nb::borrow<nb::list>(h)) {
    const std::string path = "readouts[" + std::to_string(i++) + "]";
    const Section r(item, path);
    only_keys(item, path,
              {"telescope", "local_count", "start_bin", "readout_time", "relative_trigger_time",
               "samples", "trigger_pixels"});
    eventio_output::TelescopeReadout x;
    x.telescope = uint32_of(r, "telescope");
    x.local_count = uint32_of(r, "local_count");
    x.start_bin = uint32_of(r, "start_bin");
    x.readout_time = r.real("readout_time");
    x.relative_trigger_time = r.real("relative_trigger_time");
    if (r.has_value("trigger_pixels"))
      x.trigger_pixels = r.integers<std::uint32_t>("trigger_pixels");
    Samples samples;
    if (!nb::try_cast(r.get("samples"), samples, false)) {
      bad(r.where("samples"), "expected a 3-D C-contiguous uint16 array (gains, pixels, samples)");
    }
    x.n_gains = static_cast<std::uint32_t>(samples.shape(0));
    x.n_pixels = static_cast<std::uint32_t>(samples.shape(1));
    x.n_samples = static_cast<std::uint32_t>(samples.shape(2));
    const std::size_t total = samples.shape(0) * samples.shape(1) * samples.shape(2);
    x.samples.assign(samples.data(), samples.data() + total);
    out.push_back(std::move(x));
  }
  return out;
}

// Photo-electron lists of the MC truth (1208, see eventio_output.hpp): a list of dicts {telescope,
// n_pixels, pixels (ascending ids), counts (per pixel), times (float32 array, pixel after pixel)};
// the array index is the telescope's position in the array config. Absent: none.
std::vector<eventio_output::PhotoelectronRecord> photoelectrons_of(const Section &top,
                                                                   const ArrayTriggerConfig &c) {
  std::vector<eventio_output::PhotoelectronRecord> out;
  if (!top.has_value("photoelectrons"))
    return out;
  using Times = nb::ndarray<const float, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
  const nb::object v = top.get("photoelectrons");
  if (!nb::isinstance<nb::list>(v))
    bad("mc.photoelectrons", "expected a list");
  std::size_t i = 0;
  for (nb::handle item : nb::borrow<nb::list>(v)) {
    const std::string path = "mc.photoelectrons[" + std::to_string(i++) + "]";
    const Section p(item, path);
    only_keys(item, path, {"telescope", "n_pixels", "pixels", "counts", "times"});
    const std::uint32_t telescope = uint32_of(p, "telescope");
    std::uint32_t index = 0;
    bool found = false;
    for (std::size_t k = 0; k < c.telescopes.size(); ++k) {
      if (c.telescopes[k].telescope == telescope) {
        index = static_cast<std::uint32_t>(k);
        found = true;
      }
    }
    if (!found)
      throw nb::value_error(("mc: photo-electron list of telescope " + std::to_string(telescope) +
                             " which is not in the array config")
                                .c_str());
    eventio_output::PhotoelectronRecord r;
    r.index = index;
    r.n_pixels = uint32_of(p, "n_pixels");
    r.pixels = p.integers<std::uint32_t>("pixels");
    r.counts = p.integers<std::uint32_t>("counts");
    std::int64_t total = 0;
    for (const std::uint32_t n : r.counts)
      total += n;
    if (total > std::numeric_limits<std::int32_t>::max())
      bad(p.where("counts"), "too many photo-electrons");
    r.npe = static_cast<std::int32_t>(total);
    Times times;
    if (!nb::try_cast(p.get("times"), times, false))
      bad(p.where("times"), "expected a 1-D C-contiguous float32 array");
    r.times.assign(times.data(), times.data() + times.shape(0));
    out.push_back(std::move(r));
  }
  return out;
}

// String values of a Python dict (the keys and values must be str).
eventio_output::HistoryValues history_values(const nb::dict &d) {
  eventio_output::HistoryValues values;
  for (auto item : d) {
    values[nb::cast<std::string>(item.first)] = nb::cast<std::string>(item.second);
  }
  return values;
}

// EventIO file of a run (hessio layout, docs/camera/output.md): write_run once, then
// write_telescope for each telescope, then write_event per array event. Errors are ValueError.
class PyEventioWriter {
public:
  explicit PyEventioWriter(const std::string &path) : out_(path, std::ios::binary) {
    if (!out_) {
      throw nb::value_error(("cannot open EventIO file '" + path + "' for writing").c_str());
    }
  }

  void write_run(std::int32_t run, std::int32_t time, const std::string &target,
                 const std::string &observer, nb::handle config) {
    const ArrayTriggerConfig c = array_trigger_config(config);
    eventio_output::RunInfo info;
    info.run = run;
    info.time = time;
    info.target = target;
    info.observer = observer;
    info.telescopes = c.telescopes;
    info.direction_az = c.pointing_azimuth;
    info.direction_alt = std::numbers::pi / 2.0 - c.pointing_zenith;
    eventio_output::write_run_header(out_, info);
  }

  // Simulation history (HistoryMeta): global values and per telescope (id -> values).
  void write_history(nb::dict global, nb::dict telescopes) {
    eventio_output::HistoryMetadata history;
    history.global = history_values(global);
    for (auto item : telescopes) {
      history.telescopes[nb::cast<std::uint32_t>(item.first)] =
          history_values(nb::borrow<nb::dict>(item.second));
    }
    eventio_output::write_history(out_, history);
  }

  void write_telescope(nb::dict model, std::uint32_t telescope,
                       std::optional<double> focal_length) {
    const CameraModel m = to_model(model);
    eventio_output::write_camera(out_, telescope, m, focal_length);
    eventio_output::write_telescope_description(out_, telescope, m,
                                                eventio_output::TrackingSetup{});
  }

  // MC truth of the event before its array event (see eventio_output.hpp): ``mc`` is None, or a
  // dict {"shower": {shower, primary_id, energy_gev, azimuth_rad (N->E), altitude_rad,
  // first_interaction_m (None: unknown), core_x_m, core_y_m (hessio frame)}, "telescopes":
  // telescope ids, "npe",
  // "photons" (fiducial-sphere photons), "photons_atm_qe"} with one value per listed telescope. The
  // photo-electron sum (written when pe_sum) has one entry per telescope of the array (config
  // order); a telescope of the array that is not listed gets zeros. A listed telescope that is not
  // in the array is rejected, not dropped.
  void write_mc(std::uint32_t event_id, nb::handle mc, const ArrayTriggerConfig &c,
                bool shower_block, bool pe_sum) {
    const Section top(mc, "mc");
    only_keys(mc, "mc",
              {"shower", "telescopes", "npe", "photons", "photons_atm_qe", "photoelectrons"});
    const Section sh = top.section("shower");
    eventio_output::McShower shower;
    shower.shower = uint32_of(sh, "shower");
    shower.primary_id = static_cast<std::int32_t>(sh.integer("primary_id"));
    shower.energy_gev = sh.real("energy_gev");
    shower.azimuth_rad = sh.real("azimuth_rad");
    shower.altitude_rad = sh.real("altitude_rad");
    // The key is required; None means an unknown height (no first_interaction_m in the stream),
    // written as NaN.
    const nb::object height = sh.get("first_interaction_m");
    shower.first_interaction_m = height.is_none() ? std::numeric_limits<double>::quiet_NaN()
                                                  : sh.real("first_interaction_m");
    shower.core_x_m = sh.real("core_x_m");
    shower.core_y_m = sh.real("core_y_m");
    const std::vector<std::uint32_t> ids = top.integers<std::uint32_t>("telescopes");
    const std::vector<std::int32_t> npe = top.integers<std::int32_t>("npe");
    const std::vector<double> photons = top.reals("photons");
    const std::vector<double> qe = top.reals("photons_atm_qe");
    if (npe.size() != ids.size() || photons.size() != ids.size() || qe.size() != ids.size()) {
      throw nb::value_error("mc: one value per listed telescope is needed");
    }
    for (const std::uint32_t id : ids) {
      if (!std::any_of(c.telescopes.begin(), c.telescopes.end(),
                       [id](const ArrayTelescope &t) { return t.telescope == id; })) {
        std::string configured;
        for (const ArrayTelescope &t : c.telescopes) {
          configured += (configured.empty() ? "" : ", ") + std::to_string(t.telescope);
        }
        const std::string message =
            "mc: telescope " + std::to_string(id) +
            " is not in the array config (configured telescopes: " + configured + ")";
        throw nb::value_error(message.c_str());
      }
    }
    std::vector<eventio_output::McPeSum> sums(c.telescopes.size());
    for (std::size_t i = 0; i < c.telescopes.size(); ++i) {
      for (std::size_t j = 0; j < ids.size(); ++j) {
        if (ids[j] == c.telescopes[i].telescope) {
          sums[i] = eventio_output::McPeSum{npe[j], photons[j], qe[j]};
        }
      }
    }
    eventio_output::write_mc_event(out_, event_id, shower, sums, shower_block, pe_sum,
                                   photoelectrons_of(top, c));
  }

  // One array event: its MC truth (when given) and, only when a telescope triggered, its array
  // event (as sim_telarray). The photo-electron sum is written with the array event.
  void write_event(std::uint32_t event_id, nb::handle config, nb::handle summaries,
                   nb::handle readouts, nb::handle mc, bool shower_block) {
    const ArrayTriggerConfig c = array_trigger_config(config);
    const std::vector<TelescopeSummary> s = summaries_of(summaries);
    const bool triggered = eventio_output::any_triggered(s);
    const ArrayDecision decision = decide(c, s);
    const std::vector<eventio_output::TelescopeReadout> r = readouts_of(readouts);
    if (!mc.is_none()) {
      write_mc(event_id, mc, c, shower_block, triggered);
    }
    if (triggered) {
      eventio_output::write_array_event(out_, event_id, c, decision, s, r);
    }
  }

  // MC run header (after write_run): the number of simulated showers and their energy range (TeV).
  void write_mc_run_header(std::int32_t n_showers, double e_min_tev, double e_max_tev,
                           std::int32_t n_use) {
    eventio_output::write_mc_run_header(out_, {n_showers, e_min_tev, e_max_tev, n_use});
  }

  // A raw top-level EventIO block (sync tag, header, body), written verbatim. Its type and ident
  // must be the given ones: this is how the blob records of the stream are written.
  void write_blob(std::uint32_t type, std::uint32_t ident, const nb::bytes &data) {
    const auto *p = reinterpret_cast<const std::uint8_t *>(data.c_str());
    const std::string what = "blob of type " + std::to_string(type) + " and id " +
                             std::to_string(ident) + " is not an EventIO block of that type";
    if (data.size() < 4 ||
        obdeect::stream::ByteReader{p, 4}.u32() != obdeect::stream::eventio_sync) {
      throw nb::value_error(what.c_str());
    }
    // The item header (type, ident, extended length) and the body length must match the data
    // exactly: a truncated or longer block would make the file corrupt.
    obdeect::stream::detail::ItemHeader h;
    try {
      h = obdeect::stream::detail::parse_item_header(p + 4, data.size() - 4);
    } catch (const std::runtime_error &e) {
      throw nb::value_error((std::string("invalid EventIO block: ") + e.what()).c_str());
    }
    if (h.type != type || h.ident != ident) {
      throw nb::value_error(what.c_str());
    }
    if (4 + h.size + h.length != data.size()) {
      throw nb::value_error(("EventIO block length " + std::to_string(h.length) +
                             " does not match the " + std::to_string(data.size() - 4 - h.size) +
                             " body bytes given")
                                .c_str());
    }
    out_.write(reinterpret_cast<const char *>(p), static_cast<std::streamsize>(data.size()));
    if (!out_) {
      throw nb::value_error("EventIO write failed");
    }
  }

  void close() { out_.close(); }

private:
  std::ofstream out_;
};

// EventIO reader (eventio_input.hpp) as nested dictionaries. Fields keep the names of the file's
// objects in snake case (docs/camera/output.md); arrays are NumPy arrays, and an object that is
// absent from the file is None. The reader's errors are RuntimeError.
namespace eventio_read {

namespace ei = obdeect::camera::eventio_input;

template <class T> nb::object vector_array(std::vector<T> &&values) {
  const std::size_t n = values.size();
  return numpy_array(std::move(values), {n});
}

template <class T>
nb::object matrix_array(std::vector<T> &&values, std::size_t rows, std::size_t cols) {
  return numpy_array(std::move(values), {rows, cols});
}

nb::dict run_dict(const ei::RunHeader &r) {
  nb::dict d;
  d["run"] = nb::cast(r.run);
  d["time"] = nb::cast(r.time);
  d["run_type"] = nb::cast(r.run_type);
  d["tracking_mode"] = nb::cast(r.tracking_mode);
  d["reverse_flag"] = nb::cast(r.reverse_flag);
  d["direction_azimuth"] = nb::cast(r.direction_az);
  d["direction_altitude"] = nb::cast(r.direction_alt);
  d["fov_offset"] = nb::make_tuple(r.fov_offset_x, r.fov_offset_y);
  d["convergence_depth"] = nb::cast(r.convergence_depth);
  d["convergence_reference"] = nb::make_tuple(r.convergence_x, r.convergence_y);
  std::vector<std::uint32_t> ids = r.telescopes;
  std::vector<float> positions;
  for (const auto &p : r.positions) {
    positions.insert(positions.end(), p.begin(), p.end());
  }
  const std::size_t n = ids.size();
  d["telescope_ids"] = vector_array(std::move(ids));
  d["telescope_positions"] = matrix_array(std::move(positions), n, 3);
  d["min_telescope_trigger_count"] = nb::cast(r.min_trigger_count);
  d["duration"] = nb::cast(r.duration);
  d["target"] = nb::cast(r.target);
  d["observer"] = nb::cast(r.observer);
  return d;
}

nb::dict camera_dict(ei::CameraSettings c) {
  nb::dict d;
  d["n_pixels"] = nb::cast(c.n_pixels);
  d["focal_length"] = nb::cast(c.focal_length);
  d["effective_focal_length"] = nb::cast(c.effective_focal_length);
  d["pixel_x"] = vector_array(std::move(c.pixel_x));
  d["pixel_y"] = vector_array(std::move(c.pixel_y));
  d["pixel_size"] = vector_array(std::move(c.pixel_size));
  d["pixel_area"] = vector_array(std::move(c.pixel_area));
  d["pixel_shape"] = vector_array(std::move(c.pixel_shape));
  d["n_mirrors"] = nb::cast(c.n_mirrors);
  d["mirror_area"] = nb::cast(c.mirror_area);
  d["camera_rotation"] = nb::cast(c.camera_rotation);
  d["curved_surface"] = nb::cast(c.curved_surface);
  d["pixels_parallel"] = nb::cast(c.pixels_parallel);
  d["pixel_z"] = vector_array(std::move(c.pixel_z));
  d["pixel_nx"] = vector_array(std::move(c.pixel_nx));
  d["pixel_ny"] = vector_array(std::move(c.pixel_ny));
  return d;
}

nb::dict organisation_dict(ei::CameraOrganisation c) {
  nb::dict d;
  const auto n = static_cast<std::size_t>(c.n_pixels);
  const auto gains = static_cast<std::size_t>(c.n_gains);
  d["n_pixels"] = nb::cast(c.n_pixels);
  d["n_drawers"] = nb::cast(c.n_drawers);
  d["n_gains"] = nb::cast(c.n_gains);
  d["module"] = vector_array(std::move(c.module));
  d["card"] = matrix_array(std::move(c.card), n, gains);
  d["chip"] = matrix_array(std::move(c.chip), n, gains);
  d["channel"] = matrix_array(std::move(c.channel), n, gains);
  d["n_sectors"] = nb::cast(c.n_sectors);
  nb::list sectors;
  for (auto &ids : c.sectors) {
    sectors.append(vector_array(std::move(ids)));
  }
  d["sectors"] = sectors;
  d["sector_type"] = vector_array(std::move(c.sector_type));
  d["sector_threshold"] = vector_array(std::move(c.sector_threshold));
  d["sector_pixel_threshold"] = vector_array(std::move(c.sector_pixel_threshold));
  return d;
}

nb::dict pixel_settings_dict(ei::PixelSettings p) {
  nb::dict d;
  d["setup_id"] = nb::cast(p.setup_id);
  d["trigger_mode"] = nb::cast(p.trigger_mode);
  d["min_pixel_multiplicity"] = nb::cast(p.min_pixel_multiplicity);
  d["hv_dac"] = vector_array(std::move(p.hv_dac));
  d["threshold_dac"] = vector_array(std::move(p.threshold_dac));
  d["adc_start"] = vector_array(std::move(p.adc_start));
  d["adc_count"] = vector_array(std::move(p.adc_count));
  d["time_slice"] = nb::cast(p.time_slice);
  d["sum_bins"] = nb::cast(p.sum_bins);
  d["ref_step"] = nb::cast(p.ref_step);
  d["ref_shapes"] = nb::cast(p.ref_shapes);
  d["ref_shape_length"] = nb::cast(p.ref_shape_length);
  d["ref_shape"] = matrix_array(std::move(p.ref_shape), static_cast<std::size_t>(p.ref_shapes),
                                static_cast<std::size_t>(p.ref_shape_length));
  d["sum_offset"] = nb::cast(p.sum_offset);
  return d;
}

nb::dict disabled_dict(ei::DisabledPixels x) {
  nb::dict d;
  d["trigger_disabled"] = vector_array(std::move(x.trigger_disabled));
  d["hv_disabled"] = vector_array(std::move(x.hv_disabled));
  return d;
}

nb::dict monitoring_dict(ei::CameraMonitoring m) {
  nb::dict d;
  d["n_ped_slices"] = nb::cast(m.n_ped_slices);
  d["pedestal"] = matrix_array(std::move(m.pedestal), static_cast<std::size_t>(m.n_gains),
                               static_cast<std::size_t>(m.n_pixels));
  d["noise"] = matrix_array(std::move(m.noise), static_cast<std::size_t>(m.n_gains),
                            static_cast<std::size_t>(m.n_pixels));
  return d;
}

nb::dict laser_calibration_dict(ei::LaserCalibration c) {
  nb::dict d;
  const auto gains = static_cast<std::size_t>(c.n_gains);
  const auto pixels = static_cast<std::size_t>(c.n_pixels);
  d["lascal_id"] = nb::cast(c.lascal_id);
  d["calib"] = matrix_array(std::move(c.calib), gains, pixels);
  d["max_int_frac"] = vector_array(std::move(c.max_int_frac));
  d["max_pixtm_frac"] = vector_array(std::move(c.max_pixtm_frac));
  d["tm_calib"] = matrix_array(std::move(c.tm_calib), gains, pixels);
  d["flat_fielding"] = matrix_array(std::move(c.flat_fielding), gains, pixels);
  return d;
}

nb::dict software_dict(const ei::SoftwareSettings &s) {
  nb::dict d;
  d["dynamic_trigger_mode"] = nb::cast(s.dynamic_trigger_mode);
  d["dynamic_trigger_threshold"] = nb::cast(s.dynamic_trigger_threshold);
  d["dynamic_hv_mode"] = nb::cast(s.dynamic_hv_mode);
  d["dynamic_hv_threshold"] = nb::cast(s.dynamic_hv_threshold);
  d["data_red_mode"] = nb::cast(s.data_reduction_mode);
  d["zero_sup_mode"] = nb::cast(s.zero_suppression_mode);
  d["unbiased_scale"] = nb::cast(s.unbiased_scale);
  d["dynamic_pedestal_mode"] = nb::cast(s.dynamic_pedestal_mode);
  d["dynamic_pedestal_events"] = nb::cast(s.dynamic_pedestal_events);
  d["dynamic_pedestal_period"] = nb::cast(s.dynamic_pedestal_period);
  d["current_monitoring_period"] = nb::cast(s.current_monitoring_period);
  d["current_report_period"] = nb::cast(s.current_report_period);
  d["hv_monitoring_period"] = nb::cast(s.hv_monitoring_period);
  d["hv_report_period"] = nb::cast(s.hv_report_period);
  return d;
}

nb::dict drive_dict(const ei::DriveSettings &t) {
  nb::dict d;
  d["drive_type_az"] = nb::cast(t.drive_type_az);
  d["drive_type_alt"] = nb::cast(t.drive_type_alt);
  d["zeropoint_az"] = nb::cast(t.zeropoint_az);
  d["zeropoint_alt"] = nb::cast(t.zeropoint_alt);
  d["sign_az"] = nb::cast(t.sign_az);
  d["sign_alt"] = nb::cast(t.sign_alt);
  d["resolution_az"] = nb::cast(t.resolution_az);
  d["resolution_alt"] = nb::cast(t.resolution_alt);
  d["range_low_az"] = nb::cast(t.range_low_az);
  d["range_low_alt"] = nb::cast(t.range_low_alt);
  d["range_high_az"] = nb::cast(t.range_high_az);
  d["range_high_alt"] = nb::cast(t.range_high_alt);
  d["park_pos_az"] = nb::cast(t.park_pos_az);
  d["park_pos_alt"] = nb::cast(t.park_pos_alt);
  return d;
}

nb::dict pointing_dict(const ei::PointingCorrection &p) {
  nb::dict d;
  d["function_type"] = nb::cast(p.function_type);
  d["n_parameters"] = nb::cast(p.n_parameters);
  return d;
}

nb::dict central_dict(ei::CentralEvent c) {
  nb::dict d;
  d["cpu_seconds"] = nb::cast(c.cpu_seconds);
  d["cpu_nanoseconds"] = nb::cast(c.cpu_nanoseconds);
  d["gps_seconds"] = nb::cast(c.gps_seconds);
  d["gps_nanoseconds"] = nb::cast(c.gps_nanoseconds);
  d["trigger_pattern"] = nb::cast(c.trigger_pattern);
  d["data_pattern"] = nb::cast(c.data_pattern);
  d["triggered_telescopes"] = vector_array(std::move(c.triggered_telescopes));
  d["trigger_times"] = vector_array(std::move(c.trigger_times));
  d["telescopes_with_data"] = vector_array(std::move(c.telescopes_with_data));
  d["teltrg_type_mask"] = vector_array(std::move(c.teltrg_type_mask));
  nb::list type_times;
  for (const auto &tt : c.type_trigger_times) {
    nb::dict times;
    for (const auto &[bit, t] : tt) {
      times[nb::cast(bit)] = nb::cast(t);
    }
    type_times.append(times);
  }
  d["teltrg_time_by_type"] = type_times;
  d["azimuth"] = nb::cast(c.azimuth);
  d["altitude"] = nb::cast(c.altitude);
  d["wavefront_speed"] = nb::cast(c.wavefront_speed);
  return d;
}

nb::dict header_dict(ei::TelescopeHeader h) {
  nb::dict d;
  d["local_count"] = nb::cast(h.local_count);
  d["global_count"] = nb::cast(h.global_count);
  d["cpu_seconds"] = nb::cast(h.cpu_seconds);
  d["cpu_nanoseconds"] = nb::cast(h.cpu_nanoseconds);
  d["gps_seconds"] = nb::cast(h.gps_seconds);
  d["gps_nanoseconds"] = nb::cast(h.gps_nanoseconds);
  d["trigger_source"] = nb::cast(h.trigger_source);
  d["trigger_sectors"] = vector_array(std::move(h.trigger_sectors));
  d["trigger_sector_times"] = vector_array(std::move(h.trigger_sector_times));
  d["physical_addresses"] = vector_array(std::move(h.physical_addresses));
  d["readout_time"] = nb::cast(h.readout_time);
  d["relative_trigger_time"] = nb::cast(h.relative_trigger_time);
  d["start_readout"] = nb::cast(h.start_readout);
  return d;
}

nb::dict sums_dict(ei::AdcSums s) {
  nb::dict d;
  d["n_gains"] = nb::cast(s.n_gains);
  d["n_pixels"] = nb::cast(s.n_pixels);
  d["sums"] = matrix_array(std::move(s.sums), s.n_gains, s.n_pixels);
  return d;
}

nb::dict samples_dict(ei::AdcSamples a) {
  nb::dict d;
  d["n_gains"] = nb::cast(a.n_gains);
  d["n_pixels"] = nb::cast(a.n_pixels);
  d["n_samples"] = nb::cast(a.n_samples);
  d["samples"] = numpy_array(std::move(a.samples), {a.n_gains, a.n_pixels, a.n_samples});
  return d;
}

// Photo-electron list of a telescope: the listed pixels and counts, and the dense per-pixel counts
// (n_pixels), the photo-electron times and pixels (one entry per photo-electron, pixel order).
nb::dict photoelectron_dict(ei::PhotoElectronList p) {
  nb::dict d;
  d["array"] = nb::cast(p.array);
  d["telescope"] = nb::cast(p.telescope);
  d["npe"] = nb::cast(p.npe);
  d["n_pixels"] = nb::cast(p.n_pixels);
  d["flags"] = nb::cast(p.flags);
  std::vector<std::uint32_t> dense(p.n_pixels, 0U);
  std::vector<std::int32_t> pe_pixel;
  for (std::size_t i = 0; i < p.pixels.size(); ++i) {
    dense[p.pixels[i]] = p.counts[i];
    pe_pixel.insert(pe_pixel.end(), p.counts[i], static_cast<std::int32_t>(p.pixels[i]));
  }
  d["pixel_ids"] = vector_array(std::move(p.pixels));
  d["pixel_pe_count"] = vector_array(std::move(p.counts));
  d["pe_count"] = vector_array(std::move(dense));
  d["pe_pixel"] = vector_array(std::move(pe_pixel));
  d["pe_time"] = vector_array(std::move(p.times));
  if (p.amplitudes.empty()) {
    d["pe_amplitude"] = nb::none();
  } else {
    d["pe_amplitude"] = vector_array(std::move(p.amplitudes));
  }
  if ((p.flags & 4U) != 0) {
    std::vector<std::uint32_t> photons(p.n_pixels, 0U);
    for (std::size_t i = 0; i < p.photon_pixels.size(); ++i) {
      photons[p.photon_pixels[i]] = p.photon_counts[i];
    }
    d["photon_count"] = vector_array(std::move(photons));
  } else {
    d["photon_count"] = nb::none();
  }
  return d;
}

nb::dict pe_sum_dict(ei::PhotoElectronSum s) {
  nb::dict d;
  d["shower_num"] = nb::cast(s.shower_num);
  d["num_pe"] = vector_array(std::move(s.num_pe));
  d["num_pixels"] = vector_array(std::move(s.num_pixels));
  nb::list ids;
  nb::list pes;
  for (const auto &tel : s.pixel_pe) {
    std::vector<std::uint32_t> pixel;
    std::vector<std::int32_t> pe;
    for (const ei::PixelCount &c : tel) {
      pixel.push_back(c.pixel);
      pe.push_back(c.pe);
    }
    ids.append(vector_array(std::move(pixel)));
    pes.append(vector_array(std::move(pe)));
  }
  d["pixel_ids"] = ids;
  d["pixel_pe"] = pes;
  d["photons"] = vector_array(std::move(s.photons));
  d["photons_atm"] = vector_array(std::move(s.photons_atm));
  d["photons_atm_3_6"] = vector_array(std::move(s.photons_atm_3_6));
  d["photons_atm_qe"] = vector_array(std::move(s.photons_atm_qe));
  d["photons_atm_400"] = vector_array(std::move(s.photons_atm_400));
  return d;
}

nb::dict mc_dict(ei::McEvent m) {
  nb::dict d;
  nb::dict telescopes;
  for (ei::PhotoElectronList &p : m.photoelectrons) {
    const std::uint32_t id = p.telescope;
    telescopes[nb::cast(id)] = photoelectron_dict(std::move(p));
  }
  d["photoelectrons"] = telescopes;
  d["pe_sum"] = m.pe_sum ? nb::object(pe_sum_dict(std::move(*m.pe_sum))) : nb::none();
  return d;
}

nb::dict event_dict(ei::ArrayEvent e) {
  nb::dict d;
  d["event_id"] = nb::cast(e.event_id);
  d["mc"] = e.mc ? nb::object(mc_dict(std::move(*e.mc))) : nb::none();
  d["central"] = e.central ? nb::object(central_dict(std::move(*e.central))) : nb::none();
  nb::dict telescopes;
  for (ei::TelescopeEvent &t : e.telescopes) {
    nb::dict td;
    td["header"] = t.header ? nb::object(header_dict(*t.header)) : nb::none();
    td["adc_sums"] = t.adc_sums ? nb::object(sums_dict(std::move(*t.adc_sums))) : nb::none();
    td["adc_samples"] =
        t.adc_samples ? nb::object(samples_dict(std::move(*t.adc_samples))) : nb::none();
    telescopes[nb::cast(t.telescope)] = td;
  }
  d["telescopes"] = telescopes;
  nb::dict tracking;
  for (const ei::TrackingPosition &t : e.tracking) {
    nb::dict td;
    td["azimuth"] = nb::cast(t.azimuth);
    td["altitude"] = nb::cast(t.altitude);
    tracking[nb::cast(t.telescope)] = td;
  }
  d["tracking"] = tracking;
  return d;
}

// Name of a calibration type (hessio extract_hess.c): 0 dark, 1 pedestal, 2 LED, 2 + n flat-field
// laser or LED source n.
std::string calibration_name(std::uint32_t type) {
  if (type == 0) {
    return "dark";
  }
  if (type == 1) {
    return "pedestal";
  }
  if (type == 2) {
    return "led";
  }
  return "flatfield_laser_" + std::to_string(type - 2);
}

nb::dict file_dict(ei::InstrumentFile f) {
  nb::dict out;
  out["run"] = f.run ? nb::object(run_dict(*f.run)) : nb::none();
  nb::dict telescopes;
  for (auto &[id, t] : f.telescopes) {
    nb::dict td;
    td["camera"] = t.camera ? nb::object(camera_dict(std::move(*t.camera))) : nb::none();
    td["organisation"] =
        t.organisation ? nb::object(organisation_dict(std::move(*t.organisation))) : nb::none();
    td["pixel_settings"] = t.pixel_settings
                               ? nb::object(pixel_settings_dict(std::move(*t.pixel_settings)))
                               : nb::none();
    td["disabled_pixels"] =
        t.disabled_pixels ? nb::object(disabled_dict(std::move(*t.disabled_pixels))) : nb::none();
    td["software_settings"] =
        t.software_settings ? nb::object(software_dict(*t.software_settings)) : nb::none();
    td["drive_settings"] =
        t.drive_settings ? nb::object(drive_dict(*t.drive_settings)) : nb::none();
    td["pointing_correction"] =
        t.pointing_correction ? nb::object(pointing_dict(*t.pointing_correction)) : nb::none();
    td["monitoring"] =
        t.monitoring ? nb::object(monitoring_dict(std::move(*t.monitoring))) : nb::none();
    td["laser_calibration"] =
        t.laser_calibration ? nb::object(laser_calibration_dict(std::move(*t.laser_calibration)))
                            : nb::none();
    telescopes[nb::cast(id)] = td;
  }
  out["telescopes"] = telescopes;
  nb::list events;
  for (ei::ArrayEvent &e : f.events) {
    events.append(event_dict(std::move(e)));
  }
  out["events"] = events;
  nb::list calibration;
  for (ei::CalibrationEvent &c : f.calibration_events) {
    nb::dict d = event_dict(std::move(c.event));
    d["calibration_type"] = nb::cast(c.calibration_type);
    d["calibration_name"] = nb::cast(calibration_name(c.calibration_type));
    calibration.append(d);
  }
  out["calibration_events"] = calibration;
  nb::dict mc_orphans;
  for (auto &[id, m] : f.mc_without_event) {
    mc_orphans[nb::cast(id)] = mc_dict(std::move(m));
  }
  out["mc_without_event"] = mc_orphans;
  nb::dict skipped;
  for (const auto &[type, count] : f.skipped) {
    skipped[nb::cast(type)] = nb::cast(count);
  }
  out["skipped"] = skipped;
  nb::dict unsupported;
  for (const auto &[key, count] : f.unsupported) {
    unsupported[nb::make_tuple(key.first, key.second)] = nb::cast(count);
  }
  out["unsupported"] = unsupported;
  return out;
}

nb::dict read_file(const std::string &path, bool skip_unsupported) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw nb::value_error(("cannot open EventIO file '" + path + "' for reading").c_str());
  }
  ei::ReadOptions options;
  options.skip_unsupported = skip_unsupported;
  return file_dict(ei::read_instrument(in, options));
}

} // namespace eventio_read

nb::dict decide_array_py(nb::handle config, nb::handle summaries) {
  const ArrayTriggerConfig c = array_trigger_config(config);
  const ArrayDecision d = decide(c, summaries_of(summaries));
  nb::list telescopes;
  nb::list readout;
  nb::list coincidence;
  nb::list central_time;
  for (std::size_t i = 0; i < c.telescopes.size(); ++i) {
    telescopes.append(nb::int_(c.telescopes[i].telescope));
    readout.append(nb::bool_(d.readout[i] != 0));
    coincidence.append(nb::bool_(d.in_coincidence[i] != 0));
    central_time.append(nb::float_(d.central_time[i]));
  }
  nb::list missing;
  for (const std::uint32_t id : d.missing) {
    missing.append(nb::int_(id));
  }
  nb::dict out;
  out["accepted"] = nb::bool_(d.accepted);
  out["telescopes"] = telescopes;
  out["readout"] = readout;
  out["in_coincidence"] = coincidence;
  out["central_time"] = central_time;
  out["missing"] = missing;
  return out;
}

} // namespace

NB_MODULE(_core, mod) {
  mod.doc() = "Native core of obdeect camera";
  mod.def(
      "nsb_autoscale",
      [](nb::handle model, double zenith_rad) {
        return nsb_autoscale(to_model(model), zenith_rad);
      },
      nb::arg("model"), nb::arg("zenith"),
      "Zenith NSB auto-scale of a checked model for a zenith angle (rad); 1 when the "
      "model has no nsb_autoscale_airmass.");
  mod.def("core_version", [] {
    return std::make_tuple(obdeect::stream::version_major, obdeect::stream::version_minor,
                           obdeect::stream::version_patch);
  });
  mod.def(
      "check_model",
      [](const std::string &text) { obdeect::camera::json_model::parse_checked(text, "model"); },
      nb::arg("text"),
      "Check the structure of a model given as JSON text (schema, required and unknown keys); "
      "raises ValueError.");
  mod.def(
      "validate_model",
      [](nb::handle model) {
        const CameraModel m = to_model(model);
        return m.pixels.size();
      },
      "Convert a checked model dictionary and validate it natively; returns the pixel count.");

  mod.def(
      "spe_mean",
      [](nb::handle curve) {
        const Section pdf(curve, "spe.amplitude_pdf");
        return SpeSampler(Curve{pdf.reals("x"), pdf.reals("y")}).mean();
      },
      nb::arg("curve"), "Return the mean amplitude of the SPE sampler.");

  nb::class_<PyCompiledCamera>(mod, "CompiledCamera",
                               "Immutable compiled camera model, shared by all telescope tasks.")
      .def(
          nb::init<nb::dict, std::optional<std::uint64_t>, std::optional<std::uint32_t>,
                   std::optional<std::uint32_t>, bool, double, std::optional<nb::dict>>(),
          nb::arg("model"), nb::arg("seed") = nb::none(), nb::arg("run") = nb::none(),
          nb::arg("telescope") = nb::none(), nb::arg("nominal") = false, nb::arg("nsb_scale") = 1.0,
          nb::arg("envelopes") = nb::none(),
          "Compile a checked model dictionary. With seed, run and telescope, the model is realized "
          "with realize_run; without them, only a model without active run-level variations can "
          "be compiled, unless nominal is True. nsb_scale multiplies the nominal NSB rates. "
          "envelopes: efficiency bounds {factor: (wavelength_nm, bound)} of qe and camera_filter.")
      .def_prop_ro("realized", [](const PyCompiledCamera &c) { return c.realized(); })
      .def_prop_ro("nsb_scale", [](const PyCompiledCamera &c) { return c.nsb_scale(); })
      .def_prop_ro("run", [](const PyCompiledCamera &c) { return c.run(); })
      .def_prop_ro("telescope", [](const PyCompiledCamera &c) { return c.telescope(); })
      .def_prop_ro("name", [](const PyCompiledCamera &c) { return c.camera().model().name; })
      .def_prop_ro("pixels",
                   [](const PyCompiledCamera &c) { return c.camera().model().pixels.size(); })
      .def_prop_ro(
          "gains",
          [](const PyCompiledCamera &c) { return c.camera().model().electronics.gains.size(); })
      .def_prop_ro(
          "n_samples",
          [](const PyCompiledCamera &c) { return c.camera().model().electronics.n_samples; })
      .def_prop_ro("trigger_groups", [](const PyCompiledCamera &c) {
        return c.camera().model().trigger.groups.size();
      });
  mod.def("simulate_telescope", &simulate_telescope, nb::arg("camera"), nb::arg("photons"),
          nb::arg("seed"), nb::arg("event"), nb::arg("telescope"), nb::arg("reuse") = 0,
          nb::arg("first_index") = 0, nb::arg("include_nsb") = false, nb::arg("readout") = true,
          nb::arg("forced_readout_time") = nb::none(), nb::arg("calibration") = false,
          nb::arg("chunk_rows") = obdeect::stream::max_chunk_rows,
          nb::arg("allow_weighted") = false, nb::arg("photons_fiducial") = nb::none(),
          "Simulate one telescope event: detection, electronics, local trigger and (optionally) "
          "readout. Photons are camera-frame columns; the call splits them into chunks of "
          "chunk_rows rows with contiguous photon identities. photons_fiducial (finite, >= 0; "
          "None: the photons entering the camera) is the count the skip cut uses. The GIL is "
          "released while the native code runs.");
  mod.def("decide_array", &decide_array_py, nb::arg("config"), nb::arg("summaries"),
          "Array trigger decision from the compact per-telescope summaries.");

  nb::class_<PyEventioWriter>(mod, "EventioWriter",
                              "EventIO file writer (hessio layout, see docs/camera/output.md).")
      .def(nb::init<std::string>(), nb::arg("path"))
      .def("write_run", &PyEventioWriter::write_run, nb::arg("run"), nb::arg("time"),
           nb::arg("target"), nb::arg("observer"), nb::arg("config"),
           "Run header (2000) from the array config (telescope positions and pointing).")
      .def("write_history", &PyEventioWriter::write_history, nb::arg("global_values"),
           nb::arg("telescope_values"),
           "Simulation history (HistoryMeta, sim_telarray style): global string values and a dict "
           "of telescope id -> string values.")
      .def("write_telescope", &PyEventioWriter::write_telescope, nb::arg("model"),
           nb::arg("telescope"), nb::arg("focal_length") = nb::none(),
           "Camera and telescope description blocks of one telescope from its camera model. "
           "The focal lengths come from the model's optics section; focal_length (m) is needed "
           "without it and must agree with it.")
      .def("write_event", &PyEventioWriter::write_event, nb::arg("event_id"), nb::arg("config"),
           nb::arg("summaries"), nb::arg("readouts"), nb::arg("mc") = nb::none(),
           nb::arg("shower_block") = true,
           "One array event: the MC truth (mc, or None) of the event, then, when a telescope "
           "triggered, the decision of decide_array, the central event and the telescope events "
           "of the read-out telescopes. shower_block: write the MC shower block (once per shower).")
      .def("write_mc_run_header", &PyEventioWriter::write_mc_run_header, nb::arg("n_showers"),
           nb::arg("e_min_tev"), nb::arg("e_max_tev"), nb::arg("n_use") = 1,
           "MC run header: the number of simulated showers, their energy range (TeV) and the "
           "reuse factor (array reuses of each shower).")
      .def("write_blob", &PyEventioWriter::write_blob, nb::arg("eventio_type"),
           nb::arg("eventio_id"), nb::arg("data"),
           "A raw EventIO block (sync tag, header and body) of the given type and id, verbatim.")
      .def("close", &PyEventioWriter::close);
  mod.def("read_eventio", &eventio_read::read_file, nb::arg("path"),
          nb::arg("skip_unsupported") = false,
          "Read an EventIO instrument file with the native reader (see eventio.read).");
}
