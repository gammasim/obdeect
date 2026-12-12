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
#include "obdeect/camera/realize.hpp"
#include "obdeect/camera/telescope.hpp"
#include "obdeect/stream/photons.hpp"
#include "obdeect/stream/version.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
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

[[noreturn]] void bad(const std::string &where, const std::string &what) {
  throw std::invalid_argument(where + ": " + what);
}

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
      const std::int64_t v = to_integer(item, w);
      if (v < 0 || static_cast<std::uint64_t>(v) >
                       static_cast<std::uint64_t>(std::numeric_limits<Int>::max()))
        bad(w, "integer out of range");
      out.push_back(static_cast<Int>(v));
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

  // An integer element of a list (used for nested lists).
  static std::int64_t as_integer(nb::handle v, const std::string &w) { return to_integer(v, w); }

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

PixelShape pixel_shape(const std::string &name, const std::string &where) {
  if (name == "circle")
    return PixelShape::circle;
  if (name == "hexagon")
    return PixelShape::hexagon;
  if (name == "square")
    return PixelShape::square;
  bad(where, "unknown pixel shape '" + name + "'");
}

FilterAngle filter_angle(const std::string &name, const std::string &where) {
  if (name == "pixel_normal")
    return FilterAngle::pixel_normal;
  if (name == "camera_axis")
    return FilterAngle::camera_axis;
  bad(where, "unknown filter angle '" + name + "' (expected pixel_normal or camera_axis)");
}

TriggerKind trigger_kind(const std::string &name, const std::string &where) {
  if (name == "analog_sum")
    return TriggerKind::analog_sum;
  if (name == "majority")
    return TriggerKind::majority;
  if (name == "digital_sum")
    return TriggerKind::digital_sum;
  bad(where, "unknown trigger kind '" + name + "'");
}

} // namespace

namespace {

bool flag_of(const Section &s, const char *key) {
  const nb::object v = s.get(key);
  if (!nb::isinstance<nb::bool_>(v)) {
    bad(s.where(key), "expected true or false");
  }
  return nb::cast<bool>(v);
}

// Trigger ids of the model, as the trigger struct stores them: the pixel index of an id.
std::uint32_t index_of(const std::map<std::uint64_t, std::uint32_t> &index, std::int64_t id,
                       const std::string &where) {
  if (id < 0 || !index.contains(static_cast<std::uint64_t>(id)))
    bad(where, "unknown pixel id " + std::to_string(id));
  return index.at(static_cast<std::uint64_t>(id));
}

// Digital-sum zero clipping, the model enum: none, after_shaping or after_presummation.
std::int64_t zero_clipping(const std::string &name, const std::string &where) {
  if (name == "none")
    return 0;
  if (name == "after_shaping")
    return 1;
  if (name == "after_presummation")
    return -1;
  bad(where, "unknown zero clipping '" + name + "'");
}

// Gain channels, high gain first (the names are checked by obdeect.camera.model.check).
std::vector<GainChannel> gain_channels_of(const Section &signal_chain) {
  std::vector<GainChannel> gains;
  std::size_t g = 0;
  for (nb::handle item : signal_chain.list("gain_channels")) {
    const Section gs(item, signal_chain.where("gain_channels") + "[" + std::to_string(g++) + "]");
    GainChannel gain{gs.curve("pulse_shape"), gs.real("amplitude"), gs.real("pedestal"),
                     gs.real("noise"), gs.real("saturation")};
    // Optional intensity-dependent templates (docs/camera/model.md); absent = linear response.
    if (gs.has_value("intensity_templates")) {
      std::size_t t = 0;
      for (nb::handle entry : gs.list("intensity_templates")) {
        const Section ts(entry, gs.where("intensity_templates") + "[" + std::to_string(t++) + "]");
        gain.intensity_templates.push_back(
            IntensityTemplate{ts.real("intensity"), ts.curve("pulse_shape")});
      }
    }
    gains.push_back(std::move(gain));
  }
  return gains;
}

// Per-gain variation list (one value per gain channel, 0 when the key is absent).
std::vector<double> gain_values(const Section &signal_chain, const char *key) {
  std::vector<double> values;
  std::size_t g = 0;
  for (nb::handle item : signal_chain.list("gain_channels")) {
    const Section gs(item, signal_chain.where("gain_channels") + "[" + std::to_string(g++) + "]");
    values.push_back(gs.has_value(key) ? gs.real(key) : 0.0);
  }
  return values;
}

bool any_gain_has(const Section &signal_chain, const char *key) {
  for (nb::handle item : signal_chain.list("gain_channels")) {
    const Section gs(item, signal_chain.where("gain_channels"));
    if (gs.has_value(key))
      return true;
  }
  return false;
}

// Optional real of a section (absent or null = the default of the C++ struct).
double real_or(const Section &s, const char *key, double fallback) {
  return s.has_value(key) ? s.real(key) : fallback;
}

// Trigger groups of the model: pixel ids are converted to pixel indices here.
void trigger_groups(const Section &tr, const std::map<std::uint64_t, std::uint32_t> &index,
                    Trigger &t) {
  std::size_t k = 0;
  for (nb::handle item : tr.list("groups")) {
    const Section gs(item, tr.where("groups") + "[" + std::to_string(k++) + "]");
    TriggerGroup group;
    for (const std::int64_t id : gs.signed_integers("pixels"))
      group.pixels.push_back(index_of(index, id, gs.where("pixels")));
    group.required = gs.integers<std::uint8_t>("required");
    const std::int64_t mult = gs.integer("multiplicity");
    if (mult < 0 || mult > UINT32_MAX)
      bad(gs.where("multiplicity"), "out of range");
    group.multiplicity = static_cast<std::uint32_t>(mult);
    // Digital sum and majority pre-summation (optional): one list of pixel ids per member.
    if (gs.has_value("presum_from")) {
      const std::string w = gs.where("presum_from");
      for (nb::handle member : gs.list("presum_from")) {
        if (!nb::isinstance<nb::list>(member))
          bad(w, "expected a list per member");
        std::vector<std::uint32_t> from;
        for (nb::handle px : nb::borrow<nb::list>(member))
          from.push_back(index_of(index, Section::as_integer(px, w), w));
        group.presum_from.push_back(std::move(from));
      }
    }
    t.groups.push_back(std::move(group));
  }
}

// The trigger of the model: the fields of the selected trigger kind, the common skip cuts and
// the sector output (majority). Unused blocks keep the defaults of the trigger struct.
void trigger_of(const Section &tr, const std::map<std::uint64_t, std::uint32_t> &index,
                Trigger &t) {
  t.kind = trigger_kind(tr.text("algorithm"), tr.where("algorithm"));
  trigger_groups(tr, index, t);
  t.delay = -tr.real("delay_compensation");
  t.time_step = tr.real("time_step");
  if (tr.has_value("pixel_signal")) {
    const Section ps = tr.section("pixel_signal");
    t.pulse_shape = ps.curve("pulse_shape");
    t.amplitude = ps.real("amplitude");
  }
  if (tr.has_value("analog_sum")) {
    const Section as = tr.section("analog_sum");
    t.threshold = as.real("threshold");
    t.clipping = as.real("clipping");
    t.asum_offset = as.real("offset");
  }
  if (tr.has_value("majority")) {
    const Section mj = tr.section("majority");
    t.threshold = mj.real("threshold");
    t.threshold_scale = mj.real("threshold_scaling");
    t.gate_length = mj.real("gate_length");
    t.gate_strict = flag_of(mj, "gate_strict");
    t.hysteresis = mj.real("hysteresis");
    t.time_over_threshold = mj.real("time_over_threshold");
    t.sigsum_over_threshold = mj.real("signal_integral_threshold");
    t.output_amplitude = mj.real("output_amplitude");
    t.output_rise_time = mj.real("rise_time");
    t.output_fall_time = mj.real("fall_time");
    t.multiplicity_offset = real_or(mj, "multiplicity_offset", -0.5);
  }
  if (tr.has_value("sector_output")) {
    const Section so = tr.section("sector_output");
    t.min_time = so.real("minimum_time");
    t.min_sigsum = so.real("minimum_signal_sum");
  }
  if (tr.has_value("digital_sum")) {
    const Section ds = tr.section("digital_sum");
    t.threshold = static_cast<double>(ds.integer("threshold"));
    t.clipping = static_cast<double>(ds.integer("clipping"));
    t.dsum_ignore_below = ds.integer("input_threshold");
    t.dsum_offset = ds.real("offset");
    t.dsum_pedsub = flag_of(ds, "pedestal_subtraction");
    t.dsum_pre_clipping = ds.integer("pre_clipping");
    t.dsum_shape = ds.signed_integers("shaping");
    t.dsum_shape_offset = ds.integer("shaping_centre");
    const Section pr = ds.section("prescale");
    t.dsum_prescale = {pr.integer("multiplier"), pr.integer("divisor")};
    t.dsum_presum_shift = ds.integer("presummation_shift");
    t.dsum_zero_clip = zero_clipping(ds.text("zero_clipping"), ds.where("zero_clipping"));
    // Null = no presummation limit (the core reads 0 as no limit).
    t.dsum_presum_max = ds.has_value("presummation_limit") ? ds.integer("presummation_limit") : 0;
  }
}

} // namespace

CameraModel to_model(nb::handle h) {
  const Section top(h, "model");
  const Section camera = top.section("camera");
  CameraModel m;
  m.name = top.text("name");

  // Pixels: the layout columns; the pixel ids are kept, and the trigger refers to them.
  const Section pixels = camera.section("pixels");
  m.pixel_shape = pixel_shape(pixels.text("shape"), pixels.where("shape"));
  m.pixel_size = pixels.real("size");
  m.pixel_rotation = pixels.real("rotation");
  const Section lay = pixels.section("layout");
  Pixels &p = m.pixels;
  p.x = lay.reals("x");
  p.y = lay.reals("y");
  p.z = lay.reals("z");
  p.nx = lay.reals("nx");
  p.ny = lay.reals("ny");
  p.nz = lay.reals("nz");
  p.id = lay.integers<std::uint32_t>("id");
  p.module = lay.integers<std::uint32_t>("module");
  p.enabled = lay.integers<std::uint8_t>("enabled");
  for (const std::uint8_t e : p.enabled)
    if (e > 1)
      bad(lay.where("enabled"), "expected 0 or 1");
  p.qe_scale = lay.reals("relative_qe");
  p.gain_scale = lay.reals("relative_gain");
  p.nsb_rate = lay.reals("nsb_rate");
  p.time_offset = lay.reals("time_offset");
  std::map<std::uint64_t, std::uint32_t> pixel_index;
  for (std::size_t i = 0; i < p.id.size(); ++i)
    pixel_index[p.id[i]] = static_cast<std::uint32_t>(i);
  if (pixels.has_value("light_guide"))
    m.detection.light_guide = pixels.curve("light_guide");

  // Entrance: the constant transmission and the camera window (a filter table or traced).
  const Section entrance = camera.section("entrance");
  if (entrance.has_value("transmission"))
    m.detection.camera_transmission = entrance.real("transmission");
  if (entrance.has_value("window")) {
    const Section w = entrance.section("window");
    if (w.text("type") == "filter") {
      const Section f = w.section("filter");
      m.detection.filter = Table2D{f.reals("u"), f.reals("v"), f.reals("values")};
      m.detection.filter_angle = filter_angle(f.text("angle"), f.where("angle"));
    }
  }

  // Photodetector: efficiency, collection, SiPM cells, SPE response and timing.
  const Section pd = camera.section("photodetector");
  m.detection.quantum_efficiency = pd.curve("detection_efficiency");
  m.detection.collection_efficiency = pd.real("collection_efficiency");
  if (pd.has_value("sipm")) {
    const std::int64_t cells = pd.section("sipm").integer("cell_count");
    if (cells < 0 || cells > 0xffffffffLL)
      bad(pd.where("sipm"), "cell_count must be a non-negative integer");
    m.detection.pixel_cells = static_cast<std::uint32_t>(cells);
  }
  const Section spe = pd.section("single_pe_response");
  m.spe.amplitude_pdf = spe.curve("amplitude_pdf");
  // Optional NSB amplitude distribution (absent = the NSB uses amplitude_pdf).
  if (spe.has_value("amplitude_pdf_nsb"))
    m.spe.amplitude_pdf_nsb = spe.curve("amplitude_pdf_nsb");
  const Section timing = pd.section("timing");
  m.spe.time_jitter = timing.real("photon_jitter");

  // Signal chain and digitiser.
  const Section chain = camera.section("signal_chain");
  Electronics &e = m.electronics;
  e.sampling_rate = camera.section("digitiser").real("sampling_rate");
  const Section readout = camera.section("readout").section("window");
  const std::int64_t n_samples = readout.integer("bins");
  if (n_samples <= 0 || n_samples > 1'000'000)
    bad(readout.where("bins"), "expected 1 to 10^6");
  e.n_samples = static_cast<std::uint32_t>(n_samples);
  e.readout_offset = readout.real("offset");
  e.gains = gain_channels_of(chain);
  e.fadc_ac_coupled = flag_of(chain, "coupling");
  e.photon_delay = real_or(chain, "photon_delay", 0.0);

  const Section run = top.section("run");
  e.analog_step = run.real("analog_step");
  e.trace_start = run.real("trace_start");
  e.trace_length = run.real("trace_length");
  e.trigger_path_offset = real_or(run, "trigger_path_offset", 0.0);

  // Trigger: the model fields of the selected kind (see trigger_of).
  const Section tr = camera.section("trigger");
  if (tr.has_value("pixel_signal"))
    e.disc_ac_coupled = flag_of(tr.section("pixel_signal"), "coupling");
  if (tr.has_value("current_limit")) {
    const Section cl = tr.section("current_limit");
    e.pixel_current.active = true;
    e.pixel_current.limit_ua = cl.real("limit");
    e.pixel_current.pm_gain = pd.section("gain").real("value");
    e.pixel_current.spe_norm = cl.real("spe_norm");
    e.pixel_current.elementary_charge_c = cl.real("elementary_charge_c");
  }
  // Zenith night-sky auto-scale (docs/camera/model.md); null = inactive.
  const Section night = top.section("conditions").section("night_sky");
  if (night.has_value("airmass_scaling")) {
    const Section am = night.section("airmass_scaling");
    e.nsb_autoscale_airmass = {am.real("airglow_fraction"), am.real("extinction_coefficient")};
  }
  trigger_of(tr, pixel_index, m.trigger);
  m.trigger.min_photons = real_or(run, "min_photons", 0.0);
  if (run.has_value("min_photoelectrons")) {
    const std::int64_t n = run.integer("min_photoelectrons");
    if (n < 0)
      bad(run.where("min_photoelectrons"), "expected an integer >= 0");
    m.trigger.min_photoelectrons = static_cast<std::uint64_t>(n);
  }

  // Channel variations: each sigma is read next to the value it varies (0 = inactive).
  Variations &v = m.variations;
  v.qe_relative_sigma = real_or(pd.section("detection_efficiency"), "relative_sigma", 0.0);
  v.gain_relative_sigma = real_or(pd.section("gain"), "relative_sigma", 0.0);
  v.voltage_relative_sigma = 0.0;
  if (pd.has_value("pmt")) {
    const Section pmt = pd.section("pmt");
    v.voltage_relative_sigma = real_or(pmt, "relative_sigma", 0.0);
    v.voltage.transit_time = pmt.real("transit_time");
    v.voltage.transit_time_first_dynode = pmt.real("transit_time_first_dynode");
    v.voltage.first_dynode_fraction = pmt.real("first_dynode_fraction");
    v.voltage.gain_index = pmt.real("gain_index");
  }
  v.sensitivity_relative_sigma = gain_values(chain, "sensitivity_relative_sigma");
  v.pedestal_sigma = gain_values(chain, "pedestal_sigma");
  v.pedestal_event_sigma = gain_values(chain, "pedestal_event_sigma");
  if (any_gain_has(chain, "pedestal_calibration_sigma"))
    v.pedestal_calibration_sigma = gain_values(chain, "pedestal_calibration_sigma");
  v.sensitivity_shared_between_gains = chain.has_value("sensitivity_shared_between_gains") &&
                                       flag_of(chain, "sensitivity_shared_between_gains");
  v.transit_time_sigma = timing.has_value("event_sigma") ? timing.real("event_sigma") : 0.0;
  v.transit_time_error = real_or(timing, "measurement_error", 0.0);
  v.flatfielding = flag_of(pd.section("equalisation"), "flatfielding");
  if (chain.has_value("transit_time_compensation")) {
    const Section ttc = chain.section("transit_time_compensation");
    v.transit_time_compensate_step = ttc.real("step");
    v.transit_time_compensate_error = ttc.real("error");
  }
  if (tr.has_value("majority")) {
    const Section mj = tr.section("majority");
    v.discriminator_threshold_sigma = real_or(mj, "threshold_sigma", 0.0);
    v.discriminator_gate_length_sigma = real_or(mj, "gate_length_sigma", 0.0);
    v.discriminator_time_over_threshold_sigma = real_or(mj, "time_over_threshold_sigma", 0.0);
    v.discriminator_output_var_percent = real_or(mj, "output_amplitude_sigma_percent", 0.0);
  }

  // Telescope optics (optional; absent = not given).
  if (top.has_value("optics")) {
    const Section os = top.section("optics");
    m.optics = Optics{os.real("focal_length"), os.real("effective_focal_length")};
  }
  m.validate();
  return m;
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
struct PhotonColumns {
  std::vector<std::pair<obdeect::stream::Column, Photons>> arrays;
  std::size_t rows{};
};

PhotonColumns photon_columns(const nb::dict &photons) {
  PhotonColumns out;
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

// Rows [begin, begin + rows) of the photon columns as a camera-frame chunk with photon identities
// first_index + row.
obdeect::stream::PhotonChunk photon_chunk(const PhotonColumns &cols, std::size_t begin,
                                          std::size_t rows, std::uint64_t first_index,
                                          std::uint32_t telescope) {
  obdeect::stream::PhotonChunk chunk;
  chunk.telescope_id = telescope;
  chunk.frame = obdeect::stream::Frame::camera;
  chunk.first_index = first_index;
  std::uint32_t mask = 0;
  for (const auto &item : cols.arrays) {
    mask |= 1U << static_cast<std::uint32_t>(item.first);
  }
  chunk.resize(rows, mask);
  for (const auto &item : cols.arrays) {
    const float *values = item.second.data() + begin;
    std::copy(values, values + rows, chunk[item.first].begin());
  }
  return chunk;
}

// A NumPy array that owns a copy of `values`, with the given shape.
template <class T>
nb::object numpy_array(std::vector<T> &&values, std::initializer_list<std::size_t> shape) {
  auto *owned = new std::vector<T>(std::move(values));
  nb::capsule owner(owned, [](void *p) noexcept { delete static_cast<std::vector<T> *>(p); });
  return nb::cast(nb::ndarray<nb::numpy, T>(owned->data(), shape, owner));
}

// The model to compile: the nominal model, or realize_run for (seed, run, telescope). A model with
// active run-level variations (or a pixel current limit) needs its realization; the nominal model
// is compiled only when asked for explicitly.
CameraModel model_to_compile(CameraModel m, std::optional<std::uint64_t> seed,
                             std::optional<std::uint32_t> run,
                             std::optional<std::uint32_t> telescope, bool nominal,
                             double nsb_scale) {
  const bool any = seed || run || telescope;
  const bool all = seed && run && telescope;
  if (any && !all) {
    throw nb::value_error("seed, run and telescope must be given together");
  }
  if (all && nominal) {
    throw nb::value_error("nominal cannot be combined with seed, run and telescope");
  }
  if (!std::isfinite(nsb_scale) || nsb_scale < 0.0) {
    throw nb::value_error("nsb_scale must be a finite number >= 0");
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
    throw nb::value_error(
        "the camera model has active run-level variations or a pixel current limit: seed, run "
        "and telescope are required to realize them (nominal=True compiles the nominal model)");
  }
  return m;
}

// Efficiency bounds of the camera factors from the efficiency status ({factor: (wavelength_nm,
// bound)}): factor "qe" bounds the QE table, "camera_filter" the filter table (the model must have
// one). The bounds must be valid curves with positive values; they are not part of the model file.
CameraModel with_bounds(CameraModel m, const std::optional<nb::dict> &envelopes) {
  if (!envelopes) {
    return m;
  }
  for (const auto item : *envelopes) {
    const std::string name = nb::cast<std::string>(item.first);
    const nb::tuple pair = nb::cast<nb::tuple>(item.second);
    if (pair.size() != 2) {
      throw nb::value_error(
          ("efficiency bound of " + name + ": give (wavelength_nm, bound)").c_str());
    }
    Curve bound{nb::cast<std::vector<double>>(pair[0]), nb::cast<std::vector<double>>(pair[1])};
    bound.validate("efficiency bound of " + name);
    for (const double value : bound.y) {
      if (!(value > 0.0)) {
        throw nb::value_error(
            ("efficiency bound of " + name + ": values must be positive").c_str());
      }
    }
    if (name == "qe") {
      m.detection.quantum_efficiency_bound = std::move(bound);
    } else if (name == "camera_filter") {
      if (m.detection.filter.u.empty()) {
        throw nb::value_error("efficiency bound of camera_filter: the camera model has no filter");
      }
      m.detection.filter_bound = std::move(bound);
    } else {
      throw nb::value_error(
          ("unsupported efficiency bound '" + name + "': the camera applies qe and camera_filter")
              .c_str());
    }
  }
  return m;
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
                        envelopes)),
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

// Per-pixel truth of one telescope event, one entry per model pixel: primary photoelectrons
// (from the detection), NSB photoelectrons and the earliest primary arrival time after jitter
// (ns; NaN for none). Linear in the photoelectrons and pulses; no random draws.
struct PixelTruth {
  std::vector<std::uint32_t> primary;
  std::vector<std::uint32_t> nsb;
  std::vector<double> first_time;
};

PixelTruth pixel_truth(const CompiledCamera &cam, const TelescopeWorkspace &ws) {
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
double photon_weight_sum(const PhotonColumns &cols) {
  double total = 0.0;
  for (const auto &item : cols.arrays) {
    if (item.first != obdeect::stream::Column::w) {
      continue;
    }
    const float *w = item.second.data();
    for (std::size_t i = 0; i < cols.rows; ++i) {
      if (!(w[i] >= 0.0F)) {
        throw std::invalid_argument("photon weight must be >= 0");
      }
      total += static_cast<double>(w[i]);
    }
  }
  return total;
}

// Photons of a skipped chunk are not detected, but photons_atm_qe still counts them: adds the
// sum of w * qe_weight(wavelength) of the chunk to counts.weight_qe, as detect() does. The chunk
// has passed check_photons.
void add_skipped_qe(const CompiledCamera &cam, const obdeect::stream::PhotonChunk &chunk,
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
PixelTruth detected_truth(const CompiledCamera &cam, const TelescopeWorkspace &ws) {
  const std::size_t n_pix = cam.model().pixels.size();
  PixelTruth out{std::vector<std::uint32_t>(n_pix), std::vector<std::uint32_t>(n_pix),
                 std::vector<double>(n_pix, std::numeric_limits<double>::quiet_NaN())};
  for (const std::uint32_t pixel : ws.photoelectrons.pixel) {
    ++out.primary[pixel];
  }
  return out;
}

nb::dict simulate_telescope(const PyCompiledCamera &camera, nb::dict photons, std::uint64_t seed,
                            std::uint32_t event, std::uint32_t telescope, std::uint32_t reuse,
                            std::uint64_t first_index, bool include_nsb, bool with_readout,
                            std::optional<double> forced_readout_time, bool calibration,
                            std::uint32_t chunk_rows, bool allow_weighted) {
  if (reuse > max_reuse) {
    throw nb::value_error("reuse must be 0 to 4095");
  }
  if (chunk_rows == 0 || chunk_rows > obdeect::stream::max_chunk_rows) {
    throw nb::value_error("chunk_rows must be 1 to 65536");
  }
  if (forced_readout_time && !std::isfinite(*forced_readout_time)) {
    throw nb::value_error("forced_readout_time must be finite");
  }
  if (calibration && !forced_readout_time) {
    throw nb::value_error("calibration readout needs forced_readout_time");
  }
  const PhotonColumns cols = photon_columns(photons);
  const CompiledCamera &cam = camera.camera();
  const EventKey key{seed, event, telescope, reuse};

  TelescopeWorkspace ws;
  LocalTrigger local;
  PixelTruth truth;
  std::vector<std::uint16_t> samples;
  bool read = false;
  bool skipped = false;
  double start = std::numeric_limits<double>::quiet_NaN();
  {
    nb::gil_scoped_release release;
    begin_task(ws);
    // Skip cut (trigger.min_photons, trigger.min_photoelectrons): a skipped event has no
    // electronics, no NSB, no trigger and no readout. The photons are checked, but not detected,
    // when the photon count is below the minimum. Calibration events are never skipped.
    const Trigger &trig = cam.model().trigger;
    const bool cut = !calibration;
    const double photons_in = photon_weight_sum(cols);
    if (cut && below_min_photons(trig, photons_in)) {
      for (std::size_t begin = 0; begin < cols.rows; begin += chunk_rows) {
        const std::size_t rows = std::min<std::size_t>(chunk_rows, cols.rows - begin);
        const auto chunk = photon_chunk(cols, begin, rows, first_index + begin, telescope);
        check_photons(chunk);
        add_skipped_qe(cam, chunk, ws.counts);
      }
      ws.counts.rows = cols.rows;
      ws.counts.weight_in = photons_in;
      skipped = true;
    } else {
      for (std::size_t begin = 0; begin < cols.rows; begin += chunk_rows) {
        const std::size_t rows = std::min<std::size_t>(chunk_rows, cols.rows - begin);
        const auto chunk = photon_chunk(cols, begin, rows, first_index + begin, telescope);
        add_photons(cam, chunk, key, ws, allow_weighted);
      }
      skipped = cut && below_min_photoelectrons(trig, ws.photoelectrons.size());
    }
    if (skipped) {
      local.primary_photoelectrons = ws.photoelectrons.size();
      local.trigger.group_fired.assign(trig.groups.size(), 0);
      local.trigger.group_time.assign(trig.groups.size(), std::numeric_limits<double>::quiet_NaN());
      truth = detected_truth(cam, ws);
    } else {
      local = local_trigger(cam, key, include_nsb, ws, calibration);
      truth = pixel_truth(cam, ws);
      // A forced readout (untriggered telescope, or every event of a calibration run) is read out
      // at forced_readout_time (ADC frame); a triggered telescope otherwise at its trigger time.
      // The readout works in the photon frame, where the time origin is local.time_origin.
      const bool forced =
          forced_readout_time.has_value() && (calibration || !local.trigger.triggered);
      if (with_readout && (local.trigger.triggered || forced)) {
        const double trigger_time =
            forced ? local.time_origin + *forced_readout_time : local.trigger.time;
        start = readout_start(cam.model().electronics, ws.pulses.grid_origin, trigger_time);
        obdeect::camera::readout(cam, key, trigger_time, ws, samples);
        read = true;
      }
    }
  }

  // Times leave the kernel in the ADC frame of the event: relative
  // to the time origin t0 (time_offset). NaN stays NaN.
  const double origin = local.time_origin;
  for (double &t : local.trigger.group_time) {
    t -= origin;
  }
  const std::size_t n_groups = local.trigger.group_fired.size();
  nb::dict trigger;
  trigger["triggered"] = nb::bool_(local.trigger.triggered);
  trigger["time"] = nb::float_(local.trigger.time - origin);
  trigger["first_group"] = nb::int_(local.trigger.first_group);
  trigger["group_fired"] = numpy_array(
      std::vector<std::uint8_t>(local.trigger.group_fired.begin(), local.trigger.group_fired.end()),
      {n_groups});
  trigger["group_time"] = numpy_array(std::move(local.trigger.group_time), {n_groups});

  nb::dict counts;
  counts["rows"] = nb::int_(ws.counts.rows);
  counts["weight_in"] = nb::float_(ws.counts.weight_in);
  counts["weight_gap"] = nb::float_(ws.counts.weight_gap);
  counts["weight_masked"] = nb::float_(ws.counts.weight_masked);
  counts["weight_back"] = nb::float_(ws.counts.weight_back);
  counts["weight_qe"] = nb::float_(ws.counts.weight_qe);
  counts["photoelectrons_primary"] = nb::int_(local.primary_photoelectrons);
  counts["photoelectrons_nsb"] = nb::int_(local.nsb_photoelectrons);

  nb::dict out;
  const std::size_t n_pix = cam.model().pixels.size();
  out["trigger"] = trigger;
  out["counts"] = counts;
  out["pixel_photoelectrons"] = numpy_array(std::move(truth.primary), {n_pix});
  out["pixel_nsb_photoelectrons"] = numpy_array(std::move(truth.nsb), {n_pix});
  out["pixel_first_time"] = numpy_array(std::move(truth.first_time), {n_pix});
  // Frame of the reported times: t0 (time_origin) is photon frame; the FADC grid origin, the
  // readout start and the trigger times are relative to t0 (trace_start is the grid origin).
  out["time_origin"] = nb::float_(origin);
  out["skipped"] = nb::bool_(skipped);
  out["grid_origin"] = nb::float_(ws.pulses.grid_origin - origin);
  if (read) {
    const Electronics &e = cam.model().electronics;
    out["readout_start"] = nb::float_(start - origin);
    out["samples"] =
        numpy_array(std::move(samples), {e.gains.size(), cam.model().pixels.size(), e.n_samples});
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
               "samples"});
    eventio_output::TelescopeReadout x;
    x.telescope = uint32_of(r, "telescope");
    x.local_count = uint32_of(r, "local_count");
    x.start_bin = uint32_of(r, "start_bin");
    x.readout_time = r.real("readout_time");
    x.relative_trigger_time = r.real("relative_trigger_time");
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

// EventIO file of a run (hessio layout, docs/camera/eventio.md): write_run once, then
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

  void write_telescope(nb::dict model, std::uint32_t telescope,
                       std::optional<double> focal_length) {
    const CameraModel m = to_model(model);
    eventio_output::write_camera(out_, telescope, m, focal_length);
    eventio_output::write_telescope_description(out_, telescope, m,
                                                eventio_output::TrackingSetup{});
  }

  // MC truth of the event before its array event (see eventio_output.hpp): ``mc`` is None, or a
  // dict {"shower": {shower, primary_id, energy_gev, azimuth_rad, altitude_rad,
  // first_interaction_cm, core_x_cm, core_y_cm}, "telescopes": telescope ids, "npe", "photons",
  // "photons_atm_qe"} with one value per listed telescope. The photo-electron sum has one entry
  // per telescope of the array (config order); a telescope of the array that is not listed gets
  // zeros. A listed telescope that is not in the array is rejected, not dropped.
  void write_mc(std::uint32_t event_id, nb::handle mc, const ArrayTriggerConfig &c,
                bool shower_block) {
    const Section top(mc, "mc");
    only_keys(mc, "mc", {"shower", "telescopes", "npe", "photons", "photons_atm_qe"});
    const Section sh = top.section("shower");
    eventio_output::McShower shower;
    shower.shower = uint32_of(sh, "shower");
    shower.primary_id = static_cast<std::int32_t>(sh.integer("primary_id"));
    shower.energy_gev = sh.real("energy_gev");
    shower.azimuth_rad = sh.real("azimuth_rad");
    shower.altitude_rad = sh.real("altitude_rad");
    shower.first_interaction_cm = sh.real("first_interaction_cm");
    shower.core_x_cm = sh.real("core_x_cm");
    shower.core_y_cm = sh.real("core_y_cm");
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
    eventio_output::write_mc_event(out_, event_id, shower, sums, shower_block);
  }

  void write_event(std::uint32_t event_id, nb::handle config, nb::handle summaries,
                   nb::handle readouts, nb::handle mc, bool shower_block) {
    const ArrayTriggerConfig c = array_trigger_config(config);
    const std::vector<TelescopeSummary> s = summaries_of(summaries);
    const ArrayDecision decision = decide(c, s);
    const std::vector<eventio_output::TelescopeReadout> r = readouts_of(readouts);
    if (!mc.is_none()) {
      write_mc(event_id, mc, c, shower_block);
    }
    eventio_output::write_array_event(out_, event_id, c, decision, s, r);
  }

  // MC run header (after write_run): the number of simulated showers and their energy range (TeV).
  void write_mc_run_header(std::int32_t n_showers, double e_min_tev, double e_max_tev) {
    eventio_output::write_mc_run_header(out_, {n_showers, e_min_tev, e_max_tev});
  }

  void close() { out_.close(); }

private:
  std::ofstream out_;
};

// EventIO reader (eventio_input.hpp) as nested dictionaries. Fields keep the names of the file's
// objects in snake case (docs/camera/eventio.md); arrays are NumPy arrays, and an object that is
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
          nb::arg("allow_weighted") = false,
          "Simulate one telescope event: detection, electronics, local trigger and (optionally) "
          "readout. Photons are camera-frame columns; the call splits them into chunks of "
          "chunk_rows rows with contiguous photon identities. The GIL is released while the "
          "native code runs.");
  mod.def("decide_array", &decide_array_py, nb::arg("config"), nb::arg("summaries"),
          "Array trigger decision from the compact per-telescope summaries.");

  nb::class_<PyEventioWriter>(mod, "EventioWriter",
                              "EventIO file writer (hessio layout, see eventio.md).")
      .def(nb::init<std::string>(), nb::arg("path"))
      .def("write_run", &PyEventioWriter::write_run, nb::arg("run"), nb::arg("time"),
           nb::arg("target"), nb::arg("observer"), nb::arg("config"),
           "Run header (2000) from the array config (telescope positions and pointing).")
      .def("write_telescope", &PyEventioWriter::write_telescope, nb::arg("model"),
           nb::arg("telescope"), nb::arg("focal_length") = nb::none(),
           "Camera and telescope description blocks of one telescope from its camera model. "
           "The focal lengths come from the model's optics section; focal_length (m) is needed "
           "without it and must agree with it.")
      .def("write_event", &PyEventioWriter::write_event, nb::arg("event_id"), nb::arg("config"),
           nb::arg("summaries"), nb::arg("readouts"), nb::arg("mc") = nb::none(),
           nb::arg("shower_block") = true,
           "One array event: the MC truth (mc, or None) of the event, then the decision of "
           "decide_array, the central event and the telescope events of the read-out telescopes. "
           "shower_block: write the MC shower block (once per shower).")
      .def("write_mc_run_header", &PyEventioWriter::write_mc_run_header, nb::arg("n_showers"),
           nb::arg("e_min_tev"), nb::arg("e_max_tev"),
           "MC run header: the number of simulated showers and their energy range (TeV).")
      .def("close", &PyEventioWriter::close);
  mod.def("read_eventio", &eventio_read::read_file, nb::arg("path"),
          nb::arg("skip_unsupported") = false,
          "Read an EventIO instrument file with the native reader (see eventio.read).");
}
