#pragma once

// Conversion of a camera model section tree (schema 1.0.0, docs/camera/model.md) to CameraModel,
// shared by the nanobind dictionary loader (cpp/bindings/core.cpp) and the JSON loader
// (model_json.hpp). Every default and value check lives in to_model below, so both front ends
// give the same results and messages. Pixel ids of the trigger groups become pixel indices here.
//
// A Section type supplies typed access to the keys of one object (a dictionary, or a JSON
// object). Keys are given as const char *; `where` is the key path used in messages:
//   bool has_value(key) const          key present and not null (None)
//   Section section(key) const         object value; "expected a dictionary" otherwise
//   Section element(key, i) const      object at index i of list key (path key[i])
//   std::size_t count(key) const       size of list key; "expected a list" otherwise
//   std::size_t member_count(key, i)   size of list element i of list key; "expected a list per
//   member" std::int64_t member_integer(key, i, j) integer element j of member i of list key bool
//   flag(key) const               true or false; "expected true or false" double real(key) const
//   finite number; "expected a number" / "expected a finite number" std::int64_t integer(key) const
//   integer; "expected an integer" / "integer out of range" std::string text(key) const string;
//   "expected a string" std::vector<double> reals(key) const template <class Int> std::vector<Int>
//   integers(key) const std::vector<std::int64_t> signed_integers(key) const Curve curve(key) const
//   object with x and y lists std::string where(key) const       path of key, e.g. "model.pixels.x"
// Errors are reported with std::invalid_argument, as "<path>: <message>".

#include "obdeect/camera/model.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace obdeect::camera::source {

[[noreturn]] inline void bad(const std::string &where, const std::string &what) {
  throw std::invalid_argument(where + ": " + what);
}

inline PixelShape pixel_shape(const std::string &name, const std::string &where) {
  if (name == "circle")
    return PixelShape::circle;
  if (name == "hexagon")
    return PixelShape::hexagon;
  if (name == "square")
    return PixelShape::square;
  bad(where, "unknown pixel shape '" + name + "'");
}

inline PixelFrame pixel_frame(const std::string &name, const std::string &where) {
  if (name == "sim_telarray")
    return PixelFrame::sim_telarray;
  if (name == "T")
    return PixelFrame::T;
  bad(where, "unknown pixel frame '" + name + "' (expected sim_telarray or T)");
}

inline FilterAngle filter_angle(const std::string &name, const std::string &where) {
  if (name == "pixel_normal")
    return FilterAngle::pixel_normal;
  if (name == "camera_axis")
    return FilterAngle::camera_axis;
  bad(where, "unknown filter angle '" + name + "' (expected pixel_normal or camera_axis)");
}

inline TriggerKind trigger_kind(const std::string &name, const std::string &where) {
  if (name == "analog_sum")
    return TriggerKind::analog_sum;
  if (name == "majority")
    return TriggerKind::majority;
  if (name == "digital_sum")
    return TriggerKind::digital_sum;
  bad(where, "unknown trigger kind '" + name + "'");
}

// An integer that must fit the unsigned type Int (0 .. max of Int).
template <class Int> [[nodiscard]] Int integer_in_range(std::int64_t v, const std::string &where) {
  if (v < 0 ||
      static_cast<std::uint64_t>(v) > static_cast<std::uint64_t>(std::numeric_limits<Int>::max()))
    bad(where, "integer out of range");
  return static_cast<Int>(v);
}

// Trigger ids of the model, as the trigger struct stores them: the pixel index of an id.
inline std::uint32_t index_of(const std::map<std::uint64_t, std::uint32_t> &index, std::int64_t id,
                              const std::string &where) {
  if (id < 0 || !index.contains(static_cast<std::uint64_t>(id)))
    bad(where, "unknown pixel id " + std::to_string(id));
  return index.at(static_cast<std::uint64_t>(id));
}

// Digital-sum zero clipping, the model enum: none, after_shaping or after_presummation.
inline std::int64_t zero_clipping(const std::string &name, const std::string &where) {
  if (name == "none")
    return 0;
  if (name == "after_shaping")
    return 1;
  if (name == "after_presummation")
    return -1;
  bad(where, "unknown zero clipping '" + name + "'");
}

// Optional real of a section (absent or null = the default of the C++ struct).
template <class Section> double real_or(const Section &s, const char *key, double fallback) {
  return s.has_value(key) ? s.real(key) : fallback;
}

// Gain channels, high gain first (the names are checked by obdeect.camera.model.check and its
// port in model_json.hpp).
template <class Section> std::vector<GainChannel> gain_channels_of(const Section &chain) {
  std::vector<GainChannel> gains;
  const std::size_t count = chain.count("gain_channels");
  for (std::size_t g = 0; g < count; ++g) {
    const Section gs = chain.element("gain_channels", g);
    GainChannel gain{gs.curve("pulse_shape"), gs.real("amplitude"), gs.real("pedestal"),
                     gs.real("noise"), gs.real("saturation")};
    // Optional intensity-dependent templates (docs/camera/model.md); absent = linear response.
    if (gs.has_value("intensity_templates")) {
      const std::size_t templates = gs.count("intensity_templates");
      for (std::size_t t = 0; t < templates; ++t) {
        const Section ts = gs.element("intensity_templates", t);
        gain.intensity_templates.push_back(
            IntensityTemplate{ts.real("intensity"), ts.curve("pulse_shape")});
      }
    }
    gains.push_back(std::move(gain));
  }
  return gains;
}

// Per-gain variation list (one value per gain channel, 0 when the key is absent).
template <class Section> std::vector<double> gain_values(const Section &chain, const char *key) {
  std::vector<double> values;
  const std::size_t count = chain.count("gain_channels");
  for (std::size_t g = 0; g < count; ++g)
    values.push_back(real_or(chain.element("gain_channels", g), key, 0.0));
  return values;
}

template <class Section> bool any_gain_has(const Section &chain, const char *key) {
  const std::size_t count = chain.count("gain_channels");
  for (std::size_t g = 0; g < count; ++g)
    if (chain.element("gain_channels", g).has_value(key))
      return true;
  return false;
}

// Trigger groups of the model: pixel ids are converted to pixel indices here.
template <class Section>
void trigger_groups(const Section &tr, const std::map<std::uint64_t, std::uint32_t> &index,
                    Trigger &t) {
  const std::size_t groups = tr.count("groups");
  for (std::size_t k = 0; k < groups; ++k) {
    const Section gs = tr.element("groups", k);
    TriggerGroup group;
    for (const std::int64_t id : gs.signed_integers("pixels"))
      group.pixels.push_back(index_of(index, id, gs.where("pixels")));
    group.required = gs.template integers<std::uint8_t>("required");
    const std::int64_t mult = gs.integer("multiplicity");
    if (mult < 0 || mult > std::numeric_limits<std::uint32_t>::max())
      bad(gs.where("multiplicity"), "out of range");
    group.multiplicity = static_cast<std::uint32_t>(mult);
    // Digital sum and majority pre-summation (optional): one list of pixel ids per member.
    if (gs.has_value("presum_from")) {
      const std::string w = gs.where("presum_from");
      const std::size_t members = gs.count("presum_from");
      for (std::size_t m_i = 0; m_i < members; ++m_i) {
        const std::size_t n = gs.member_count("presum_from", m_i);
        std::vector<std::uint32_t> from;
        for (std::size_t j = 0; j < n; ++j)
          from.push_back(index_of(index, gs.member_integer("presum_from", m_i, j), w));
        group.presum_from.push_back(std::move(from));
      }
    }
    t.groups.push_back(std::move(group));
  }
}

// The trigger of the model: the fields of the selected trigger kind, the common skip cuts and
// the sector output (majority). Unused blocks keep the defaults of the trigger struct.
template <class Section>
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
    t.gate_strict = mj.flag("gate_strict");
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
    t.dsum_pedsub = ds.flag("pedestal_subtraction");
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

template <class Section> [[nodiscard]] CameraModel to_model(const Section &top) {
  const Section camera = top.section("camera");
  CameraModel m;
  m.name = top.text("name");

  // Pixels: the layout columns; the pixel ids are kept, and the trigger refers to them.
  const Section pixels = camera.section("pixels");
  m.pixel_shape = pixel_shape(pixels.text("shape"), pixels.where("shape"));
  m.pixel_size = pixels.real("size");
  m.pixel_rotation = pixels.real("rotation");
  // Optional orientation of the pixel data (docs/camera/model.md); absent = sim_telarray, no
  // mirror class. The combination rules are checked by CameraModel::validate.
  if (pixels.has_value("frame"))
    m.pixel_frame = pixel_frame(pixels.text("frame"), pixels.where("frame"));
  if (pixels.has_value("mirror_class")) {
    const std::int64_t mirror = pixels.integer("mirror_class");
    if (mirror != 1 && mirror != 2)
      bad(pixels.where("mirror_class"), "expected 1 or 2, not " + std::to_string(mirror));
    m.mirror_class = static_cast<std::uint8_t>(mirror);
  }
  const Section lay = pixels.section("layout");
  Pixels &p = m.pixels;
  p.x = lay.reals("x");
  p.y = lay.reals("y");
  p.z = lay.reals("z");
  p.nx = lay.reals("nx");
  p.ny = lay.reals("ny");
  p.nz = lay.reals("nz");
  p.id = lay.template integers<std::uint32_t>("id");
  p.module = lay.template integers<std::uint32_t>("module");
  p.enabled = lay.template integers<std::uint8_t>("enabled");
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
  e.fadc_ac_coupled = chain.flag("coupling");
  e.photon_delay = real_or(chain, "photon_delay", 0.0);

  const Section run = top.section("run");
  e.analog_step = run.real("analog_step");
  e.trace_start = run.real("trace_start");
  e.trace_length = run.real("trace_length");
  e.trigger_path_offset = real_or(run, "trigger_path_offset", 0.0);
  e.trigger_length = real_or(run, "trigger_length", 0.0);

  // Trigger: the model fields of the selected kind (see trigger_of).
  const Section tr = camera.section("trigger");
  if (tr.has_value("pixel_signal"))
    e.disc_ac_coupled = tr.section("pixel_signal").flag("coupling");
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
  // Telescope skip cuts and the photo-electron list selection of the run (absent = off).
  m.trigger.min_photons = real_or(run, "min_photons", 0.0);
  if (run.has_value("min_photoelectrons")) {
    const std::int64_t n = run.integer("min_photoelectrons");
    if (n < 0)
      bad(run.where("min_photoelectrons"), "expected an integer >= 0");
    m.trigger.min_photoelectrons = static_cast<std::uint64_t>(n);
  }
  if (run.has_value("store_photoelectrons")) {
    const std::int64_t n = run.integer("store_photoelectrons");
    if (n < -1)
      bad(run.where("store_photoelectrons"), "expected an integer >= -1");
    m.trigger.store_photoelectrons = n;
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
                                       chain.flag("sensitivity_shared_between_gains");
  v.transit_time_sigma = real_or(timing, "event_sigma", 0.0);
  v.transit_time_error = real_or(timing, "measurement_error", 0.0);
  v.flatfielding = pd.section("equalisation").flag("flatfielding");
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

} // namespace obdeect::camera::source
