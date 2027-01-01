#pragma once

// Conversion of a camera model section tree to CameraModel, shared by the nanobind dictionary
// loader (cpp/bindings/core.cpp) and the JSON loader (model_json.hpp). Every default and value
// check lives in to_model below, so both front ends give the same results and messages.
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

template <class Section> [[nodiscard]] CameraModel to_model(const Section &top) {
  CameraModel m;
  m.name = top.text("name");
  m.pixel_shape = pixel_shape(top.text("pixel_shape"), top.where("pixel_shape"));
  m.pixel_size = top.real("pixel_size");
  m.pixel_rotation = top.real("pixel_rotation");
  // Optional orientation of the pixel data (docs/camera/model.md); absent = sim_telarray, no
  // mirror class. The combination rules are checked by CameraModel::validate.
  if (top.has_value("pixel_frame"))
    m.pixel_frame = pixel_frame(top.text("pixel_frame"), top.where("pixel_frame"));
  if (top.has_value("mirror_class")) {
    const std::int64_t mirror = top.integer("mirror_class");
    if (mirror != 1 && mirror != 2)
      bad(top.where("mirror_class"), "expected 1 or 2, not " + std::to_string(mirror));
    m.mirror_class = static_cast<std::uint8_t>(mirror);
  }

  const Section px = top.section("pixels");
  Pixels &p = m.pixels;
  p.x = px.reals("x");
  p.y = px.reals("y");
  p.z = px.reals("z");
  p.nx = px.reals("nx");
  p.ny = px.reals("ny");
  p.nz = px.reals("nz");
  p.id = px.template integers<std::uint32_t>("id");
  p.module = px.template integers<std::uint32_t>("module");
  p.enabled = px.template integers<std::uint8_t>("enabled");
  for (const std::uint8_t e : p.enabled)
    if (e > 1)
      bad(px.where("enabled"), "expected 0 or 1");
  p.qe_scale = px.reals("qe_scale");
  p.gain_scale = px.reals("gain_scale");
  p.nsb_rate = px.reals("nsb_rate");
  p.time_offset = px.reals("time_offset");

  const Section det = top.section("detection");
  m.detection.quantum_efficiency = det.curve("quantum_efficiency");
  if (det.has_value("filter")) {
    const Section f = det.section("filter");
    m.detection.filter = Table2D{f.reals("u"), f.reals("v"), f.reals("values")};
  }
  // Optional angle reference of the filter (absent = pixel_normal). It only has a meaning with a
  // filter table, so a filter_angle without a filter is an error, not silently dropped.
  if (det.has_value("filter_angle")) {
    if (!det.has_value("filter"))
      bad(det.where("filter_angle"), "needs a detection filter table");
    m.detection.filter_angle = filter_angle(det.text("filter_angle"), det.where("filter_angle"));
  }
  if (det.has_value("light_guide"))
    m.detection.light_guide = det.curve("light_guide");
  m.detection.collection_efficiency = det.real("collection_efficiency");
  // Optional constant camera transmission (absent = 1); the efficiency status decides whether the
  // camera applies it (see docs/camera/index.md).
  if (det.has_value("camera_transmission"))
    m.detection.camera_transmission = det.real("camera_transmission");
  // Optional SiPM cells per pixel (absent = 0: no cell saturation).
  if (det.has_value("pixel_cells")) {
    const std::int64_t cells = det.integer("pixel_cells");
    if (cells < 0 || cells > 0xffffffffLL) {
      bad(det.where("pixel_cells"), "must be a non-negative integer");
    }
    m.detection.pixel_cells = static_cast<std::uint32_t>(cells);
  }

  const Section spe = top.section("spe");
  m.spe.amplitude_pdf = spe.curve("amplitude_pdf");
  // Optional NSB amplitude distribution (absent = the NSB uses amplitude_pdf).
  if (spe.has_value("amplitude_pdf_nsb"))
    m.spe.amplitude_pdf_nsb = spe.curve("amplitude_pdf_nsb");
  m.spe.time_jitter = spe.real("time_jitter");

  const Section el = top.section("electronics");
  Electronics &e = m.electronics;
  e.sampling_rate = el.real("sampling_rate");
  const std::int64_t n_samples = el.integer("n_samples");
  if (n_samples <= 0 || n_samples > 1'000'000)
    bad(el.where("n_samples"), "expected 1 to 10^6");
  e.n_samples = static_cast<std::uint32_t>(n_samples);
  e.readout_offset = el.real("readout_offset");
  e.analog_step = el.real("analog_step");
  e.trace_start = el.real("trace_start");
  e.trace_length = el.real("trace_length");
  const auto grouping_window = [](const Section &section) {
    constexpr auto key = "saturation_grouping_window_ns";
    if (!section.has_value(key))
      return 0.0;
    const double width = section.real(key);
    if (!(width > 0.0))
      bad(section.where(key), "expected a finite number > 0");
    return width;
  };
  e.saturation_grouping_window_ns = grouping_window(el);
  const std::size_t gains = el.count("gains");
  for (std::size_t g = 0; g < gains; ++g) {
    const Section gs = el.element("gains", g);
    GainChannel channel{gs.curve("pulse_shape"), gs.real("amplitude"), gs.real("pedestal"),
                        gs.real("noise"), gs.real("max_signal")};
    channel.saturation_grouping_window_ns = grouping_window(gs);
    if (gs.has_value("response_templates")) {
      const std::size_t templates = gs.count("response_templates");
      if (templates < 2)
        bad(gs.where("response_templates"), "expected at least two templates");
      for (std::size_t r = 0; r < templates; ++r) {
        const Section rs = gs.element("response_templates", r);
        channel.response_templates.push_back(
            ResponseTemplate{rs.real("intensity"), rs.curve("pulse_shape")});
      }
    }
    e.gains.push_back(std::move(channel));
  }
  // Optional AC coupling (docs/camera/model.md, electronics); absent = decoupled.
  if (el.has_value("fadc_ac_coupled"))
    e.fadc_ac_coupled = el.flag("fadc_ac_coupled");
  if (el.has_value("disc_ac_coupled"))
    e.disc_ac_coupled = el.flag("disc_ac_coupled");

  // Optional trigger-path window offset and pixel current limit; absent = 0 and inactive.
  if (el.has_value("trigger_path_offset"))
    e.trigger_path_offset = el.real("trigger_path_offset");
  // Optional photon delay (ns); absent = 0.
  if (el.has_value("photon_delay"))
    e.photon_delay = el.real("photon_delay");
  if (el.has_value("nsb_autoscale_airmass")) {
    const std::vector<double> a = el.reals("nsb_autoscale_airmass");
    if (a.size() != 2)
      bad(el.where("nsb_autoscale_airmass"), "expected [airglow fraction, extinction]");
    e.nsb_autoscale_airmass = {a[0], a[1]};
  }
  if (el.has_value("pixel_current")) {
    const Section pc = el.section("pixel_current");
    e.pixel_current.active = true;
    e.pixel_current.limit_ua = pc.real("limit_ua");
    e.pixel_current.pm_gain = pc.real("pm_gain");
    e.pixel_current.spe_norm = pc.real("spe_norm");
    e.pixel_current.elementary_charge_c = pc.real("elementary_charge_c");
  }

  const Section tr = top.section("trigger");
  Trigger &t = m.trigger;
  t.kind = trigger_kind(tr.text("kind"), tr.where("kind"));
  const std::size_t groups = tr.count("groups");
  for (std::size_t k = 0; k < groups; ++k) {
    const Section gs = tr.element("groups", k);
    TriggerGroup group;
    group.pixels = gs.template integers<std::uint32_t>("pixels");
    group.required = gs.template integers<std::uint8_t>("required");
    const std::int64_t mult = gs.integer("multiplicity");
    if (mult < 0 || mult > std::numeric_limits<std::uint32_t>::max())
      bad(gs.where("multiplicity"), "out of range");
    group.multiplicity = static_cast<std::uint32_t>(mult);
    // Digital sum pre-summation (optional): one list of pixel indices per member.
    if (gs.has_value("presum_from")) {
      const std::string w = gs.where("presum_from");
      const std::size_t members = gs.count("presum_from");
      for (std::size_t m_i = 0; m_i < members; ++m_i) {
        const std::size_t n = gs.member_count("presum_from", m_i);
        std::vector<std::uint32_t> from;
        for (std::size_t j = 0; j < n; ++j) {
          const std::int64_t v = gs.member_integer("presum_from", m_i, j);
          if (v < 0 || v > std::numeric_limits<std::uint32_t>::max())
            bad(w, "pixel index out of range");
          from.push_back(static_cast<std::uint32_t>(v));
        }
        group.presum_from.push_back(std::move(from));
      }
    }
    t.groups.push_back(std::move(group));
  }
  // Optional telescope skip cut (absent or 0 = off; docs/camera/model.md).
  if (tr.has_value("min_photons"))
    t.min_photons = tr.real("min_photons");
  if (tr.has_value("min_photoelectrons")) {
    const std::int64_t n = tr.integer("min_photoelectrons");
    if (n < 0)
      bad(tr.where("min_photoelectrons"), "expected an integer >= 0");
    t.min_photoelectrons = static_cast<std::uint64_t>(n);
  }
  if (tr.has_value("store_photoelectrons")) {
    const std::int64_t n = tr.integer("store_photoelectrons");
    if (n < -1)
      bad(tr.where("store_photoelectrons"), "expected an integer >= -1");
    t.store_photoelectrons = n;
  }
  if (tr.has_value("pulse_shape"))
    t.pulse_shape = tr.curve("pulse_shape");
  if (tr.has_value("amplitude"))
    t.amplitude = tr.real("amplitude");
  t.threshold = tr.real("threshold");
  t.clipping = tr.real("clipping");
  t.gate_length = tr.real("gate_length");
  t.hysteresis = tr.real("hysteresis");
  t.time_step = tr.real("time_step");
  t.delay = tr.real("delay");
  // Optional parameters (defaults are inactive, docs/camera/model.md).
  if (tr.has_value("threshold_scale"))
    t.threshold_scale = tr.real("threshold_scale");
  if (tr.has_value("time_over_threshold"))
    t.time_over_threshold = tr.real("time_over_threshold");
  if (tr.has_value("sigsum_over_threshold"))
    t.sigsum_over_threshold = tr.real("sigsum_over_threshold");
  if (tr.has_value("gate_strict"))
    t.gate_strict = tr.flag("gate_strict");
  if (tr.has_value("output_amplitude"))
    t.output_amplitude = tr.real("output_amplitude");
  if (tr.has_value("output_rise_time"))
    t.output_rise_time = tr.real("output_rise_time");
  if (tr.has_value("output_fall_time"))
    t.output_fall_time = tr.real("output_fall_time");
  if (tr.has_value("multiplicity_offset"))
    t.multiplicity_offset = tr.real("multiplicity_offset");
  if (tr.has_value("min_time"))
    t.min_time = tr.real("min_time");
  if (tr.has_value("min_sigsum"))
    t.min_sigsum = tr.real("min_sigsum");
  if (tr.has_value("asum_shape"))
    t.asum_shape = tr.reals("asum_shape");
  if (tr.has_value("asum_offset"))
    t.asum_offset = tr.real("asum_offset");

  // Optional digital sum parameters (defaults inactive except dsum_pedsub,
  // docs/camera/model.md, "Digital sum").
  if (tr.has_value("dsum_pedsub"))
    t.dsum_pedsub = tr.flag("dsum_pedsub");
  if (tr.has_value("dsum_pre_clipping"))
    t.dsum_pre_clipping = tr.integer("dsum_pre_clipping");
  if (tr.has_value("dsum_shape"))
    t.dsum_shape = tr.signed_integers("dsum_shape");
  if (tr.has_value("dsum_shape_offset"))
    t.dsum_shape_offset = tr.integer("dsum_shape_offset");
  if (tr.has_value("dsum_offset"))
    t.dsum_offset = tr.real("dsum_offset");
  if (tr.has_value("dsum_ignore_below"))
    t.dsum_ignore_below = tr.integer("dsum_ignore_below");
  if (tr.has_value("dsum_zero_clip"))
    t.dsum_zero_clip = tr.integer("dsum_zero_clip");
  if (tr.has_value("dsum_prescale")) {
    const std::vector<std::int64_t> pr = tr.signed_integers("dsum_prescale");
    if (pr.size() != 2)
      bad(tr.where("dsum_prescale"), "expected two integers [numerator, denominator]");
    t.dsum_prescale = {pr[0], pr[1]};
  }
  if (tr.has_value("dsum_presum_shift"))
    t.dsum_presum_shift = tr.integer("dsum_presum_shift");
  if (tr.has_value("dsum_presum_max"))
    t.dsum_presum_max = tr.integer("dsum_presum_max");

  // Optional channel variations (docs/camera/model.md, section variations); absent = none.
  if (top.has_value("variations")) {
    const Section vs = top.section("variations");
    Variations &v = m.variations;
    v.qe_relative_sigma = vs.real("qe_relative_sigma");
    v.gain_relative_sigma = vs.real("gain_relative_sigma");
    v.voltage_relative_sigma = vs.real("voltage_relative_sigma");
    v.sensitivity_relative_sigma = vs.reals("sensitivity_relative_sigma");
    v.pedestal_sigma = vs.reals("pedestal_sigma");
    v.discriminator_threshold_sigma = vs.real("discriminator_threshold_sigma");
    v.discriminator_gate_length_sigma = vs.real("discriminator_gate_length_sigma");
    v.discriminator_time_over_threshold_sigma = vs.real("discriminator_time_over_threshold_sigma");
    v.transit_time_sigma = vs.real("transit_time_sigma");
    v.pedestal_event_sigma = vs.reals("pedestal_event_sigma");
    if (vs.has_value("pedestal_calibration_sigma"))
      v.pedestal_calibration_sigma = vs.reals("pedestal_calibration_sigma");
    // Optional settings (absent = inactive); see docs/camera/model.md.
    if (vs.has_value("sensitivity_shared_between_gains"))
      v.sensitivity_shared_between_gains = vs.flag("sensitivity_shared_between_gains");
    if (vs.has_value("transit_time_error"))
      v.transit_time_error = vs.real("transit_time_error");
    if (vs.has_value("transit_time_compensate_step"))
      v.transit_time_compensate_step = vs.real("transit_time_compensate_step");
    if (vs.has_value("transit_time_compensate_error"))
      v.transit_time_compensate_error = vs.real("transit_time_compensate_error");
    if (vs.has_value("discriminator_output_var_percent"))
      v.discriminator_output_var_percent = vs.real("discriminator_output_var_percent");
    v.flatfielding = vs.flag("flatfielding");
    const Section vo = vs.section("voltage");
    v.voltage.transit_time = vo.real("transit_time");
    v.voltage.transit_time_first_dynode = vo.real("transit_time_first_dynode");
    v.voltage.first_dynode_fraction = vo.real("first_dynode_fraction");
    v.voltage.gain_index = vo.real("gain_index");
  }
  // Optional telescope optics (docs/camera/model.md, section optics); absent = not given.
  if (top.has_value("optics")) {
    const Section os = top.section("optics");
    m.optics = Optics{os.real("focal_length"), os.real("effective_focal_length")};
  }
  m.validate();
  return m;
}

} // namespace obdeect::camera::source
