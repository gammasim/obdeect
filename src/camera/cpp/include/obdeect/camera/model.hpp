#pragma once

// Camera model: the immutable, resolved description of one telescope camera
// (docs/camera/model.md). simtools writes it from the resolved simulation-model parameters; the
// core never fills in CTAO values. Units: lengths m, times ns, wavelengths nm, angles rad,
// rates GHz (photoelectrons per ns), trigger amplitudes in the unit of the trigger path (mV for
// analog paths, FADC counts for digital sums).

#include "obdeect/camera/curve.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/camera/variations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::camera {

// Discriminator sub-bins per FADC sample (dimensionless): the trigger time_step of analog and
// majority triggers is 1 / (disc_bits_per_bin x sampling_rate).
inline constexpr int disc_bits_per_bin = 4;

// Pixel shape in the focal-surface x/y projection (C frame). `size` is the flat-to-flat width
// of a hexagon, the side of a square and the diameter of a circle. At rotation 0 a hexagon has
// two vertices on the x axis (flat sides parallel to x) and a square has sides parallel to the
// axes; `pixel_rotation` turns all pixel shapes counter-clockwise.
enum class PixelShape : std::uint8_t { circle = 0, hexagon = 1, square = 2 };

// Pixels as columns (SoA): x, y of the pixel centre on the focal surface of the optical model
// (the surface on which the stream gives photon x, y and t: a plane or an asphere), z the axial
// offset of the pixel's sensitive surface from that focal surface (0 when the pixels sit on it),
// and the unit normal of the sensitive surface. The normal points along the travel direction of
// the detected light, as photon directions in the C frame, so cos(incidence) = d . n: nz > 0 for
// a flat camera with photons cz > 0, nz < 0 for a dual-mirror camera with pixel_frame T (photons
// cz < 0). `id` and `module` are preserved identifiers; `enabled` = 0 masks a pixel.
struct Pixels {
  std::vector<double> x, y, z;
  std::vector<double> nx, ny, nz;
  std::vector<std::uint32_t> id;
  std::vector<std::uint32_t> module;
  std::vector<std::uint8_t> enabled;
  // Relative QE/PDE and gain factors per pixel (1 = nominal).
  std::vector<double> qe_scale;
  std::vector<double> gain_scale;
  // NSB photoelectron rate per pixel (GHz) used when the model supplies the background.
  std::vector<double> nsb_rate;
  // Constant time offset per pixel (ns), for example the transit time.
  std::vector<double> time_offset;
  // Realized per-gain, per-pixel deviations (realize_run; the schema does not carry them):
  // [gain][pixel]. Pedestal offset in counts and relative FADC sensitivity. Empty = none.
  std::vector<std::vector<double>> pedestal_offset;
  // Calibrated pedestal estimate error realized per gain and pixel; empty = nominal pedestal.
  std::vector<std::vector<double>> pedestal_calibration_offset;
  std::vector<std::vector<double>> sensitivity;
  // Signal-only readout correction relative to the trigger-path gain.
  std::vector<std::vector<double>> readout_gain_correction;

  [[nodiscard]] std::size_t size() const { return x.size(); }
};

// Angle at which the detection filter table is evaluated. pixel_normal: the angle between the
// photon and the pixel normal (cos = d . n). camera_axis: the angle between the photon and the
// camera axis, atan2(sqrt(cx^2 + cy^2), |cz|) (camera_filter_angle_axis), for a camera filter that
// is a function of the angle to the camera axis. Light guides always use the pixel normal.
enum class FilterAngle : std::uint8_t { pixel_normal = 0, camera_axis = 1 };

// Photon detection from the focal reference to a primary photoelectron.
struct Detection {
  // QE or PDE as function of wavelength (nm); multiplied by Pixels::qe_scale.
  Curve quantum_efficiency;
  // Window or filter transmission as function of (incidence angle rad, wavelength nm). An empty
  // table means transmission 1. The angle is given by filter_angle. The table is the full
  // transmission, including any wavelength-only cover projection, so the QE curve must not include
  // that factor (see filter_cover and docs/camera/model.md).
  Table2D filter;
  // Angle reference of the filter table (absent in the schema = pixel_normal).
  FilterAngle filter_angle{FilterAngle::pixel_normal};
  // Light-guide (concentrator) acceptance as function of the incidence angle on the pixel (rad).
  // An empty curve means acceptance 1.
  Curve light_guide;
  // Wavelength-independent collection efficiency (0..1), applied once.
  double collection_efficiency{1.0};
  // Constant camera transmission (0, 1], applied to photons
  // that the camera detects. The camera applies it only when the efficiency status says
  // camera_transmission is pending or absent; when it is applied upstream (ray tracing), the
  // runner sets this to 1 for that camera (docs/camera/model.md). NSB rates do not include it.
  double camera_transmission{1.0};
  // SiPM cells per pixel (0: no cell saturation). A pixel with n primary photo-electrons scales
  // all of its pulses (signal and NSB) by exp(-(n - 1) / pixel_cells), as sim_telarray does
  // (sim_signal.c: sfact = exp(-(npe - 1) * pixel_sat_coeff), pixel_sat_coeff = 1 / cells).
  std::uint32_t pixel_cells{0};
  // Efficiency bounds f_env(lambda) (nm) of the QE table and of the filter, set per run from the
  // efficiency status when the stream carries these factors as `envelope` (not part of the model
  // file). The factor is then applied divided by its bound. Empty: no bound, the factor in full.
  Curve quantum_efficiency_bound;
  Curve filter_bound;
};

// Single-photoelectron amplitude distribution: probability density over amplitude in units of
// the mean single-photoelectron amplitude. Sampled by inverse CDF.
struct SinglePe {
  Curve amplitude_pdf;
  // Amplitude distribution of the night-sky photoelectrons (same units). Empty = the NSB uses
  // amplitude_pdf. Signal photoelectrons always use amplitude_pdf.
  Curve amplitude_pdf_nsb;
  // Gaussian transit-time jitter (ns, sigma).
  double time_jitter{0.0};
};

// Gain-dependent photoelectron response template, tabulated as a pulse shape at one intensity.
struct ResponseTemplate {
  double intensity{};
  Curve pulse_shape;
};

// One FADC gain channel. Pulse shape peak normalized to 1 (time in ns relative to the
// photoelectron arrival). `amplitude` is the peak in counts per mean photoelectron.
struct GainChannel {
  Curve pulse_shape;
  double amplitude{};
  double pedestal{};   // counts per sample
  double noise{};      // Gaussian noise per sample (counts, sigma)
  double max_signal{}; // largest count (saturation)
  std::vector<ResponseTemplate> response_templates{};
  double saturation_grouping_window_ns{}; // full width for this gain, zero if absent
};

// Pixel DC (anode) current limit. The DC current of a pixel in uA is
// pixel_nsb_rate (GHz) x 1e9 x gain_scale x pm_gain x elementary_charge (C) x 1e6 x spe_norm,
// with the effective (realized) NSB rate and gain. A pixel whose current is at or above the
// limit cannot trigger: realize_run sets Trigger::pixel_trigger_disabled. Inactive when `active`
// is false.
struct PixelCurrentLimit {
  bool active{false};
  double limit_ua{};            // uA, explicit (no default)
  double pm_gain{};             // nominal photomultiplier gain
  double spe_norm{};            // achieved / expected mean single-p.e. signal
  double elementary_charge_c{}; // C, explicit (no default)
};

struct Electronics {
  double sampling_rate{}; // FADC samples per ns (GHz)
  std::uint32_t n_samples{};
  // Readout window start relative to the telescope trigger time (ns, usually negative).
  double readout_offset{};
  // Step of the oversampled analog signal (ns).
  double analog_step{};
  // Simulated time range of the analog signal relative to the event time origin (ns). The time
  // origin is t0 = median photoelectron time - fadc_delay (see telescope.hpp); the exporter sets
  // trace_start to 0.
  double trace_start{};
  double trace_length{};
  // Photon delay (ns, default 0): part of fadc_delay, the time from the event time origin to the
  // median photoelectron. Absent in the schema = 0.
  double photon_delay{0.0};
  // Start of the trigger-path window relative to trace_start (ns). The trigger path covers
  // [trace_start + trigger_path_offset, +trace_length). A negative value starts the discriminator
  // window before the readout window. Analog and majority trigger times are reported in the
  // discriminator frame, trace time - trigger_path_offset, and the readout is anchored to them.
  // Not allowed for digital sums. Absent in the schema = 0.
  double trigger_path_offset{0.0};
  // Pixel current limit (optional; inactive by default).
  PixelCurrentLimit pixel_current;
  std::vector<GainChannel> gains;
  // AC coupling of the FADC samples. Coupled: the mean NSB baseline
  // is subtracted from the FADC samples (or the discriminator input); decoupled: the NSB
  // baseline stays in the signal. Absent in the schema = decoupled. See docs/camera/model.md.
  bool fadc_ac_coupled{false};
  // NSB auto-scale with the zenith angle: [airglow fraction a, extinction e]. Inactive when a = 0
  // (the default). See nsb_autoscale().
  std::array<double, 2> nsb_autoscale_airmass{0.0, 0.0};
  bool disc_ac_coupled{false};
  // Legacy shared width in ns. Cannot be combined with gain-specific widths.
  double saturation_grouping_window_ns{0.0};
};

enum class TriggerKind : std::uint8_t { analog_sum = 0, majority = 1, digital_sum = 2 };

// One trigger group: member pixels (indices into Pixels), and per member whether it must take
// part (required). A majority group fires when `multiplicity` members fire, including every
// required member; analog and digital sums use the members as summands.
struct TriggerGroup {
  std::vector<std::uint32_t> pixels;
  std::vector<std::uint8_t> required;
  std::uint32_t multiplicity{1};
  // Pre-summation (head[a,b] lists), majority and digital sum only.
  // Per member j, the pixels listed are summed with the member pixel (the head of member j):
  //   digital sum: the shaped samples are added to the member's own sample (the patch of member j);
  //   majority: the analog signals are added to the head's discriminator input, and the listed
  //   pixels have no discriminator.
  // Empty = no pre-summation in this group; otherwise one list per member (possibly empty).
  std::vector<std::vector<std::uint32_t>> presum_from;
};

struct Trigger {
  TriggerKind kind{TriggerKind::analog_sum};
  std::vector<TriggerGroup> groups;
  // Trigger-path pulse (peak 1) and its amplitude per mean photoelectron (analog paths).
  Curve pulse_shape;
  double amplitude{};
  // Threshold: mV for analog sum and discriminators, counts for the digital sum.
  double threshold{};
  // Clipping of each pixel signal before the sum (0 = none).
  double clipping{};
  // Discriminator output gate (ns) and hysteresis (same unit as threshold).
  double gate_length{};
  double hysteresis{};
  // Step of the trigger evaluation (ns). Majority and analog sum: one discriminator sub-bin,
  // (1 / sampling_rate) / 4 (four discriminator bins per FADC sample).
  double time_step{};
  // Delay added to the local trigger time (ns).
  double delay{};
  // Telescope skip cut (0 = off): an event with fewer photons entering the camera (sum of the
  // photon weights before detection) than min_photons, or with fewer primary photoelectrons than
  // min_photoelectrons, is skipped (see telescope.hpp, docs/camera/model.md).
  double min_photons{0.0};
  std::uint64_t min_photoelectrons{0};
  // Photo-electron list output (sim_telarray store_photoelectrons): a telescope event with at least
  // max(min_photoelectrons, store_photoelectrons) primary photo-electrons keeps its list (pixel and
  // time) for the EventIO output. -1: no list (default).
  std::int64_t store_photoelectrons{-1};

  // Optional parameters; the defaults (some active, see the defaults table in docs/camera/model.md)
  // apply when the key is absent.
  // Majority discriminator threshold = threshold * threshold_scale.
  double threshold_scale{1.0};
  // Discriminator time over threshold (ns) and integral of (signal - threshold) over it (mV ns).
  double time_over_threshold{0.0};
  double sigsum_over_threshold{0.0};
  // Strict gate: one output gate per over-threshold episode (negative gate length in the file).
  bool gate_strict{false};
  // Discriminator output amplitude (mV) and output rise and fall times (ns). Both rise and fall
  // zero selects the binary logic.
  double output_amplitude{0.0};
  double output_rise_time{0.0};
  double output_fall_time{0.0};
  // Majority group: offset of the multiplicity, -0.5 .. 0.5.
  double multiplicity_offset{-0.5};
  // Majority group: minimum time over threshold (ns) and minimum integral (mV ns) of the group.
  double min_time{0.0};
  double min_sigsum{0.0};
  // Analog sum shaping, sampled at time_step (empty = delta function) and its offset (ns).
  std::vector<double> asum_shape;
  double asum_offset{0.0};

  // Realized per-pixel discriminator values (realize_run; empty = nominal). Indexed by pixel.
  // Threshold offset in mV, added to threshold x threshold_scale; gate length and time over
  // threshold in ns, absolute values per pixel.
  std::vector<double> pixel_threshold_offset;
  std::vector<double> pixel_gate_length;
  std::vector<double> pixel_time_over_threshold;
  // Realized per-pixel trigger mask (1 = the pixel's discriminator cannot fire; analog and digital
  // sums still include it; empty = none).
  std::vector<std::uint8_t> pixel_trigger_disabled;
  // Majority amplitude mode: realized discriminator output amplitude per pixel (mV). It replaces
  // the nominal output_amplitude for that pixel (percent = 100 x value / output_amplitude). Empty =
  // nominal. Requires output_amplitude > 0.
  std::vector<double> pixel_output_amplitude;

  // Digital sum (all counts are FADC counts, all shifts are FADC
  // samples). Order of operations: docs/camera/model.md ("Digital sum").
  // Pedestal subtraction (the gain-0 pedestal, truncated to an integer) before shaping. On by
  // default: the sum then adds the signal above the pedestal, not the raw counts.
  bool dsum_pedsub{true};
  // Pre-clipping: clip each pixel after pedestal subtraction, before shaping (0 = none).
  std::int64_t dsum_pre_clipping{0};
  // Shaping: integer FIR taps applied to the FADC samples (empty = delta, no shaping).
  std::vector<std::int64_t> dsum_shape;
  // Shape offset in samples (centre of gravity of the shape).
  std::int64_t dsum_shape_offset{0};
  // Offset: ns, converted as (int)(dsum_offset x sampling_rate) samples.
  double dsum_offset{0.0};
  // Ignore-below: shaped samples below this value are set to 0 (0 = off). Takes precedence
  // over zero_clip.
  std::int64_t dsum_ignore_below{0};
  // Zero clip: > 0 sets negative shaped samples to 0 (when ignore_below is 0); < 0 clamps
  // pre-summed patch sums at 0 (presum path).
  std::int64_t dsum_zero_clip{0};
  // Prescale {numerator, denominator}: shaped samples times numerator, divided by
  // denominator (integer, truncated toward zero). Equal entries = inactive.
  std::array<std::int64_t, 2> dsum_prescale{1, 1};
  // Presum shift: right bit shift of pre-summed patch sums (or of single pixels without
  // pre-summation). 0 = none.
  std::int64_t dsum_presum_shift{0};
  // Presum max: upper limit of pre-summed patch sums before the shift (0 = no limit).
  std::int64_t dsum_presum_max{0};
};

// Telescope optics (optional section `optics`, docs/camera/model.md): the nominal focal length and
// the effective focal length, both in m. The effective focal length is 0 when unknown; otherwise it
// lies in [0.9, 1.25] x focal_length; an implausible value is reset to zero. The EventIO camera
// settings take them (flen and eff_flen).
struct Optics {
  double focal_length{};
  double effective_focal_length{};
};

// Orientation of the pixel positions, normals and pixel_rotation in the model file. sim_telarray
// (the absent key): the orientation sim_telarray uses. T: the telescope-aligned orientation, in
// which a dual-mirror camera is the sim_telarray orientation rotated by 180 deg about x: y, z, ny,
// nz and pixel_rotation negated, nx unchanged (the T normal points to -z). A single-mirror camera
// is the same in both. The EventIO writer converts T with mirror class 2 back to sim_telarray
// before writing.
enum class PixelFrame : std::uint8_t { sim_telarray = 0, T = 1 };

struct CameraModel {
  std::string name;
  PixelShape pixel_shape{PixelShape::hexagon};
  double pixel_size{};
  double pixel_rotation{};
  // Absent in the file = sim_telarray.
  PixelFrame pixel_frame{PixelFrame::sim_telarray};
  // Mirror class of the telescope (1 single, 2 dual mirror). Required if and only if pixel_frame
  // is T; absent (nullopt) otherwise.
  std::optional<std::uint8_t> mirror_class;
  Pixels pixels;
  Detection detection;
  SinglePe spe;
  Electronics electronics;
  Trigger trigger;
  // Channel variations (variations.hpp). Absent in the schema = no variation.
  Variations variations;
  // Telescope optics (see Optics). Absent in the schema = not given.
  std::optional<Optics> optics;

  // Throws std::invalid_argument for missing, inconsistent or non-physical values.
  void validate() const;
};

inline void CameraModel::validate() const {
  const auto fail = [this](const std::string &what) {
    throw std::invalid_argument("camera model '" + name + "': " + what);
  };
  const std::size_t n = pixels.size();
  if (n == 0) {
    fail("no pixels");
  }
  const auto check_size = [&](std::size_t size, const char *column) {
    if (size != n) {
      fail(std::string("pixel column ") + column + " needs one value per pixel");
    }
  };
  check_size(pixels.y.size(), "y");
  check_size(pixels.z.size(), "z");
  check_size(pixels.nx.size(), "nx");
  check_size(pixels.ny.size(), "ny");
  check_size(pixels.nz.size(), "nz");
  check_size(pixels.id.size(), "id");
  check_size(pixels.module.size(), "module");
  check_size(pixels.enabled.size(), "enabled");
  check_size(pixels.qe_scale.size(), "qe_scale");
  check_size(pixels.gain_scale.size(), "gain_scale");
  check_size(pixels.nsb_rate.size(), "nsb_rate");
  check_size(pixels.time_offset.size(), "time_offset");
  if (n > static_cast<std::size_t>(max_pixel) + 1) {
    fail("a camera has at most " + std::to_string(max_pixel + 1) +
         " pixels (the random-number identity holds 16 bits of pixel index), not " +
         std::to_string(n));
  }
  for (std::size_t i = 0; i < n; ++i) {
    const double norm =
        pixels.nx[i] * pixels.nx[i] + pixels.ny[i] * pixels.ny[i] + pixels.nz[i] * pixels.nz[i];
    if (!std::isfinite(pixels.x[i]) || !std::isfinite(pixels.y[i]) || !std::isfinite(pixels.z[i]) ||
        !(std::abs(norm - 1.0) <= 1e-9)) {
      fail("pixel " + std::to_string(i) + " needs a finite position and a unit normal");
    }
    if (!(pixels.qe_scale[i] >= 0.0) || !(pixels.gain_scale[i] >= 0.0) ||
        !(pixels.nsb_rate[i] >= 0.0) || !std::isfinite(pixels.time_offset[i])) {
      fail("pixel " + std::to_string(i) + " has a negative or non-finite scale, rate or offset");
    }
  }
  if (!(pixel_size > 0.0) || !std::isfinite(pixel_rotation)) {
    fail("pixel_size must be > 0 and pixel_rotation finite");
  }
  if (pixel_frame == PixelFrame::T && !mirror_class) {
    fail("pixel_frame \"T\" needs mirror_class (1 or 2)");
  }
  if (pixel_frame == PixelFrame::sim_telarray && mirror_class) {
    fail("mirror_class is given with pixel_frame \"sim_telarray\" (it is only used with \"T\")");
  }
  if (mirror_class && *mirror_class != 1 && *mirror_class != 2) {
    fail("mirror_class expected 1 or 2, not " + std::to_string(*mirror_class));
  }
  // In the T frame the light travels along +z (mirror class 1) or -z (mirror class 2), and a pixel
  // normal points along the light (cos(incidence) = d . n). A normal with the other sign of nz
  // would count every photon as a back-side hit, so it is rejected.
  if (pixel_frame == PixelFrame::T && mirror_class) {
    const bool dual = *mirror_class == 2;
    for (std::size_t i = 0; i < n; ++i) {
      if (dual ? !(pixels.nz[i] < 0.0) : !(pixels.nz[i] > 0.0)) {
        fail("pixel " + std::to_string(i) + ": pixel_frame \"T\" with mirror_class " +
             std::to_string(*mirror_class) + " needs nz " +
             (dual ? "< 0 (light travels along -z)" : "> 0 (light travels along +z)"));
      }
    }
  }
  detection.quantum_efficiency.validate("detection.quantum_efficiency");
  if (!detection.filter.u.empty()) {
    detection.filter.validate("detection.filter");
  }
  if (!detection.light_guide.x.empty()) {
    detection.light_guide.validate("detection.light_guide");
  }
  if (!(detection.collection_efficiency >= 0.0 && detection.collection_efficiency <= 1.0)) {
    fail("detection.collection_efficiency must be in [0, 1]");
  }
  if (!(detection.camera_transmission > 0.0 && detection.camera_transmission <= 1.0)) {
    fail("detection.camera_transmission must be in (0, 1]");
  }
  spe.amplitude_pdf.validate("spe.amplitude_pdf");
  if (!spe.amplitude_pdf_nsb.x.empty()) {
    spe.amplitude_pdf_nsb.validate("spe.amplitude_pdf_nsb");
  }
  if (!(spe.time_jitter >= 0.0)) {
    fail("spe.time_jitter must be >= 0");
  }
  const Electronics &e = electronics;
  if (!(e.sampling_rate > 0.0) || e.n_samples == 0 || !(e.analog_step > 0.0) ||
      !(e.trace_length > 0.0) || !std::isfinite(e.trace_start) ||
      !std::isfinite(e.readout_offset)) {
    fail("electronics needs sampling_rate, n_samples, analog_step, trace_length > 0");
  }
  if (e.gains.empty()) {
    fail("electronics needs at least one gain channel");
  }
  // The readout window lies in the trace, so a readout longer than the trace cannot be represented.
  if (static_cast<double>(e.n_samples) > std::floor(e.trace_length * e.sampling_rate + 1e-9)) {
    fail("electronics.n_samples must not exceed trace_length x sampling_rate (the readout window "
         "lies in the trace)");
  }
  if (!std::isfinite(e.trigger_path_offset)) {
    fail("electronics.trigger_path_offset must be finite");
  }
  if (!std::isfinite(e.photon_delay)) {
    fail("electronics.photon_delay must be finite");
  }
  if (e.saturation_grouping_window_ns != 0.0 && (!(e.saturation_grouping_window_ns > 0.0) ||
                                                 !std::isfinite(e.saturation_grouping_window_ns))) {
    fail("electronics.saturation_grouping_window_ns must be finite and > 0 when specified");
  }
  // The trace length in FADC bins enters the time origin.
  const double bins = e.trace_length * e.sampling_rate;
  if (!(std::abs(bins - std::round(bins)) <= 1e-6 * std::max(1.0, bins)) || !(bins >= 1.0)) {
    fail(
        "electronics.trace_length x sampling_rate must be a whole number of FADC bins (1 or more)");
  }
  for (const double v : e.nsb_autoscale_airmass) {
    if (!std::isfinite(v)) {
      fail("electronics.nsb_autoscale_airmass must be finite");
    }
  }
  if (e.pixel_current.active) {
    const PixelCurrentLimit &c = e.pixel_current;
    if (!(c.limit_ua > 0.0) || !(c.pm_gain > 0.0) || !(c.spe_norm > 0.0) ||
        !(c.elementary_charge_c > 0.0) || !std::isfinite(c.limit_ua) || !std::isfinite(c.pm_gain) ||
        !std::isfinite(c.spe_norm) || !std::isfinite(c.elementary_charge_c)) {
      fail("electronics.pixel_current needs finite limit_ua, pm_gain, spe_norm and "
           "elementary_charge_c, all > 0");
    }
  }
  for (std::size_t g = 0; g < e.gains.size(); ++g) {
    const GainChannel &c = e.gains[g];
    if (c.saturation_grouping_window_ns != 0.0) {
      if (e.saturation_grouping_window_ns != 0.0)
        fail("cannot combine shared and gain-specific saturation_grouping_window_ns");
      if (!std::isfinite(c.saturation_grouping_window_ns) || c.saturation_grouping_window_ns < 0)
        fail("electronics.gains[" + std::to_string(g) +
             "].saturation_grouping_window_ns must be finite and positive");
    }
    c.pulse_shape.validate("electronics.gains[" + std::to_string(g) + "].pulse_shape");
    if (!c.response_templates.empty()) {
      const std::string where = "electronics.gains[" + std::to_string(g) + "].response_templates";
      if (c.response_templates.size() < 2) {
        fail(where + " needs at least two templates");
      }
      const Curve &grid = c.response_templates.front().pulse_shape;
      for (std::size_t r = 0; r < c.response_templates.size(); ++r) {
        const ResponseTemplate &response = c.response_templates[r];
        const std::string item = where + "[" + std::to_string(r) + "]";
        if (!(response.intensity > 0.0) || !std::isfinite(response.intensity) ||
            (r > 0 && !(response.intensity > c.response_templates[r - 1].intensity))) {
          fail(item + ".intensity must be finite, positive and strictly increasing");
        }
        response.pulse_shape.validate(item + ".pulse_shape");
        if (response.pulse_shape.x.size() < 3) {
          fail(item + ".pulse_shape needs at least three points");
        }
        if (response.pulse_shape.x != grid.x) {
          fail(where + " pulse shapes must use the same time grid");
        }
        if (!(*std::max_element(response.pulse_shape.y.begin(), response.pulse_shape.y.end()) >
              0.0)) {
          fail(item + ".pulse_shape must have a positive peak");
        }
      }
      if (detection.pixel_cells != 0) {
        fail(where + " cannot be combined with detection.pixel_cells");
      }
    }
    if (!(c.amplitude > 0.0) || !(c.noise >= 0.0) || !(c.max_signal > 0.0) ||
        !std::isfinite(c.pedestal)) {
      fail("gain channel " + std::to_string(g) +
           " needs amplitude > 0, noise >= 0, max_signal > 0");
    }
  }
  if (!pixels.pedestal_offset.empty() && pixels.pedestal_offset.size() != e.gains.size()) {
    fail("pixels.pedestal_offset needs one list per gain channel or none");
  }
  if (!pixels.pedestal_calibration_offset.empty() &&
      pixels.pedestal_calibration_offset.size() != e.gains.size()) {
    fail("pixels.pedestal_calibration_offset needs one list per gain channel or none");
  }
  if (!pixels.sensitivity.empty() && pixels.sensitivity.size() != e.gains.size()) {
    fail("pixels.sensitivity needs one list per gain channel or none");
  }
  for (const auto &column : pixels.pedestal_calibration_offset) {
    if (!column.empty() && column.size() != n) {
      fail("pixels.pedestal_calibration_offset needs one value per pixel");
    }
    for (double value : column) {
      if (!std::isfinite(value)) {
        fail("pixels.pedestal_calibration_offset must be finite");
      }
    }
  }
  for (const auto &column : pixels.pedestal_offset) {
    if (!column.empty() && column.size() != n) {
      fail("pixels.pedestal_offset needs one value per pixel");
    }
    for (const double v : column) {
      if (!std::isfinite(v)) {
        fail("pixels.pedestal_offset must be finite");
      }
    }
  }
  for (const auto &column : pixels.sensitivity) {
    if (!column.empty() && column.size() != n) {
      fail("pixels.sensitivity needs one value per pixel");
    }
    for (const double v : column) {
      if (!(v > 0.0) || !std::isfinite(v)) {
        fail("pixels.sensitivity must be finite and > 0");
      }
    }
  }
  if (!pixels.readout_gain_correction.empty() &&
      pixels.readout_gain_correction.size() != e.gains.size()) {
    fail("pixels.readout_gain_correction needs one list per gain channel or none");
  }
  for (const auto &column : pixels.readout_gain_correction) {
    if (!column.empty() && column.size() != n) {
      fail("pixels.readout_gain_correction needs one value per pixel");
    }
    for (const double value : column) {
      if (!(value > 0.0) || !std::isfinite(value)) {
        fail("pixels.readout_gain_correction must be finite and > 0");
      }
    }
  }
  variations.validate(e.gains.size());
  if (optics) {
    const double f = optics->focal_length;
    const double eff = optics->effective_focal_length;
    if (!(f > 0.0) || !std::isfinite(f)) {
      fail("optics.focal_length must be a finite length > 0 (m)");
    }
    if (!std::isfinite(eff) || (eff != 0.0 && (eff < 0.9 * f || eff > 1.25 * f))) {
      fail("optics.effective_focal_length must be 0 (unknown) or in [0.9, 1.25] x focal_length");
    }
  }
  if (trigger.kind == TriggerKind::digital_sum && e.trigger_path_offset != 0.0) {
    fail("electronics.trigger_path_offset applies to the discriminator paths, not to digital sums");
  }
  const Trigger &t = trigger;
  if (t.groups.empty()) {
    fail("trigger needs at least one group");
  }
  for (std::size_t g = 0; g < t.groups.size(); ++g) {
    const TriggerGroup &group = t.groups[g];
    if (group.pixels.empty() || group.required.size() != group.pixels.size()) {
      fail("trigger group " + std::to_string(g) + " needs members and one required flag each");
    }
    for (const std::uint32_t p : group.pixels) {
      if (p >= n) {
        fail("trigger group " + std::to_string(g) + " refers to a pixel outside the camera");
      }
    }
    if (t.kind == TriggerKind::majority &&
        (group.multiplicity == 0 || group.multiplicity > group.pixels.size())) {
      fail("majority group " + std::to_string(g) + " needs 1 <= multiplicity <= members");
    }
  }
  if (!(t.min_photons >= 0.0) || !std::isfinite(t.min_photons)) {
    fail("trigger.min_photons must be finite and >= 0 (0 = no skip)");
  }
  if (!(t.time_step > 0.0) || !std::isfinite(t.time_step) || !std::isfinite(t.threshold) ||
      !(t.clipping >= 0.0) || !std::isfinite(t.clipping) || !(t.gate_length >= 0.0) ||
      !std::isfinite(t.gate_length) || !(t.hysteresis >= 0.0) || !std::isfinite(t.hysteresis) ||
      !std::isfinite(t.delay)) {
    fail("trigger needs time_step > 0 and finite, non-negative clipping, gate and hysteresis");
  }
  for (const double value : {t.time_over_threshold, t.sigsum_over_threshold, t.output_amplitude,
                             t.output_rise_time, t.output_fall_time, t.min_time, t.min_sigsum}) {
    if (!std::isfinite(value)) {
      fail("trigger time, sigsum, output and group minima, rise and fall must be finite");
    }
  }
  if (!(t.threshold_scale > 0.0) || !std::isfinite(t.threshold_scale) ||
      !(t.multiplicity_offset >= -0.5 && t.multiplicity_offset <= 0.5) ||
      !(t.time_over_threshold >= 0.0) || !(t.sigsum_over_threshold >= 0.0) ||
      !(t.output_amplitude >= 0.0) || !(t.output_rise_time >= 0.0) ||
      !(t.output_fall_time >= 0.0) || !(t.min_time >= 0.0) || !(t.min_sigsum >= 0.0) ||
      !std::isfinite(t.asum_offset)) {
    fail("trigger threshold_scale > 0; multiplicity_offset in [-0.5, 0.5]; time, sigsum, output "
         "and group minima, rise and fall >= 0; asum_offset finite");
  }
  for (const double v : t.asum_shape) {
    if (!std::isfinite(v)) {
      fail("trigger asum_shape must be finite");
    }
  }
  if (t.kind == TriggerKind::majority || t.kind == TriggerKind::analog_sum) {
    // The discriminator input is evaluated on sub-bins of one FADC sample.
    const double sub_bins = (1.0 / electronics.sampling_rate) / t.time_step;
    if (std::abs(sub_bins - disc_bits_per_bin) > 1e-6) {
      fail("analog and majority triggers need time_step = 1 / (4 x sampling_rate)");
    }
  }
  if (t.kind != TriggerKind::digital_sum) {
    t.pulse_shape.validate("trigger.pulse_shape");
    if (!(t.amplitude > 0.0) || !std::isfinite(t.amplitude)) {
      fail("analog trigger paths need amplitude > 0");
    }
  }
  const auto check_pixel_values = [&](const std::vector<double> &values, const char *name,
                                      bool non_negative) {
    if (!values.empty() && values.size() != n) {
      fail(std::string("trigger ") + name + " needs one value per pixel");
    }
    for (const double v : values) {
      if (!std::isfinite(v) || (non_negative && !(v >= 0.0))) {
        fail(std::string("trigger ") + name + " must be finite and non-negative");
      }
    }
  };
  check_pixel_values(t.pixel_threshold_offset, "pixel_threshold_offset", false);
  check_pixel_values(t.pixel_gate_length, "pixel_gate_length", true);
  check_pixel_values(t.pixel_time_over_threshold, "pixel_time_over_threshold", true);

  if (!t.pixel_trigger_disabled.empty() && t.pixel_trigger_disabled.size() != n) {
    fail("trigger pixel_trigger_disabled needs one value per pixel");
  }
  for (const std::uint8_t v : t.pixel_trigger_disabled) {
    if (v > 1) {
      fail("trigger pixel_trigger_disabled must be 0 or 1");
    }
  }
  if (!t.pixel_output_amplitude.empty()) {
    if (t.pixel_output_amplitude.size() != n) {
      fail("trigger pixel_output_amplitude needs one value per pixel");
    }
    if (t.kind != TriggerKind::majority || !(t.output_amplitude > 0.0)) {
      fail("trigger pixel_output_amplitude needs a majority trigger with output_amplitude > 0");
    }
    for (const double v : t.pixel_output_amplitude) {
      if (!std::isfinite(v) || !(v >= 0.0)) {
        fail("trigger pixel_output_amplitude must be finite and non-negative");
      }
    }
  }

  bool any_presum = false;
  for (std::size_t g = 0; g < t.groups.size(); ++g) {
    const TriggerGroup &group = t.groups[g];
    if (group.presum_from.empty()) {
      continue;
    }
    any_presum = true;
    const std::string where = "trigger group " + std::to_string(g);
    if (t.kind == TriggerKind::analog_sum) {
      // Pre-summation is rejected outside the majority and digital sum kinds.
      fail(where + " has pre-summation, which is supported for majority and digital sum "
                   "triggers only");
    }
    if (group.presum_from.size() != group.pixels.size()) {
      fail(where + " needs one pre-summation list per member");
    }
    for (const auto &list : group.presum_from) {
      for (const std::uint32_t p : list) {
        if (p >= n) {
          fail(where + " pre-sums a pixel outside the camera");
        }
      }
    }
  }
  // Majority pre-summation: a source pixel feeds one head pixel for the whole camera, and there is
  // no chained pre-summation (a head cannot be a source, a source cannot be a member). Conflicting
  // assignments are rejected.
  if (any_presum && t.kind == TriggerKind::majority) {
    std::vector<std::int64_t> head_of(n, -1);
    for (std::size_t g = 0; g < t.groups.size(); ++g) {
      const TriggerGroup &group = t.groups[g];
      for (std::size_t j = 0; j < group.presum_from.size(); ++j) {
        const std::uint32_t head = group.pixels[j];
        for (const std::uint32_t q : group.presum_from[j]) {
          if (q == head) {
            fail("trigger group " + std::to_string(g) + " pre-sums member pixel " +
                 std::to_string(head) + " into itself");
          }
          if (head_of[q] >= 0 && head_of[q] != static_cast<std::int64_t>(head)) {
            fail("pixel " + std::to_string(q) + " is pre-summed into two member pixels (" +
                 std::to_string(head_of[q]) + " and " + std::to_string(head) + ")");
          }
          head_of[q] = static_cast<std::int64_t>(head);
        }
      }
    }
    for (std::size_t g = 0; g < t.groups.size(); ++g) {
      for (const std::uint32_t p : t.groups[g].pixels) {
        if (head_of[p] >= 0) {
          fail("pixel " + std::to_string(p) +
               " is a member and a pre-summed pixel (trigger group " + std::to_string(g) + ")");
        }
      }
    }
  }

  // Digital sum parameters (integer arithmetic). The threshold and clipping must be integers as
  // well.
  if (t.kind == TriggerKind::digital_sum) {
    const auto is_count = [](double v) { return std::abs(v - std::round(v)) <= 1e-9; };
    if (!is_count(t.threshold) || !is_count(t.clipping)) {
      fail("digital sum threshold and clipping must be integer FADC counts");
    }
    if (t.dsum_pre_clipping < 0 || t.dsum_ignore_below < 0 || t.dsum_presum_shift < 0 ||
        t.dsum_presum_max < 0) {
      fail("digital sum pre_clipping, ignore_below, presum_shift and presum_max must be >= 0");
    }
    if (t.dsum_prescale[0] < 0 || t.dsum_prescale[1] < 0 ||
        (t.dsum_prescale[0] != t.dsum_prescale[1] && t.dsum_prescale[1] == 0)) {
      fail("digital sum prescale needs non-negative entries and a non-zero denominator");
    }
    if (!std::isfinite(t.dsum_offset)) {
      fail("digital sum offset must be finite");
    }
    if (t.dsum_shape.size() > 65536) {
      fail("digital sum shape has more than 65536 taps");
    }
    for (const std::int64_t tap : t.dsum_shape) {
      if (tap < -(std::int64_t{1} << 20) || tap > (std::int64_t{1} << 20)) {
        fail("digital sum shape taps must be integers with |tap| <= 2^20");
      }
    }
  } else if (t.dsum_pre_clipping != 0 || !t.dsum_shape.empty() || t.dsum_shape_offset != 0 ||
             t.dsum_offset != 0.0 || t.dsum_ignore_below != 0 || t.dsum_zero_clip != 0 ||
             t.dsum_prescale[0] != t.dsum_prescale[1] || t.dsum_presum_shift != 0 ||
             t.dsum_presum_max != 0 || !t.dsum_pedsub) {
    fail("digital sum parameters are set for a trigger kind that is not digital_sum");
  }
}

// Effective NSB photoelectron rate of pixel p (GHz): the nightsky rate of the model times the
// collection efficiency of the detection times the pixel QE scale.
// The model's nsb_rate already includes the QE (averaged over the NSB spectrum); it is the rate
// before the collection efficiency and the relative QE qe_scale. realize_run changes qe_scale
// (the QE draw), so the realized rate follows it without a second factor.
[[nodiscard]] inline double pixel_nsb_rate(const CameraModel &m, std::size_t p) {
  return m.pixels.nsb_rate[p] * m.detection.collection_efficiency * m.pixels.qe_scale[p];
}

// Whether the zenith auto-scale of the NSB is active (electronics.nsb_autoscale_airmass[0] != 0).
[[nodiscard]] inline bool nsb_autoscale_active(const CameraModel &m) {
  return m.electronics.nsb_autoscale_airmass[0] != 0.0;
}

// NSB scale of the zenith auto-scale for a
// telescope zenith angle z (rad, 0 to pi/2): airmass X = (1 - 0.96 sin^2 z)^(-1/2), scale =
// ((1 - a) + a X) exp(-e (X - 1)) with [a, e] = nsb_autoscale_airmass. Returns 1 when inactive.
[[nodiscard]] inline double nsb_autoscale(const CameraModel &m, double zenith_rad) {
  if (!nsb_autoscale_active(m)) {
    return 1.0;
  }
  if (!std::isfinite(zenith_rad) || zenith_rad < 0.0 || zenith_rad > 1.5707963267948966) {
    throw std::invalid_argument("nsb_autoscale: zenith must be from 0 to pi/2 rad");
  }
  const double s = std::sin(zenith_rad);
  const double airmass = std::pow(1.0 - 0.96 * s * s, -0.5);
  const double a = m.electronics.nsb_autoscale_airmass[0];
  const double e = m.electronics.nsb_autoscale_airmass[1];
  return ((1.0 - a) + a * airmass) * std::exp(-e * (airmass - 1.0));
}

} // namespace obdeect::camera
