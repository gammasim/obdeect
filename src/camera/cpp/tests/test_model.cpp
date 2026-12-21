#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/curve.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <set>
#include <stdexcept>

using namespace obdeect::camera;

namespace {

using Edit = std::function<void(CameraModel &)>;

constexpr double inf = std::numeric_limits<double>::infinity();
constexpr double nan = std::numeric_limits<double>::quiet_NaN();

double up(double x) { return std::nextafter(x, inf); }
double down(double x) { return std::nextafter(x, -inf); }

CameraModel edited(const Edit &edit, const CameraModel &base = camera_fixtures::hex7()) {
  CameraModel m = base;
  edit(m);
  return m;
}

// True if the edited model validates; an unexpected rejection is reported.
bool accepted(const Edit &edit, const CameraModel &base = camera_fixtures::hex7()) {
  try {
    edited(edit, base).validate();
    return true;
  } catch (const std::exception &error) {
    std::fprintf(stderr, "accepted: unexpected rejection: %s\n", error.what());
  }
  return false;
}

bool rejected(const Edit &edit, const char *fragment,
              const CameraModel &base = camera_fixtures::hex7()) {
  const CameraModel m = edited(edit, base);
  return throws_with([&] { m.validate(); }, fragment);
}

CameraModel digital_sum_model() {
  CameraModel m = camera_fixtures::hex7();
  m.trigger.kind = TriggerKind::digital_sum;
  m.trigger.threshold = 20.0;
  m.trigger.clipping = 0.0;
  m.validate();
  return m;
}

CameraModel majority_model() {
  CameraModel m = camera_fixtures::hex7();
  m.trigger.kind = TriggerKind::majority;
  m.validate();
  return m;
}

// Every validated limit of the camera model at its exact edge: the limit itself is accepted or
// rejected as documented, and the next representable value on the other side is the opposite.
void validation_edges() {
  // Pixels: a unit normal to within 1e-9 in |n|^2; scales, rates and gains are >= 0.
  CHECK(accepted([](CameraModel &m) { m.pixels.nz[0] = 1.0 + 4e-10; }));
  CHECK(rejected([](CameraModel &m) { m.pixels.nz[0] = 1.0 + 6e-10; }, "unit normal"));
  CHECK(rejected([](CameraModel &m) { m.pixels.x[3] = inf; }, "pixel 3"));
  CHECK(rejected([](CameraModel &m) { m.pixels.y[3] = nan; }, "pixel 3"));
  CHECK(rejected([](CameraModel &m) { m.pixels.z[3] = inf; }, "pixel 3"));
  for (auto column : {&Pixels::qe_scale, &Pixels::gain_scale, &Pixels::nsb_rate}) {
    CHECK(accepted([&](CameraModel &m) { (m.pixels.*column)[2] = 0.0; }));
    CHECK(rejected([&](CameraModel &m) { (m.pixels.*column)[2] = down(0.0); }, "pixel 2"));
    CHECK(rejected([&](CameraModel &m) { (m.pixels.*column)[2] = nan; }, "pixel 2"));
  }
  CHECK(accepted([](CameraModel &m) { m.pixels.time_offset[2] = -1e3; }));
  CHECK(rejected([](CameraModel &m) { m.pixels.time_offset[2] = inf; }, "pixel 2"));
  const auto short_column = [](auto column) {
    return rejected([=](CameraModel &m) { (m.pixels.*column).pop_back(); }, "one value per pixel");
  };
  CHECK(short_column(&Pixels::x));
  CHECK(short_column(&Pixels::nx));
  CHECK(short_column(&Pixels::id));
  CHECK(short_column(&Pixels::module));
  CHECK(short_column(&Pixels::enabled));
  CHECK(short_column(&Pixels::time_offset));
  CHECK(rejected([](CameraModel &m) { m = CameraModel{}; }, "no pixels"));
  CHECK(accepted([](CameraModel &m) { m.pixel_size = std::numeric_limits<double>::min(); }));
  CHECK(rejected([](CameraModel &m) { m.pixel_size = 0.0; }, "pixel_size"));
  CHECK(rejected([](CameraModel &m) { m.pixel_rotation = inf; }, "pixel_rotation"));

  // Pixel frame and mirror class: the T frame needs the class and the sign of nz that follows it.
  const auto in_t_frame = [](CameraModel &m, std::uint8_t mirror_class, double nz) {
    m.pixel_frame = PixelFrame::T;
    m.mirror_class = mirror_class;
    for (double &v : m.pixels.nz)
      v = nz;
  };
  CHECK(rejected([](CameraModel &m) { m.pixel_frame = PixelFrame::T; }, "needs mirror_class"));
  CHECK(rejected([](CameraModel &m) { m.mirror_class = 1; }, "only used with"));
  CHECK(accepted([&](CameraModel &m) { in_t_frame(m, 1, 1.0); }));
  CHECK(accepted([&](CameraModel &m) { in_t_frame(m, 2, -1.0); }));
  CHECK(rejected([&](CameraModel &m) { in_t_frame(m, 2, 1.0); }, "needs nz < 0"));
  CHECK(rejected([&](CameraModel &m) { in_t_frame(m, 1, -1.0); }, "needs nz > 0"));
  CHECK(rejected(
      [&](CameraModel &m) {
        in_t_frame(m, 1, 1.0);
        m.pixels.nx[4] = 1.0; // nz = 0 is not on the light side either
        m.pixels.nz[4] = 0.0;
      },
      "pixel 4"));
  CHECK(rejected(
      [&](CameraModel &m) {
        in_t_frame(m, 2, -1.0);
        m.pixels.nx[5] = 1.0;
        m.pixels.nz[5] = 0.0;
      },
      "pixel 5"));
  CHECK(rejected([&](CameraModel &m) { in_t_frame(m, 3, 1.0); }, "expected 1 or 2"));
  CHECK(rejected([&](CameraModel &m) { in_t_frame(m, 0, 1.0); }, "expected 1 or 2"));

  // Detection and single photoelectron: efficiencies in [0, 1] or (0, 1], jitter >= 0.
  CHECK(accepted([](CameraModel &m) { m.detection.collection_efficiency = 0.0; }));
  CHECK(accepted([](CameraModel &m) { m.detection.collection_efficiency = 1.0; }));
  CHECK(rejected([](CameraModel &m) { m.detection.collection_efficiency = up(1.0); },
                 "collection_efficiency"));
  CHECK(rejected([](CameraModel &m) { m.detection.collection_efficiency = down(0.0); },
                 "collection_efficiency"));
  CHECK(accepted([](CameraModel &m) { m.detection.camera_transmission = 1.0; }));
  CHECK(accepted([](CameraModel &m) { m.detection.camera_transmission = down(0.0) + 1e-300; }));
  CHECK(rejected([](CameraModel &m) { m.detection.camera_transmission = 0.0; },
                 "camera_transmission"));
  CHECK(rejected([](CameraModel &m) { m.detection.camera_transmission = up(1.0); },
                 "camera_transmission"));
  CHECK(rejected([](CameraModel &m) { m.spe.time_jitter = down(0.0); }, "time_jitter"));
  CHECK(rejected([](CameraModel &m) { m.spe.time_jitter = nan; }, "time_jitter"));
  CHECK(accepted([](CameraModel &m) { m.spe.time_jitter = 0.0; }));

  // Electronics: positive rates and steps; the readout window lies in a trace of a whole number
  // of FADC bins.
  CHECK(rejected([](CameraModel &m) { m.electronics.sampling_rate = 0.0; }, "electronics needs"));
  CHECK(rejected([](CameraModel &m) { m.electronics.n_samples = 0; }, "electronics needs"));
  CHECK(rejected([](CameraModel &m) { m.electronics.analog_step = 0.0; }, "electronics needs"));
  CHECK(rejected([](CameraModel &m) { m.electronics.trace_length = 0.0; }, "electronics needs"));
  CHECK(rejected([](CameraModel &m) { m.electronics.trace_start = inf; }, "electronics needs"));
  CHECK(rejected([](CameraModel &m) { m.electronics.readout_offset = nan; }, "electronics needs"));
  CHECK(accepted([](CameraModel &m) { m.electronics.n_samples = 120; })); // the whole trace
  CHECK(rejected([](CameraModel &m) { m.electronics.n_samples = 121; }, "must not exceed"));
  CHECK(accepted([](CameraModel &m) {
    m.electronics.n_samples = 40;
    m.electronics.trace_length = 40.0 - 1e-10; // rounding of a whole number of bins
  }));
  CHECK(rejected(
      [](CameraModel &m) {
        m.electronics.n_samples = 40;
        m.electronics.trace_length = 40.0 - 1e-8;
      },
      "must not exceed"));
  CHECK(accepted([](CameraModel &m) { m.electronics.trace_length = 120.0 + 1e-7; }));
  CHECK(rejected([](CameraModel &m) { m.electronics.trace_length = 120.0 + 1e-3; },
                 "whole number of FADC bins"));
  CHECK(rejected([](CameraModel &m) { m.electronics.trace_length = 120.5; },
                 "whole number of FADC bins"));
  CHECK(accepted([](CameraModel &m) { // one bin is the smallest trace
    m.electronics.n_samples = 1;
    m.electronics.trace_length = 1.0;
  }));
  CHECK(rejected([](CameraModel &m) { m.electronics.trigger_path_offset = inf; },
                 "trigger_path_offset"));
  CHECK(rejected([](CameraModel &m) { m.electronics.photon_delay = nan; }, "photon_delay"));
  CHECK(accepted([](CameraModel &m) { m.electronics.photon_delay = -5.0; }));
  CHECK(rejected([](CameraModel &m) { m.electronics.nsb_autoscale_airmass = {0.5, inf}; },
                 "nsb_autoscale_airmass"));
  CHECK(rejected([](CameraModel &m) { m.electronics.nsb_autoscale_airmass = {nan, 0.0}; },
                 "nsb_autoscale_airmass"));
  CHECK(rejected([](CameraModel &m) { m.electronics.gains.clear(); }, "at least one gain"));

  // The pixel-current limit is only checked when active, and then every entry must be > 0.
  CHECK(accepted([](CameraModel &m) { m.electronics.pixel_current = {.active = false}; }));
  for (double PixelCurrentLimit::*field :
       {&PixelCurrentLimit::limit_ua, &PixelCurrentLimit::pm_gain, &PixelCurrentLimit::spe_norm,
        &PixelCurrentLimit::elementary_charge_c}) {
    const auto with = [&](double value) {
      return [=](CameraModel &m) {
        m.electronics.pixel_current = {.active = true,
                                       .limit_ua = 1.0,
                                       .pm_gain = 1.0,
                                       .spe_norm = 1.0,
                                       .elementary_charge_c = 1.0};
        m.electronics.pixel_current.*field = value;
      };
    };
    CHECK(accepted(with(1e-300)));
    CHECK(rejected(with(0.0), "pixel_current"));
    CHECK(rejected(with(-1.0), "pixel_current"));
    CHECK(rejected(with(inf), "pixel_current"));
  }

  // Gain channels: amplitude and saturation > 0, noise >= 0, finite pedestal.
  CHECK(rejected([](CameraModel &m) { m.electronics.gains[1].amplitude = 0.0; }, "channel 1"));
  CHECK(rejected([](CameraModel &m) { m.electronics.gains[1].max_signal = 0.0; }, "channel 1"));
  CHECK(rejected([](CameraModel &m) { m.electronics.gains[1].noise = down(0.0); }, "channel 1"));
  CHECK(accepted([](CameraModel &m) { m.electronics.gains[1].noise = 0.0; }));
  CHECK(rejected([](CameraModel &m) { m.electronics.gains[1].pedestal = inf; }, "channel 1"));
  CHECK(accepted([](CameraModel &m) { m.electronics.gains[1].pedestal = -3.0; }));
  CHECK(accepted([](CameraModel &m) { m.electronics.gains[1].amplitude = 1e-300; }));

  // Per-pixel lists: one list per gain channel (or none), one value per pixel (or none).
  CHECK(accepted([](CameraModel &m) {
    m.pixels.pedestal_offset = {std::vector<double>(7, -1.0), {}};
    m.pixels.pedestal_calibration_offset = {{}, std::vector<double>(7, 2.0)};
  }));
  CHECK(rejected([](CameraModel &m) { m.pixels.pedestal_offset = {std::vector<double>(7)}; },
                 "pedestal_offset needs one list per gain"));
  CHECK(rejected(
      [](CameraModel &m) { m.pixels.pedestal_calibration_offset = {std::vector<double>(7)}; },
      "pedestal_calibration_offset needs one list per gain"));
  CHECK(rejected([](CameraModel &m) { m.pixels.sensitivity = {std::vector<double>(7, 1.0)}; },
                 "sensitivity needs one list per gain"));
  CHECK(rejected(
      [](CameraModel &m) { m.pixels.readout_gain_correction = {std::vector<double>(7, 1.0)}; },
      "readout_gain_correction needs one list per gain"));
  CHECK(rejected([](CameraModel &m) { m.pixels.pedestal_offset = {std::vector<double>(6), {}}; },
                 "pedestal_offset needs one value per pixel"));
  CHECK(rejected(
      [](CameraModel &m) { m.pixels.pedestal_calibration_offset = {std::vector<double>(6), {}}; },
      "pedestal_calibration_offset needs one value per pixel"));
  CHECK(rejected(
      [](CameraModel &m) {
        m.pixels.pedestal_offset = {std::vector<double>(7), {}};
        m.pixels.pedestal_offset[0][3] = nan;
      },
      "pedestal_offset must be finite"));
  CHECK(rejected(
      [](CameraModel &m) {
        m.pixels.pedestal_calibration_offset = {std::vector<double>(7), {}};
        m.pixels.pedestal_calibration_offset[0][3] = inf;
      },
      "pedestal_calibration_offset must be finite"));
  for (auto column : {&Pixels::sensitivity, &Pixels::readout_gain_correction}) {
    const char *name = column == &Pixels::sensitivity ? "sensitivity" : "readout_gain_correction";
    const auto with = [&](double value) {
      return [=](CameraModel &m) {
        (m.pixels.*column) = {std::vector<double>(7, 1.0), {}};
        (m.pixels.*column)[0][2] = value;
      };
    };
    CHECK(accepted(with(1e-300)));
    CHECK(rejected(with(0.0), name));
    CHECK(rejected(with(-1.0), name));
    CHECK(rejected(with(inf), name));
    CHECK(rejected([&](CameraModel &m) { (m.pixels.*column) = {std::vector<double>(6), {}}; },
                   "one value per pixel"));
  }

  // Optics: edges of the plausible effective focal length, and non-finite values.
  CHECK(rejected([](CameraModel &m) { m.optics = Optics{inf, 0.0}; }, "optics.focal_length"));
  CHECK(accepted([](CameraModel &m) { m.optics = Optics{1e-300, 0.0}; }));
  CHECK(rejected([](CameraModel &m) { m.optics = Optics{28.0, down(0.9 * 28.0)}; },
                 "effective_focal_length"));
  CHECK(rejected([](CameraModel &m) { m.optics = Optics{28.0, up(1.25 * 28.0)}; },
                 "effective_focal_length"));
  CHECK(rejected([](CameraModel &m) { m.optics = Optics{28.0, nan}; }, "effective_focal_length"));

  // Trigger groups.
  CHECK(rejected([](CameraModel &m) { m.trigger.groups.clear(); }, "at least one group"));
  CHECK(rejected(
      [](CameraModel &m) {
        m.trigger.groups[0].pixels.clear();
        m.trigger.groups[0].required.clear();
      },
      "needs members"));
  CHECK(rejected([](CameraModel &m) { m.trigger.groups[0].required.pop_back(); }, "needs members"));
  CHECK(accepted([](CameraModel &m) { m.trigger.groups[0].pixels[6] = 6; }));
  CHECK(rejected([](CameraModel &m) { m.trigger.groups[0].pixels[6] = 7; }, "outside the camera"));
  CHECK(accepted([](CameraModel &m) { m.trigger.groups[0].multiplicity = 0; })); // analog: unused
  {
    const CameraModel base = majority_model();
    CHECK(accepted([](CameraModel &m) { m.trigger.groups[0].multiplicity = 1; }, base));
    CHECK(accepted([](CameraModel &m) { m.trigger.groups[0].multiplicity = 7; }, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.groups[0].multiplicity = 0; },
                   "1 <= multiplicity", base));
    CHECK(rejected([](CameraModel &m) { m.trigger.groups[0].multiplicity = 8; },
                   "1 <= multiplicity", base));
  }

  // Trigger scalars: >= 0 or > 0 as documented, finite, with zero allowed where it means "off".
  CHECK(accepted([](CameraModel &m) { m.trigger.min_photons = 0.0; }));
  CHECK(rejected([](CameraModel &m) { m.trigger.min_photons = inf; }, "min_photons"));
  CHECK(rejected([](CameraModel &m) { m.trigger.time_step = 0.0; }, "trigger needs time_step"));
  CHECK(rejected([](CameraModel &m) { m.trigger.threshold = inf; }, "trigger needs time_step"));
  CHECK(rejected([](CameraModel &m) { m.trigger.delay = nan; }, "trigger needs time_step"));
  for (double Trigger::*field : {&Trigger::clipping, &Trigger::gate_length, &Trigger::hysteresis}) {
    CHECK(accepted([&](CameraModel &m) { m.trigger.*field = 0.0; }));
    CHECK(rejected([&](CameraModel &m) { m.trigger.*field = down(0.0); }, "non-negative"));
  }
  for (double Trigger::*field :
       {&Trigger::time_over_threshold, &Trigger::sigsum_over_threshold, &Trigger::output_amplitude,
        &Trigger::output_rise_time, &Trigger::output_fall_time, &Trigger::min_time,
        &Trigger::min_sigsum}) {
    CHECK(accepted([&](CameraModel &m) { m.trigger.*field = 0.0; }));
    CHECK(rejected([&](CameraModel &m) { m.trigger.*field = down(0.0); }, "rise and fall >= 0"));
  }
  CHECK(accepted([](CameraModel &m) { m.trigger.threshold_scale = 1e-300; }));
  CHECK(rejected([](CameraModel &m) { m.trigger.threshold_scale = 0.0; }, "threshold_scale"));
  CHECK(rejected([](CameraModel &m) { m.trigger.threshold_scale = inf; }, "threshold_scale"));
  CHECK(accepted([](CameraModel &m) { m.trigger.multiplicity_offset = -0.5; }));
  CHECK(accepted([](CameraModel &m) { m.trigger.multiplicity_offset = 0.5; }));
  CHECK(rejected([](CameraModel &m) { m.trigger.multiplicity_offset = down(-0.5); },
                 "multiplicity_offset"));
  CHECK(rejected([](CameraModel &m) { m.trigger.multiplicity_offset = up(0.5); },
                 "multiplicity_offset"));
  CHECK(rejected([](CameraModel &m) { m.trigger.asum_offset = inf; }, "asum_offset finite"));
  CHECK(rejected([](CameraModel &m) { m.trigger.asum_shape = {1.0, nan}; }, "asum_shape"));
  CHECK(accepted([](CameraModel &m) { m.trigger.asum_shape = {1.0, -2.0}; }));

  // The discriminator sub-bin: time_step = 1 / (4 x sampling_rate) to 1e-6 sub-bins.
  for (const CameraModel &base : {camera_fixtures::hex7(), majority_model()}) {
    CHECK(accepted([](CameraModel &m) { m.trigger.time_step = 0.25 * (1.0 + 1e-7); }, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.time_step = 0.25 * (1.0 + 1e-6); },
                   "time_step = 1", base));
    CHECK(rejected([](CameraModel &m) { m.trigger.time_step = 0.25 * (1.0 - 1e-6); },
                   "time_step = 1", base));
    CHECK(rejected([](CameraModel &m) { m.trigger.amplitude = 0.0; }, "amplitude > 0", base));
    CHECK(rejected([](CameraModel &m) { m.trigger.amplitude = inf; }, "trigger", base));
  }

  // Per-pixel trigger lists.
  CHECK(accepted([](CameraModel &m) { m.trigger.pixel_threshold_offset.assign(7, -2.0); }));
  CHECK(rejected([](CameraModel &m) { m.trigger.pixel_threshold_offset.assign(6, 0.0); },
                 "one value per pixel"));
  CHECK(
      rejected([](CameraModel &m) { m.trigger.pixel_threshold_offset.assign(7, inf); }, "finite"));
  for (auto list : {&Trigger::pixel_gate_length, &Trigger::pixel_time_over_threshold}) {
    CHECK(accepted([&](CameraModel &m) { (m.trigger.*list).assign(7, 0.0); }));
    CHECK(
        rejected([&](CameraModel &m) { (m.trigger.*list).assign(7, down(0.0)); }, "non-negative"));
    CHECK(
        rejected([&](CameraModel &m) { (m.trigger.*list).assign(8, 1.0); }, "one value per pixel"));
  }
  CHECK(accepted([](CameraModel &m) { m.trigger.pixel_trigger_disabled.assign(7, 1); }));
  CHECK(rejected([](CameraModel &m) { m.trigger.pixel_trigger_disabled.assign(7, 2); }, "0 or 1"));
  CHECK(rejected([](CameraModel &m) { m.trigger.pixel_trigger_disabled.assign(6, 0); },
                 "one value per pixel"));
  {
    const CameraModel base = [] {
      CameraModel m = majority_model();
      m.trigger.output_amplitude = 1.0;
      return m;
    }();
    CHECK(accepted([](CameraModel &m) { m.trigger.pixel_output_amplitude.assign(7, 0.0); }, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.pixel_output_amplitude.assign(7, down(0.0)); },
                   "non-negative", base));
    CHECK(rejected([](CameraModel &m) { m.trigger.pixel_output_amplitude.assign(6, 1.0); },
                   "one value per pixel", base));
    CHECK(rejected(
        [](CameraModel &m) {
          m.trigger.output_amplitude = 0.0;
          m.trigger.pixel_output_amplitude.assign(7, 1.0);
        },
        "output_amplitude > 0", base));
    CHECK(rejected(
        [](CameraModel &m) {
          m.trigger.kind = TriggerKind::analog_sum;
          m.trigger.pixel_output_amplitude.assign(7, 1.0);
        },
        "majority trigger", base));
  }

  // Pre-summation: not for analog sums; one list per member; sources inside the camera; a source
  // feeds one head, a head is not a source, a member is not a source.
  const auto presum = [](CameraModel &m, std::vector<std::vector<std::uint32_t>> from,
                         std::vector<std::uint32_t> members) {
    TriggerGroup &g = m.trigger.groups[0];
    g.pixels = members;
    g.required.assign(members.size(), 0);
    g.multiplicity = 1;
    g.presum_from = std::move(from);
  };
  CHECK(rejected([&](CameraModel &m) { presum(m, {{1}, {2}}, {0, 3}); }, "pre-summation"));
  {
    const CameraModel base = majority_model();
    CHECK(accepted([&](CameraModel &m) { presum(m, {{1, 2}, {4}}, {0, 3}); }, base));
    CHECK(rejected([&](CameraModel &m) { presum(m, {{1}}, {0, 3}); }, "one pre-summation list",
                   base));
    CHECK(accepted([&](CameraModel &m) { presum(m, {{6}, {}}, {0, 3}); }, base));
    CHECK(rejected([&](CameraModel &m) { presum(m, {{7}, {}}, {0, 3}); }, "outside the camera",
                   base));
    CHECK(rejected([&](CameraModel &m) { presum(m, {{0}, {}}, {0, 3}); }, "into itself", base));
    CHECK(rejected([&](CameraModel &m) { presum(m, {{1}, {1}}, {0, 3}); }, "two member pixels",
                   base));
    CHECK(
        accepted([&](CameraModel &m) { presum(m, {{1}, {1}}, {0, 0}); }, base)); // same head twice
    CHECK(rejected([&](CameraModel &m) { presum(m, {{3}, {}}, {0, 3}); }, "member and a pre-summed",
                   base));
    CHECK(rejected(
        [&](CameraModel &m) {
          presum(m, {{1}, {}}, {0, 3});
          m.trigger.groups.push_back(m.trigger.groups[0]);
          m.trigger.groups[1].presum_from = {{2}, {}};
          m.trigger.groups[1].pixels = {1, 4};
        },
        "member and a pre-summed", base));
    const CameraModel dsum = digital_sum_model();
    CHECK(accepted([&](CameraModel &m) { presum(m, {{1}, {2}}, {0, 3}); }, dsum));
    CHECK(rejected([&](CameraModel &m) { presum(m, {{7}, {}}, {0, 3}); }, "outside the camera",
                   dsum));
  }

  // Digital sum: integer counts; non-negative integers; the prescale; shape taps within 2^20.
  {
    const CameraModel base = digital_sum_model();
    CHECK(accepted([](CameraModel &m) { m.trigger.threshold = 20.0 + 5e-10; }, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.threshold = 20.0 + 2e-9; }, "integer FADC counts",
                   base));
    CHECK(rejected([](CameraModel &m) { m.trigger.clipping = 3.5; }, "integer FADC counts", base));
    for (std::int64_t Trigger::*field : {&Trigger::dsum_pre_clipping, &Trigger::dsum_ignore_below,
                                         &Trigger::dsum_presum_shift, &Trigger::dsum_presum_max}) {
      CHECK(accepted([&](CameraModel &m) { m.trigger.*field = 0; }, base));
      CHECK(rejected([&](CameraModel &m) { m.trigger.*field = -1; }, "must be >= 0", base));
    }
    CHECK(accepted([](CameraModel &m) { m.trigger.dsum_prescale = {0, 1}; }, base));
    CHECK(accepted([](CameraModel &m) { m.trigger.dsum_prescale = {3, 2}; }, base));
    CHECK(accepted([](CameraModel &m) { m.trigger.dsum_prescale = {0, 0}; }, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_prescale = {-1, 1}; }, "prescale", base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_prescale = {1, -1}; }, "prescale", base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_prescale = {2, 0}; }, "prescale", base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_offset = inf; }, "offset must be finite",
                   base));
    CHECK(accepted([](CameraModel &m) { m.trigger.dsum_shape.assign(65536, 1); }, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_shape.assign(65537, 1); }, "65536 taps",
                   base));
    const std::int64_t limit = std::int64_t{1} << 20;
    CHECK(accepted([&](CameraModel &m) { m.trigger.dsum_shape = {limit, -limit}; }, base));
    CHECK(rejected([&](CameraModel &m) { m.trigger.dsum_shape = {limit + 1}; }, "2^20", base));
    CHECK(rejected([&](CameraModel &m) { m.trigger.dsum_shape = {-limit - 1}; }, "2^20", base));
    CHECK(rejected([](CameraModel &m) { m.electronics.trigger_path_offset = 1.0; },
                   "trigger_path_offset applies", base));
  }
  // The digital-sum parameters are rejected for the other trigger kinds when they are set.
  for (const CameraModel &base : {camera_fixtures::hex7(), majority_model()}) {
    const char *fragment = "not digital_sum";
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_pre_clipping = 1; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_shape = {1}; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_shape_offset = 1; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_offset = 1.0; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_ignore_below = 1; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_zero_clip = 1; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_prescale = {2, 1}; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_prescale = {1, 2}; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_presum_shift = 1; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_presum_max = 1; }, fragment, base));
    CHECK(rejected([](CameraModel &m) { m.trigger.dsum_pedsub = false; }, fragment, base));
    CHECK(accepted([](CameraModel &m) { m.trigger.dsum_prescale = {5, 5}; }, base));
  }
}

} // namespace

int main() {
  return run_checks([] {
    validation_edges();
    // The random-number identity holds 16 bits of pixel index: 65536 pixels pass, 65537 are
    // rejected when the model is validated (not later from inside a draw).
    {
      CameraModel big = camera_fixtures::hex7();
      for (std::size_t i = big.pixels.size(); i < 65536; ++i) {
        camera_fixtures::add_pixel(big, 1.0, 1.0);
      }
      big.validate();
      camera_fixtures::add_pixel(big, 1.0, 1.0);
      CHECK(throws_with([&] { big.validate(); }, "at most 65536 pixels"));
    }
    // Curve: linear inside, zero outside, exact at nodes.
    const Curve c{.x = {1.0, 2.0, 4.0}, .y = {10.0, 20.0, 0.0}};
    c.validate("c");
    CHECK_NEAR(c.at(1.0), 10.0, 0.0);
    CHECK_NEAR(c.at(1.5), 15.0, 1e-12);
    CHECK_NEAR(c.at(3.0), 10.0, 1e-12);
    CHECK_NEAR(c.at(4.0), 0.0, 0.0);
    CHECK(c.at(0.999) == 0.0);
    CHECK(c.at(4.001) == 0.0);
    CHECK(
        throws_with([] { Curve{.x = {1.0, 1.0}, .y = {0.0, 0.0}}.validate("bad"); }, "increasing"));
    CHECK(throws_with([] { Curve{.x = {1.0}, .y = {}}.validate("bad"); }, "bad"));

    // Table2D: bilinear.
    const Table2D t{.u = {0.0, 1.0}, .v = {0.0, 2.0}, .values = {0.0, 2.0, 1.0, 3.0}};
    t.validate("t");
    CHECK_NEAR(t.at(0.5, 1.0), 1.5, 1e-12);
    CHECK_NEAR(t.at(1.0, 2.0), 3.0, 1e-12);
    CHECK(t.at(-0.1, 1.0) == 0.0);

    // Fixtures validate; inconsistent models are rejected.
    camera_fixtures::hex7().validate();
    camera_fixtures::square4_curved().validate();
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.pixels.qe_scale.pop_back();
          m.validate();
        },
        "qe_scale"));
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.detection.camera_transmission = 1.5;
          m.validate();
        },
        "camera_transmission"));
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.trigger.groups[0].pixels.push_back(99);
          m.trigger.groups[0].required.push_back(0);
          m.validate();
        },
        "outside the camera"));
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.trigger.kind = TriggerKind::majority;
          m.trigger.groups[0].multiplicity = 8;
          m.validate();
        },
        "multiplicity"));
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.pixels.nz[0] = 0.5;
          m.validate();
        },
        "unit normal"));

    // Every non-negative trigger parameter must reject non-finite values.
    for (double Trigger::*field :
         {&Trigger::time_step, &Trigger::clipping, &Trigger::gate_length, &Trigger::hysteresis,
          &Trigger::time_over_threshold, &Trigger::sigsum_over_threshold,
          &Trigger::output_amplitude, &Trigger::output_rise_time, &Trigger::output_fall_time,
          &Trigger::min_time, &Trigger::min_sigsum, &Trigger::amplitude}) {
      auto m = camera_fixtures::hex7();
      m.trigger.*field = std::numeric_limits<double>::infinity();
      CHECK(throws_with([&] { m.validate(); }, "trigger"));
    }
    // An empty sensitivity list means no variation, including when gains are shared.
    {
      Variations variations;
      variations.sensitivity_shared_between_gains = true;
      variations.validate(2);
    }

    // Optics (optional): the focal length is positive; the effective focal length is 0 (unknown) or
    // within [0.9, 1.25] x focal length (implausible values are zeroed).
    {
      auto with = [](double focal, double effective) {
        auto m = camera_fixtures::hex7();
        m.optics = Optics{focal, effective};
        m.validate();
      };
      with(28.0, 29.237);
      with(28.0, 0.0);
      with(28.0, 0.9 * 28.0);
      with(28.0, 1.25 * 28.0);
      CHECK(throws_with([&] { with(0.0, 0.0); }, "optics.focal_length"));
      CHECK(throws_with([&] { with(-28.0, 0.0); }, "optics.focal_length"));
      CHECK(throws_with([&] { with(28.0, 1.3 * 28.0); }, "effective_focal_length"));
      CHECK(throws_with([&] { with(28.0, 0.5 * 28.0); }, "effective_focal_length"));
      CHECK(throws_with([&] { with(28.0, -1.0); }, "effective_focal_length"));
    }

    // Random keys: distinct streams, reuses and pixels give distinct draws; same key repeats.
    const EventKey e{.seed = 42, .event = 7, .telescope = 3, .reuse = 0};
    std::set<double> seen;
    seen.insert(photon_uniforms(e, Stream::detection, 5)[0]);
    seen.insert(photon_uniforms(e, Stream::nsb, 5)[0]);
    seen.insert(photon_uniforms(EventKey{.seed = 42, .event = 7, .telescope = 3, .reuse = 1},
                                Stream::detection, 5)[0]);
    seen.insert(pixel_uniforms(e, Stream::nsb, 1, 0)[0]);
    seen.insert(pixel_uniforms(e, Stream::nsb, 2, 0)[0]);
    seen.insert(pixel_uniforms(e, Stream::nsb, 1, std::uint64_t{1} << 24)[0]);
    CHECK(seen.size() == 6);
    CHECK(photon_uniforms(e, Stream::detection, 5) == photon_uniforms(e, Stream::detection, 5));
    CHECK(throws_with<std::out_of_range>([] {
      (void)photon_uniforms(EventKey{.seed = 1, .event = 1, .telescope = 1, .reuse = max_reuse + 1},
                            Stream::detection, 0);
    }));
    CHECK(throws_with<std::out_of_range>(
        [] { (void)pixel_uniforms(EventKey{}, Stream::nsb, max_pixel + 1, 0); }));

    // Optional NSB amplitude distribution and telescope skip cut: validated when given.
    {
      CameraModel m = camera_fixtures::hex7();
      m.spe.amplitude_pdf_nsb = Curve{.x = {0.0, 0.5, 1.0}, .y = {0.0, 1.0, 0.0}};
      m.validate();
      m.spe.amplitude_pdf_nsb = Curve{.x = {1.0, 0.5}, .y = {0.0, 1.0}};
      CHECK(throws_with([&] { m.validate(); }, "amplitude_pdf_nsb"));
      m = camera_fixtures::hex7();
      m.trigger.min_photons = -1.0;
      CHECK(throws_with([&] { m.validate(); }, "min_photons"));
      m.trigger.min_photons = 250.0;
      m.trigger.min_photoelectrons = 3;
      m.validate();
    }
  });
}
