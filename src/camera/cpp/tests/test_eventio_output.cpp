#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/eventio_input.hpp"
#include "obdeect/camera/eventio_output.hpp"

#include "obdeect/stream/eventio.hpp"
#include "obdeect/stream/photons.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// Writes the EventIO output of two events of two telescopes (hex-7 fixture cameras), reads it back
// with the native reader (eventio_input.hpp) and compares every object with the values it was
// written from. Also checks the reader's rules (unknown types skipped, unknown versions and
// unsupported layouts rejected or counted, trailing bytes rejected) and rejects writer inputs that
// cannot be written faithfully.

using namespace obdeect::camera;
using namespace obdeect::camera::eventio_input;
using namespace obdeect::camera::eventio_output;
using obdeect::stream::Column;
using obdeect::stream::EventioBlock;
using obdeect::stream::Frame;
using obdeect::stream::make_block;
using obdeect::stream::make_container;
using obdeect::stream::PhotonChunk;
using obdeect::stream::write_block;
namespace out = obdeect::camera::eventio_output;

namespace {

// n unit-weight photons at (x, y), normal incidence, 400 nm, arrival time t.
PhotonChunk photons(std::size_t n, double x, double y, double t) {
  PhotonChunk c;
  c.frame = Frame::camera;
  c.first_index = 0;
  using obdeect::stream::column_bit;
  c.resize(n, column_bit(Column::x) | column_bit(Column::y) | column_bit(Column::cx) |
                  column_bit(Column::cy) | column_bit(Column::cz) | column_bit(Column::t) |
                  column_bit(Column::w) | column_bit(Column::wavelength));
  for (std::size_t i = 0; i < n; ++i) {
    c[Column::x][i] = static_cast<float>(x);
    c[Column::y][i] = static_cast<float>(y);
    c[Column::cz][i] = 1.0F;
    c[Column::t][i] = static_cast<float>(t + 0.01 * static_cast<double>(i % 7));
    c[Column::w][i] = 1.0F;
    c[Column::wavelength][i] = 400.0F;
  }
  return c;
}

// Test fixture: one telescope readout from the camera's readout samples. `grid_origin` is the FADC
// grid origin of the event and `trigger_time` the local trigger time (ns) the window is anchored
// to.
TelescopeReadout make_readout(std::uint32_t telescope, const CameraModel &m, double grid_origin,
                              double trigger_time, std::uint32_t local_count,
                              std::vector<std::uint16_t> samples) {
  const Electronics &e = m.electronics;
  const double start = readout_start(e, grid_origin, trigger_time);
  TelescopeReadout r;
  r.telescope = telescope;
  r.local_count = local_count;
  r.n_gains = static_cast<std::uint32_t>(e.gains.size());
  r.n_pixels = static_cast<std::uint32_t>(m.pixels.size());
  r.n_samples = e.n_samples;
  r.start_bin = static_cast<std::uint32_t>(std::llround((start - grid_origin) * e.sampling_rate));
  r.readout_time = start;
  r.relative_trigger_time = trigger_time - start;
  const std::size_t expected = std::size_t{r.n_gains} * r.n_pixels * r.n_samples;
  if (samples.size() != expected) {
    throw std::invalid_argument("readout has " + std::to_string(samples.size()) +
                                " samples, expected " + std::to_string(expected));
  }
  r.samples = std::move(samples);
  return r;
}

// Test fixture: calibration event (2028, v0): the array event (2010) in a container whose
// identifier is the calibration type.
void write_calibration_event(std::ostream &stream, std::uint32_t calibration_type,
                             std::uint32_t event_id, const ArrayTriggerConfig &config,
                             const ArrayDecision &decision,
                             const std::vector<TelescopeSummary> &summaries,
                             const std::vector<TelescopeReadout> &readouts) {
  write_block(stream,
              make_container(out::calibration_event_type, 0, calibration_type,
                             {make_array_event(event_id, config, decision, summaries, readouts)}));
}

// Camera run of one telescope: photons, local trigger and readout of its own trigger.
struct Simulated {
  TelescopeSummary summary;
  TelescopeReadout readout;
  bool triggered{false};
};

Simulated simulate(const CompiledCamera &camera, std::uint32_t telescope, std::uint32_t event,
                   const std::vector<PhotonChunk> &chunks, std::uint32_t local_count) {
  const EventKey key{.seed = 11, .event = event, .telescope = telescope, .reuse = 0};
  TelescopeWorkspace ws;
  begin_task(ws);
  for (const PhotonChunk &c : chunks) {
    add_photons(camera, c, key, ws);
  }
  const LocalTrigger local = local_trigger(camera, key, false, ws);
  const double window_time = local.trigger.triggered ? local.trigger.time : 0.0;
  std::vector<std::uint16_t> samples;
  readout(camera, key, window_time, ws, samples);

  Simulated s;
  s.triggered = local.trigger.triggered;
  s.summary.telescope = telescope;
  s.summary.status = TelescopeStatus::completed;
  s.summary.triggered = local.trigger.triggered;
  // teltrg_type_mask bit 1 (io_hess.h): analog sum, the trigger kind of the fixture.
  s.summary.trigger_bits = 2;
  s.summary.trigger_time = local.trigger.time;
  s.summary.time_origin = 0.0;
  s.summary.delay = 0.0;
  s.summary.mono = false;
  if (s.triggered) {
    s.readout = make_readout(telescope, camera.model(), ws.pulses.grid_origin, window_time,
                             local_count, std::move(samples));
  }
  return s;
}

// True when the call throws std::invalid_argument.
template <class F> bool rejected(F call) {
  try {
    call();
  } catch (const std::invalid_argument &) {
    return true;
  }
  return false;
}

// Bytes of a sequence of top-level blocks.
std::string bytes_of(const std::vector<EventioBlock> &blocks) {
  std::ostringstream out;
  for (const EventioBlock &b : blocks) {
    write_block(out, b);
  }
  return out.str();
}

} // namespace

int main() {
  return run_checks([&] {
    // Simulation history (object 75): global block (identifier -1) first, then one block per
    // telescope; payload = item count, then key and value as variable-length strings.
    {
      out::HistoryMetadata history;
      history.global = {{"array_config_name", "CTAO-North-Alpha"}, {"nsb_integrated_flux", "1.5"}};
      history.telescopes[7] = {{"optics_config_variant", "LSTN-07"}};
      std::stringstream stream;
      out::write_history(stream, history);

      obdeect::stream::EventioReader reader(stream);
      std::vector<std::map<std::string, std::string>> items;
      std::vector<std::uint32_t> identifiers;
      EventioBlock block;
      while (reader.next(block)) {
        CHECK(block.type == out::history_meta_type);
        CHECK(block.version == out::history_meta_version);
        identifiers.push_back(block.ident);
        obdeect::stream::ByteReader in{block.body};
        const std::uint64_t n = eventio_input::detail::read_uvarint(in);
        std::map<std::string, std::string> values;
        const auto read_string = [&in]() {
          const std::uint64_t length = eventio_input::detail::read_uvarint(in);
          std::string s;
          for (std::uint64_t i = 0; i < length; ++i) {
            s.push_back(static_cast<char>(in.take(1)));
          }
          return s;
        };
        for (std::uint64_t i = 0; i < n; ++i) {
          const std::string key = read_string();
          values[key] = read_string();
        }
        items.push_back(values);
      }
      CHECK(identifiers.size() == 2);
      CHECK(identifiers[0] == static_cast<std::uint32_t>(out::history_global_identifier));
      CHECK(identifiers[1] == 7U);
      CHECK(items.size() == 2);
      CHECK((items[0] == history.global));
      CHECK((items[1] == history.telescopes[7]));
    }
    // Telescope ids are small ids (0 to 32767): larger ids, including the unsigned value that
    // narrows to the global identifier -1, are rejected instead of written.
    for (const std::uint32_t telescope : {32768U, 4294967295U}) {
      out::HistoryMetadata bad;
      bad.telescopes[telescope] = {{"optics_config_variant", "LSTN-01"}};
      std::stringstream stream;
      bool rejected = false;
      try {
        out::write_history(stream, bad);
      } catch (const std::invalid_argument &) {
        rejected = true;
      }
      CHECK(rejected);
    }
    {
      out::HistoryMetadata edge;
      edge.telescopes[32767] = {{"a", "b"}};
      std::stringstream stream;
      out::write_history(stream, edge);
      obdeect::stream::EventioReader reader(stream);
      EventioBlock block;
      CHECK(reader.next(block)); // global block first
      CHECK(reader.next(block));
      CHECK(block.ident == 32767U);
    }

    // Variable-length integers: values at the length boundaries, unsigned and signed.
    {
      const std::uint64_t values[] = {0,          1,          63,        64,       127,
                                      128,        16383,      16384,     1U << 21, 1ULL << 49,
                                      1ULL << 55, 1ULL << 56, 1ULL << 63};
      for (const std::uint64_t v : values) {
        std::vector<std::uint8_t> bytes;
        obdeect::stream::ByteWriter w{bytes};
        out::encoding::put_uvarint(w, v);
        obdeect::stream::ByteReader in{bytes};
        CHECK(eventio_input::detail::read_uvarint(in) == v);
        CHECK(in.remaining() == 0);
      }
      const std::int64_t signed_values[] = {0, 1, -1, 7, -64, 1000, -1000000};
      for (const std::int64_t v : signed_values) {
        std::vector<std::uint8_t> bytes;
        obdeect::stream::ByteWriter w{bytes};
        out::encoding::put_svarint(w, v);
        obdeect::stream::ByteReader in{bytes};
        CHECK(eventio_input::detail::read_svarint(in) == v);
        CHECK(in.remaining() == 0);
      }
    }

    // Two telescopes with the hex-7 fixture camera; focal length 28 m is a fixture value only.
    const CompiledCamera camera(camera_fixtures::hex7());
    const std::uint32_t tel_a = 1;
    const std::uint32_t tel_b = 2;
    const double focal_m = 28.0;
    const std::size_t n_samples = camera.model().electronics.n_samples;
    const std::size_t n_pixels = camera.model().pixels.size();

    ArrayTriggerConfig config;
    config.telescopes = {ArrayTelescope{.telescope = tel_a, .x = 0.0, .y = 0.0, .z = 0.0},
                         ArrayTelescope{.telescope = tel_b, .x = 40.0, .y = 0.0, .z = 0.0}};
    config.groups = {CoincidenceGroup{
        .telescopes = {tel_a, tel_b}, .multiplicity = 2, .window = 20.0, .hard_stereo = false}};
    config.pointing_azimuth = 0.0;
    config.pointing_zenith = 0.0;
    const double altitude = std::numbers::pi / 2.0; // zenith distance 0

    // Event 1: 200 photons in pixel 0 of both telescopes; both trigger and are read out.
    // Event 2: no light; no trigger, so no telescope events.
    const std::vector<PhotonChunk> light = {photons(200, 0.0, 0.0, 10.0)};
    const Simulated a1 = simulate(camera, tel_a, 1, light, 1);
    const Simulated b1 = simulate(camera, tel_b, 1, light, 1);
    const Simulated a2 = simulate(camera, tel_a, 2, {}, 2);
    const Simulated b2 = simulate(camera, tel_b, 2, {}, 2);
    CHECK(a1.triggered && b1.triggered);
    CHECK(!a2.triggered && !b2.triggered);

    const std::vector<TelescopeSummary> summaries1 = {a1.summary, b1.summary};
    const ArrayDecision decision1 = decide(config, summaries1);
    CHECK(decision1.accepted);
    CHECK(decision1.readout.size() == 2 && decision1.readout[0] == 1 && decision1.readout[1] == 1);
    const std::vector<TelescopeReadout> readouts1 = {a1.readout, b1.readout};

    const std::vector<TelescopeSummary> summaries2 = {a2.summary, b2.summary};
    const ArrayDecision decision2 = decide(config, summaries2);
    CHECK(!decision2.accepted);

    RunInfo run;
    run.run = 11;
    run.time = 1700000000;
    run.target = "test-target";
    run.observer = "test-observer";
    run.telescopes = config.telescopes;
    run.direction_az = config.pointing_azimuth;
    run.direction_alt = altitude;

    // Tracking setup: the defaults for telescope 1; telescope 2 sets one value per field group so
    // that the field order of object 2008 is checked.
    TrackingSetup tracking_b;
    tracking_b.drive_type_az = 2;
    tracking_b.zeropoint_az = 0.25;
    tracking_b.sign_alt = -1.0;
    tracking_b.park_pos_alt = 1.5;

    std::ostringstream out_stream;
    write_run_header(out_stream, run);
    write_camera(out_stream, tel_a, camera.model(), focal_m);
    write_telescope_description(out_stream, tel_a, camera.model(), TrackingSetup{});
    write_camera(out_stream, tel_b, camera.model(), focal_m);
    write_telescope_description(out_stream, tel_b, camera.model(), tracking_b);
    write_array_event(out_stream, 1, config, decision1, summaries1, readouts1);
    write_array_event(out_stream, 2, config, decision2, summaries2, {});
    const std::string bytes = out_stream.str();

    std::istringstream in(bytes);
    const InstrumentFile file = read_instrument(in);
    CHECK(file.skipped.empty() && file.unsupported.empty());
    CHECK(file.events.size() == 2);
    CHECK(file.telescopes.size() == 2);

    // Run header: run, time, type, tracking, direction, ids, positions, strings.
    CHECK(file.run.has_value());
    if (file.run) {
      const RunHeader &r = *file.run;
      CHECK(r.run == 11 && r.time == 1700000000);
      CHECK(r.run_type == -1 && r.tracking_mode == 0 && r.reverse_flag == 0);
      CHECK(r.direction_az == 0.0F);
      CHECK(r.direction_alt == static_cast<float>(altitude));
      CHECK(r.fov_offset_x == 0.0F && r.fov_offset_y == 0.0F && r.convergence_depth == 0.0F);
      CHECK(r.convergence_x == 0.0F && r.convergence_y == 0.0F);
      CHECK((r.telescopes == std::vector<std::uint32_t>{tel_a, tel_b}));
      CHECK(r.positions.size() == 2 && r.positions[1][0] == 40.0F && r.positions[1][1] == 0.0F);
      CHECK(r.min_trigger_count == 0 && r.duration == 0);
      CHECK(r.target == "test-target" && r.observer == "test-observer");
    }

    // Camera settings, organisation, pixel settings and the other description blocks.
    const CameraModel &m = camera.model();
    for (const std::uint32_t tel : {tel_a, tel_b}) {
      const TelescopeDescription &d = file.telescopes.at(tel);
      CHECK(d.telescope == tel);
      CHECK(d.camera.has_value() && d.organisation.has_value() && d.pixel_settings.has_value());
      CHECK(d.disabled_pixels.has_value() && d.software_settings.has_value());
      CHECK(d.drive_settings.has_value() && d.pointing_correction.has_value());
      if (!d.camera || !d.organisation || !d.pixel_settings) {
        continue;
      }
      // Positions and sizes are the model's, in float32.
      const CameraSettings &c = *d.camera;
      CHECK(c.n_pixels == static_cast<std::int32_t>(n_pixels));
      CHECK(c.focal_length == static_cast<float>(focal_m));
      CHECK(c.pixel_x.size() == n_pixels && c.pixel_y.size() == n_pixels);
      for (std::size_t i = 0; i < n_pixels; ++i) {
        CHECK(c.pixel_x[i] == static_cast<float>(m.pixels.x[i]));
        CHECK(c.pixel_y[i] == static_cast<float>(m.pixels.y[i]));
        CHECK(c.pixel_size[i] == static_cast<float>(m.pixel_size));
        // Code 3: hexagon with flat sides towards +-y (the model's rotation-0 hexagon).
        CHECK(c.pixel_shape[i] == 3);
      }
      const double area = (0.05 / 2.0) * (0.05 / 2.0) * 6.0 / std::sqrt(3.0);
      CHECK(c.pixel_area.size() == n_pixels && std::abs(c.pixel_area[0] - area) < 1e-9);
      CHECK(c.n_mirrors == 0 && c.mirror_area == 0.0F && c.camera_rotation == 0.0F);

      const CameraOrganisation &o = *d.organisation;
      CHECK(o.n_pixels == 7 && o.n_drawers == 1 && o.n_gains == 2);
      CHECK(o.module.size() == n_pixels && o.card.size() == 2 * n_pixels);
      CHECK(o.chip.size() == 2 * n_pixels && o.channel.size() == 2 * n_pixels);
      CHECK(o.sectors.size() == n_pixels && o.n_sectors == 0 && o.sector_type.empty());

      // Pixel settings: no HV DAC values, no drawer entries, time slice 1 ns, sum bins = samples.
      const PixelSettings &p = *d.pixel_settings;
      CHECK(p.setup_id == 0 && p.trigger_mode == 0 && p.min_pixel_multiplicity == 0);
      CHECK(p.hv_dac.size() == n_pixels && p.time_slice == 1.0F);
      CHECK(p.sum_bins == static_cast<std::int32_t>(n_samples));
      // Reference pulse shapes: one per gain, 0 to 8 ns at 0.1 ns, peak 1 at 2 ns, sum offset 0.
      CHECK(p.ref_shapes == 2 && p.ref_shape_length == 81 && p.ref_step == 0.1F);
      CHECK(p.ref_shape.size() == 2 * 81 && p.sum_offset == 0);
      CHECK(std::fabs(p.ref_shape[20] - 1.0F) < 1e-3F);
      CHECK(std::fabs(p.ref_shape[0] - 0.1353F) < 1e-3F);

      // Monitoring: pedestal sums of 400 counts over the 40 samples, zero noise; laser calibration
      // with one factor per gain and pixel and the neutral time calibration and flat-fielding.
      const CameraMonitoring &mon = *d.monitoring;
      CHECK(mon.n_pixels == 7 && mon.n_gains == 2);
      CHECK(mon.n_ped_slices == static_cast<std::int32_t>(n_samples));
      CHECK(mon.pedestal.size() == 14 && mon.noise.size() == 14);
      CHECK(mon.pedestal.front() == 400.0F * static_cast<float>(n_samples));
      CHECK(mon.noise.back() == 0.0F);
      const LaserCalibration &cal = *d.laser_calibration;
      CHECK(cal.n_pixels == 7 && cal.n_gains == 2 && cal.calib.size() == 14);
      CHECK(cal.tm_calib.size() == 14 && cal.flat_fielding.size() == 14);
      CHECK(cal.max_int_frac.size() == 2 && cal.max_pixtm_frac.size() == 2);
      CHECK(cal.calib.front() > 0.0F && cal.flat_fielding.front() == 1.0F);

      CHECK(d.disabled_pixels->trigger_disabled.empty() && d.disabled_pixels->hv_disabled.empty());
      CHECK(d.software_settings == SoftwareSettings{});
      CHECK(d.pointing_correction->function_type == 0 && d.pointing_correction->n_parameters == 0);
    }
    // Tracking setup of telescope 1 (defaults) and telescope 2 (values in their field positions).
    {
      // Writer defaults: zero drive types, zero points, signs +1, the rest not given (0).
      const DriveSettings &a = *file.telescopes.at(tel_a).drive_settings;
      CHECK(a.drive_type_az == 0 && a.zeropoint_az == 0.0F && a.park_pos_alt == 0.0F);
      CHECK(a.sign_az == 1.0F && a.sign_alt == 1.0F);
      const DriveSettings &b = *file.telescopes.at(tel_b).drive_settings;
      CHECK(b.drive_type_az == 2 && b.drive_type_alt == 0);
      CHECK(b.zeropoint_az == 0.25F && b.zeropoint_alt == 0.0F);
      CHECK(b.sign_az == 1.0F && b.sign_alt == -1.0F);
      CHECK(b.resolution_az == 0.0F && b.range_high_alt == 0.0F);
      CHECK(b.park_pos_az == 0.0F && b.park_pos_alt == 1.5F);
    }

    // Event 1: central event, telescope events of both telescopes, tracking positions.
    {
      const ArrayEvent &e = file.events[0];
      CHECK(e.event_id == 1);
      CHECK(e.central.has_value());
      CHECK(e.telescopes.size() == 2 && e.tracking.size() == 2);
      if (e.central) {
        const CentralEvent &c = *e.central;
        CHECK(c.trigger_pattern == 0b11 && c.data_pattern == 0b11);
        CHECK((c.triggered_telescopes == std::vector<std::uint32_t>{tel_a, tel_b}));
        CHECK(c.trigger_times.size() == 2);
        CHECK(c.trigger_times[0] == static_cast<float>(decision1.central_time[0]));
        CHECK(c.trigger_times[1] == static_cast<float>(decision1.central_time[1]));
        CHECK((c.telescopes_with_data == std::vector<std::uint32_t>{tel_a, tel_b}));
        CHECK((c.teltrg_type_mask == std::vector<std::uint32_t>{2, 2})); // analog sum: bit 1
        CHECK(c.azimuth == 0.0F);
        CHECK(c.altitude == static_cast<float>(altitude));
        CHECK(std::abs(c.wavefront_speed - 29.9792458F) < 1e-4F); // cm/ns
      }
      for (std::size_t i = 0; i < e.tracking.size(); ++i) {
        CHECK(e.tracking[i].telescope == (i == 0 ? tel_a : tel_b));
        CHECK(e.tracking[i].azimuth == 0.0F);
        CHECK(e.tracking[i].altitude == static_cast<float>(altitude));
      }

      for (std::size_t i = 0; i < e.telescopes.size() && i < readouts1.size(); ++i) {
        const TelescopeEvent &t = e.telescopes[i];
        const TelescopeReadout &r = readouts1[i];
        CHECK(t.telescope == r.telescope);
        CHECK(t.header.has_value() && !t.adc_sums.has_value() && t.adc_samples.has_value());
        if (t.header) {
          const TelescopeHeader &h = *t.header;
          CHECK(h.local_count == 1 && h.global_count == 1);
          CHECK(h.trigger_source == 1);
          CHECK(h.readout_time == static_cast<float>(r.readout_time));
          CHECK(h.relative_trigger_time == static_cast<float>(r.relative_trigger_time));
          CHECK(h.start_readout == static_cast<std::int32_t>(r.start_bin));
        }
        if (t.adc_samples) {
          const AdcSamples &a = *t.adc_samples;
          CHECK(a.n_gains == 2 && a.n_pixels == n_pixels && a.n_samples == n_samples);
          CHECK(a.samples == r.samples); // every sample, both gains, all pixels
        }
        // ADC sums are not written (no sum-mode camera), and the readout has no trigger pixels.
        CHECK(!t.adc_sums.has_value());
      }
      // The pedestal of the fixture is 400 counts in every pixel but pixel 0 (the pulse).
      if (!e.telescopes.empty() && e.telescopes[0].adc_samples) {
        const std::vector<std::uint16_t> &v = e.telescopes[0].adc_samples->samples;
        bool pedestal = true;
        for (std::size_t array = 0; array < 2 * n_pixels; ++array) {
          if (array == 0 || array == n_pixels) {
            continue;
          }
          for (std::size_t k = 0; k < n_samples; ++k) {
            pedestal = pedestal && v[array * n_samples + k] == 400;
          }
        }
        CHECK(pedestal);
      }
    }

    // Event 2: no trigger, so an empty central event and no telescope events; the tracking position
    // of every telescope of the array is still written.
    {
      const ArrayEvent &e = file.events[1];
      CHECK(e.event_id == 2);
      CHECK(e.central.has_value());
      if (e.central) {
        CHECK(e.central->trigger_pattern == 0 && e.central->data_pattern == 0);
        CHECK(e.central->triggered_telescopes.empty() && e.central->trigger_times.empty());
        CHECK(e.central->telescopes_with_data.empty() && e.central->teltrg_type_mask.empty());
      }
      CHECK(e.telescopes.empty() && e.tracking.size() == 2);
    }

    // A masked pixel is listed as HV disabled (no trigger-only list is written).
    {
      CameraModel masked = camera.model();
      masked.pixels.enabled[3] = 0;
      std::ostringstream masked_out;
      write_telescope_description(masked_out, tel_a, masked, TrackingSetup{});
      std::istringstream masked_in(masked_out.str());
      const InstrumentFile f = read_instrument(masked_in);
      CHECK(f.telescopes.at(tel_a).disabled_pixels.has_value());
      if (f.telescopes.at(tel_a).disabled_pixels) {
        CHECK(f.telescopes.at(tel_a).disabled_pixels->trigger_disabled.empty());
        CHECK(
            (f.telescopes.at(tel_a).disabled_pixels->hv_disabled == std::vector<std::int32_t>{3}));
      }
    }

    // A rotated camera (pixel_rotation = rho) is written in the hessio layout: positions
    // R(-rho) times the model's, cam_rot = rho, hexagons with code 3, camera settings v5 with the
    // effective focal length equal to the focal length. Checked against the stored values.
    {
      CameraModel rotated = camera.model();
      const double rho = 0.19011871541974232; // value of a reference EventIO camera file
      rotated.pixel_rotation = rho;
      std::ostringstream rot_out;
      write_camera(rot_out, tel_a, rotated, focal_m);
      std::istringstream rot_in(rot_out.str());
      const InstrumentFile f = read_instrument(rot_in);
      const CameraSettings &c = *f.telescopes.at(tel_a).camera;
      CHECK(c.camera_rotation == static_cast<float>(rho));
      CHECK(c.effective_focal_length == static_cast<float>(focal_m));
      CHECK(c.focal_length == static_cast<float>(focal_m));
      for (std::size_t i = 0; i < n_pixels; ++i) {
        const double x = rotated.pixels.x[i];
        const double y = rotated.pixels.y[i];
        CHECK(std::abs(c.pixel_x[i] - (std::cos(rho) * x + std::sin(rho) * y)) < 1e-7);
        CHECK(std::abs(c.pixel_y[i] - (-std::sin(rho) * x + std::cos(rho) * y)) < 1e-7);
        CHECK(c.pixel_shape[i] == 3);
      }
      // The unrotated model gives cam_rot 0 and the same shapes (version 5 for both).
      std::ostringstream flat_out;
      write_camera(flat_out, tel_a, camera.model(), focal_m);
      std::istringstream flat_in(flat_out.str());
      const InstrumentFile g = read_instrument(flat_in);
      CHECK(g.telescopes.at(tel_a).camera->camera_rotation == 0.0F);
    }

    // Layouts that the hessio writers produce and this writer does not: bytes built here from the
    // hessio writers (see docs/camera/eventio.md), read back by the native reader.
    {
      using obdeect::stream::ByteWriter;
      auto half = [](std::uint16_t bits, ByteWriter &w) { w.put(bits, 2); };

      // Central event v3 with per-type times: telescope 1 has types 0 and 1 (two times), telescope
      // 2 has the v3 bit 0x10 that hessio moves to 0x100 (one type: no times).
      std::vector<std::uint8_t> central_body;
      {
        ByteWriter w{central_body};
        w.i32(0);
        w.i32(0);
        w.i32(0);
        w.i32(0);    // cpu and gps time
        w.i32(0b11); // trigger pattern
        w.i32(0b11); // data pattern
        w.i16(2);
        w.i16(1);
        w.i16(2); // triggered telescopes 1, 2
        w.f32(10.0F);
        w.f32(11.0F); // trigger times
        w.i16(2);
        w.i16(1);
        w.i16(2);                            // telescopes with data
        out::encoding::put_uvarint(w, 0x3);  // masks: telescope 1 types 0 and 1
        out::encoding::put_uvarint(w, 0x10); // telescope 2: v3 bit 4 -> 0x100
        w.f32(5.0F);
        w.f32(6.0F); // per-type times of telescope 1
        w.f32(0.5F);
        w.f32(0.25F);
        w.f32(29.9F); // wavefront: az, alt, speed of light
      }
      // Telescope event header v4 with a trigger-sector list (ids 3, 4, times), a physical
      // address (7), readout time -3.5 ns, relative trigger time 12 ns and start sample 4.
      std::vector<std::uint8_t> header_body;
      {
        ByteWriter w{header_body};
        w.i32(1);
        w.i32(5); // local and global count
        w.i32(0);
        w.i32(0);
        w.i32(0);
        w.i32(0);
        w.i16(0x701); // source 1, sectors, physical addresses, times
        out::encoding::put_svarint(w, 2);
        out::encoding::put_svarint(w, 3);
        out::encoding::put_svarint(w, 4);
        w.f32(10.5F);
        w.f32(11.25F);
        out::encoding::put_svarint(w, 1);
        out::encoding::put_svarint(w, 7);
        w.f32(-3.5F);
        w.f32(12.0F);
        w.i32(4);
      }
      const EventioBlock event3 =
          make_container(out::array_event_type, 0, 3,
                         {make_block(out::trigger_information_type, 3, 3, central_body)});
      const EventioBlock event4 = make_container(
          out::array_event_type, 0, 4,
          {make_container(out::telescope_event_type(1), 1, 1,
                          {make_block(out::telescope_event_header_type, 4, 1, header_body)})});
      std::istringstream central_in(bytes_of({event3, event4}));
      const InstrumentFile f = read_instrument(central_in);
      CHECK(f.unsupported.empty() && f.skipped.empty());
      const CentralEvent &c = *f.events.at(0).central;
      CHECK((c.teltrg_type_mask == std::vector<std::uint32_t>{0x3, 0x100}));
      CHECK(c.type_trigger_times.size() == 2);
      if (c.type_trigger_times.size() == 2) {
        CHECK((c.type_trigger_times[0] == std::map<std::uint32_t, float>{{0, 5.0F}, {1, 6.0F}}));
        CHECK(c.type_trigger_times[1].empty());
      }
      CHECK(c.azimuth == 0.5F && c.altitude == 0.25F && c.wavefront_speed == 29.9F);
      const TelescopeHeader &h = *f.events.at(1).telescopes.at(0).header;
      CHECK(h.trigger_source == 1 && h.local_count == 1 && h.global_count == 5);
      CHECK((h.trigger_sectors == std::vector<std::int32_t>{3, 4}));
      CHECK((h.trigger_sector_times == std::vector<float>{10.5F, 11.25F}));
      CHECK((h.physical_addresses == std::vector<std::int32_t>{7}));
      CHECK(h.readout_time == -3.5F && h.relative_trigger_time == 12.0F && h.start_readout == 4);

      // Pixel settings v3: two drawers with thresholds and ADC windows, two reference pulse shapes
      // of three samples (IEEE half precision), sum offset 9.
      std::vector<std::uint8_t> pixel_body;
      {
        ByteWriter w{pixel_body};
        w.i32(0);
        w.i32(0);
        w.i32(3); // setup, trigger mode, minimum multiplicity
        w.i32(2);
        w.i32(0);
        w.i32(0); // pixels and their HV DAC values
        w.i32(2);
        w.i32(10);
        w.i32(11); // drawers and threshold DAC values
        w.i32(2);
        w.i16(1);
        w.i16(2); // drawers again, ADC start
        w.i16(3);
        w.i16(4); // ADC count
        w.f32(0.5F);
        w.i32(40);                        // time slice (ns), sum bins
        out::encoding::put_svarint(w, 2); // reference shapes
        out::encoding::put_svarint(w, 3); // samples per shape
        w.f32(0.25F);                     // reference step
        for (const std::uint16_t bits : {0x3C00, 0x3800, 0x4000, 0xBC00, 0x0000, 0x3400}) {
          half(bits, w); // 1, 0.5, 2, -1, 0, 0.25
        }
        w.i32(9); // sum offset
      }
      const EventioBlock pixel = make_block(out::pixel_settings_type, 3, 1, pixel_body);
      std::istringstream pixel_in(bytes_of({pixel}));
      const InstrumentFile pixel_file = read_instrument(pixel_in);
      const PixelSettings &ps = pixel_file.telescopes.at(1).pixel_settings.value();
      CHECK((ps.threshold_dac == std::vector<std::int32_t>{10, 11}));
      CHECK((ps.adc_start == std::vector<std::int16_t>{1, 2}));
      CHECK((ps.adc_count == std::vector<std::int16_t>{3, 4}));
      CHECK(ps.ref_shapes == 2 && ps.ref_shape_length == 3 && ps.ref_step == 0.25F);
      CHECK((ps.ref_shape == std::vector<float>{1.0F, 0.5F, 2.0F, -1.0F, 0.0F, 0.25F}));
      CHECK(ps.sum_offset == 9 && ps.sum_bins == 40 && ps.time_slice == 0.5F);

      // Photo-electron lists (1208 v2 and v3, identifier 1000 * array + telescope id - 1) inside
      // telescope data (1204) of event 7, and a photo-electron sum (2026 v2) of the same event.
      std::vector<std::uint8_t> pe_body;
      {
        ByteWriter w{pe_body};
        w.i32(3);
        w.i32(7);     // photo-electrons, pixels
        w.i16(1 | 4); // flags: amplitudes, photons
        w.i32(2);     // non-empty pixels
        w.i16(1);
        w.i32(2);
        w.f32(1.5F);
        w.f32(2.5F);
        w.f32(0.5F);
        w.f32(0.75F);
        w.i16(3);
        w.i32(1);
        w.f32(4.0F);
        w.f32(1.0F);
        w.i32(1);
        w.i16(1);
        w.i32(9); // photons: pixel 1
      }
      std::vector<std::uint8_t> pe3_body;
      {
        ByteWriter w{pe3_body};
        w.i32(1);
        w.i32(300);
        w.i16(0);
        w.i32(1);
        out::encoding::put_uvarint(w, 299); // v3 pixel index: variable-length count
        w.i32(1);
        w.f32(7.0F);
      }
      std::vector<std::uint8_t> sum_body;
      {
        ByteWriter w{sum_body};
        w.i32(3);
        w.i32(2); // shower, telescopes
        w.i32(3);
        w.i32(0); // photo-electrons per telescope
        w.i32(7);
        w.i32(0); // pixels per telescope
        w.i16(2);
        w.i16(1);
        w.i16(3); // telescope 0: pixels 1 and 3
        w.i32(2);
        w.i32(1);                     // counts
        for (int k = 0; k < 5; ++k) { // photons, atm, atm 3-6, atm qe, atm 400
          w.f32(1.0F + k);
          w.f32(0.0F);
        }
      }
      const EventioBlock pe_t1 = make_block(photoelectron_list_type, 2, 0, pe_body);
      const EventioBlock pe_t2 = make_block(photoelectron_list_type, 3, 1, pe3_body);
      const EventioBlock mc_data = make_container(telescope_data_type, 0, 7, {pe_t1, pe_t2});
      const EventioBlock pe_sum = make_block(pe_sum_type, 2, 7, sum_body);
      const EventioBlock event7 = make_container(out::array_event_type, 0, 7, {});
      std::istringstream mc_in(bytes_of({mc_data, pe_sum, event7}));
      const InstrumentFile m = read_instrument(mc_in);
      CHECK(m.unsupported.empty() && m.skipped.empty() && m.mc_without_event.empty());
      CHECK(m.events.size() == 1 && m.events[0].mc.has_value());
      if (m.events.size() == 1 && m.events[0].mc) {
        const McEvent &mc = *m.events[0].mc;
        CHECK(mc.photoelectrons.size() == 2);
        if (mc.photoelectrons.size() == 2) {
          const PhotoElectronList &a = mc.photoelectrons[0];
          CHECK(a.telescope == 1 && a.array == 0 && a.npe == 3 && a.n_pixels == 7 && a.flags == 5);
          CHECK((a.pixels == std::vector<std::uint32_t>{1, 3}));
          CHECK((a.counts == std::vector<std::uint32_t>{2, 1}));
          CHECK((a.times == std::vector<float>{1.5F, 2.5F, 4.0F}));
          CHECK((a.amplitudes == std::vector<float>{0.5F, 0.75F, 1.0F}));
          CHECK((a.photon_pixels == std::vector<std::uint32_t>{1}));
          CHECK((a.photon_counts == std::vector<std::uint32_t>{9}));
          const PhotoElectronList &b = mc.photoelectrons[1];
          CHECK(b.telescope == 2 && b.npe == 1 && b.n_pixels == 300);
          CHECK((b.pixels == std::vector<std::uint32_t>{299}) &&
                b.times == std::vector<float>{7.0F});
        }
        CHECK(mc.pe_sum.has_value());
        if (mc.pe_sum) {
          const PhotoElectronSum &s = *mc.pe_sum;
          CHECK(s.shower_num == 3 && s.num_pe == std::vector<std::int32_t>({3, 0}));
          CHECK(s.pixel_pe.size() == 2 && s.pixel_pe[0].size() == 2);
          if (s.pixel_pe.size() == 2 && s.pixel_pe[0].size() == 2) {
            CHECK(s.pixel_pe[0][0].pixel == 1 && s.pixel_pe[0][0].pe == 2);
            CHECK(s.pixel_pe[0][1].pixel == 3 && s.pixel_pe[0][1].pe == 1);
            CHECK(s.pixel_pe[1].empty());
          }
          CHECK(s.photons == std::vector<float>({1.0F, 0.0F}));
          CHECK(s.photons_atm_400 == std::vector<float>({5.0F, 0.0F}));
        }
      }

      // Rejected: a photo-electron list whose per-pixel counts do not add up to the total.
      std::vector<std::uint8_t> bad_body = pe_body;
      bad_body[0] = 4; // npe 4 instead of 3
      const EventioBlock bad = make_block(photoelectron_list_type, 2, 0, bad_body);
      std::istringstream bad_in(bytes_of({make_container(telescope_data_type, 0, 8, {bad})}));
      CHECK(throws_with<std::runtime_error>([&] { (void)read_instrument(bad_in); }, "add up"));
    }

    // Reader rules. Unknown top-level types and unknown sub-objects of an array event are skipped
    // and counted; the rest of the file is read.
    {
      const EventioBlock run_block = out::make_run_header(run);
      const EventioBlock unknown_top = make_block(1234, 0, 0, {1, 2, 3, 4});
      const EventioBlock unknown_child = make_block(9999, 0, 0, {5, 6, 7, 8});
      const EventioBlock container = make_container(out::array_event_type, 0, 7, {unknown_child});
      std::istringstream skip_in(bytes_of({run_block, unknown_top, container}));
      const InstrumentFile f = read_instrument(skip_in);
      CHECK(f.skipped.at(1234) == 1);
      CHECK(f.skipped.at(9999) == 1);
      CHECK(f.run.has_value() && f.events.size() == 1 && f.events[0].event_id == 7);
      CHECK(f.unsupported.empty());
    }

    // Unknown versions: rejected by default, counted with skip_unsupported.
    {
      std::ostringstream cam;
      out::write_camera(cam, tel_a, m, focal_m);
      std::istringstream cam_in(cam.str());
      EventioBlock camera_block;
      obdeect::stream::EventioReader cam_reader{cam_in};
      CHECK(cam_reader.next(camera_block));
      const EventioBlock camera_v6 =
          make_block(out::camera_settings_type, 6, tel_a, camera_block.body);
      std::istringstream v6_in(bytes_of({camera_v6}));
      CHECK(throws_with<std::runtime_error>([&] { (void)read_instrument(v6_in); }, "version 6"));

      std::istringstream v6_allowed(bytes_of({camera_v6}));
      const InstrumentFile f = read_instrument(v6_allowed, ReadOptions{.skip_unsupported = true});
      CHECK(f.unsupported.at({out::camera_settings_type, 6}) == 1);
      CHECK(f.telescopes.empty()); // nothing decoded from the unknown version
    }

    // Camera settings v5 on a curved focal surface with tilted pixels: the reader decodes the
    // pixel heights and normal slopes (hessio layout: flags, heights, slopes, common shape).
    {
      std::vector<std::uint8_t> body;
      obdeect::stream::ByteWriter w{body};
      w.i32(2);
      w.f32(0.215F);
      w.f32(0.215F);
      w.f32(0.1F);
      w.f32(-0.2F);
      w.f32(0.0F);
      w.f32(0.3F);
      out::encoding::put_svarint(w, 1); // curved_surface
      out::encoding::put_svarint(w, 0); // pixels_parallel = 0: normals follow
      w.f32(0.01F);
      w.f32(-0.02F);
      w.f32(0.1F);
      w.f32(0.2F);
      w.f32(0.3F);
      w.f32(0.4F);
      out::encoding::put_svarint(w, 1); // common_pixel_shape
      out::encoding::put_svarint(w, 2); // square
      w.f32(0.0036F);
      w.f32(0.006F);
      w.i32(0);
      w.f32(0.0F);
      w.f32(0.0F);
      std::istringstream curved_in(
          bytes_of({make_block(out::camera_settings_type, 5, tel_a, body)}));
      const InstrumentFile f = read_instrument(curved_in);
      const CameraSettings &c = *f.telescopes.at(tel_a).camera;
      CHECK(c.curved_surface == 1 && c.pixels_parallel == 0);
      CHECK(c.pixel_z.size() == 2 && c.pixel_z[0] == 0.01F && c.pixel_z[1] == -0.02F);
      CHECK(c.pixel_nx.size() == 2 && c.pixel_nx[1] == 0.2F);
      CHECK(c.pixel_ny.size() == 2 && c.pixel_ny[0] == 0.3F && c.pixel_ny[1] == 0.4F);
      CHECK(c.pixel_x.size() == 2 && c.pixel_y[1] == 0.3F);
      CHECK(c.pixel_shape.size() == 2 && c.pixel_shape[0] == 2);
    }

    // Camera organisation v1 with a sector table, bytes as hessio io_hess.c writes them:
    // 7 pixels, 1 drawer, 2 gains, 1 sector; pixel 2 in sector 2; sector 0: type 1, threshold
    // 30.5, pixel threshold 0.25. A missing sector table is rejected.
    {
      std::vector<std::uint8_t> org_body;
      obdeect::stream::ByteWriter w{org_body};
      w.i32(7);
      w.i32(1);
      w.i32(2);
      w.i32(1);
      for (int i = 0; i < 7; ++i) {
        w.i16(0); // module
      }
      for (int i = 0; i < 3 * 14; ++i) {
        w.i16(0); // card, chip, channel per pixel and gain
      }
      for (int i = 0; i < 7; ++i) {
        w.i16(i == 0 ? 1 : 0); // sectors of pixel 0 (count) ...
        if (i == 0) {
          w.i16(2); // ... one sector id
        }
      }
      w.put(1, 1);  // sector type
      w.f32(30.5F); // threshold
      w.f32(0.25F); // pixel threshold
      const EventioBlock org = make_block(out::camera_organisation_type, 1, tel_a, org_body);
      std::istringstream org_in(bytes_of({org}));
      const InstrumentFile f = read_instrument(org_in);
      const CameraOrganisation &o = f.telescopes.at(tel_a).organisation.value();
      CHECK(o.n_sectors == 1 && o.sectors.size() == 7);
      CHECK(o.sectors[0] == std::vector<std::int16_t>{2} && o.sectors[1].empty());
      CHECK(o.sector_type == std::vector<std::uint8_t>{1});
      CHECK(o.sector_threshold == std::vector<float>{30.5F});
      CHECK(o.sector_pixel_threshold == std::vector<float>{0.25F});

      std::vector<std::uint8_t> short_body(org_body.begin(), org_body.end() - 9);
      const EventioBlock missing = make_block(out::camera_organisation_type, 1, tel_a, short_body);
      std::istringstream missing_in(bytes_of({missing}));
      CHECK(throws_with<std::runtime_error>([&] { (void)read_instrument(missing_in); }, "sector"));
    }

    // Trailing bytes after the last field of an object are rejected (the sizes are exact).
    {
      EventioBlock run_block = out::make_run_header(run);
      run_block.body.insert(run_block.body.end(), {0, 0, 0, 0});
      std::istringstream trailing(bytes_of({run_block}));
      CHECK(throws_with<std::runtime_error>([&] { (void)read_instrument(trailing); }, "trailing"));
    }

    // Optics section of the model: the focal lengths are written from it (flen and eff_flen). An
    // effective focal length of 0 (unknown) is written as the focal length. A focal length given
    // with the model must agree with it; without the section a focal length is required.
    {
      CameraModel with_optics = camera.model();
      with_optics.optics = Optics{28.0, 29.237};
      std::ostringstream optics_out;
      write_camera(optics_out, tel_a, with_optics, std::nullopt);
      std::istringstream optics_in(optics_out.str());
      const InstrumentFile optics_file = read_instrument(optics_in);
      const CameraSettings &c = *optics_file.telescopes.at(tel_a).camera;
      CHECK(c.focal_length == 28.0F);
      CHECK(c.effective_focal_length == static_cast<float>(29.237));

      std::ostringstream agree_out;
      write_camera(agree_out, tel_a, with_optics, 28.0);
      CHECK(agree_out.str() == optics_out.str());

      CameraModel unknown_eff = camera.model();
      unknown_eff.optics = Optics{28.0, 0.0};
      std::ostringstream unknown_out;
      write_camera(unknown_out, tel_a, unknown_eff, std::nullopt);
      std::istringstream unknown_in(unknown_out.str());
      const InstrumentFile unknown_file = read_instrument(unknown_in);
      const CameraSettings &u = *unknown_file.telescopes.at(tel_a).camera;
      CHECK(u.focal_length == 28.0F);
      CHECK(u.effective_focal_length == 28.0F);

      std::ostringstream sink;
      CHECK(rejected([&] { write_camera(sink, tel_a, with_optics, 27.0); }));
      CHECK(rejected([&] { write_camera(sink, tel_a, camera.model(), std::nullopt); }));
      CHECK(rejected([&] { write_camera(sink, tel_a, camera.model(), -1.0); }));
    }

    // Inputs that cannot be written faithfully are rejected, not dropped.
    {
      // A curved focal surface is written (its heights are in the camera settings).
      CameraModel curved = camera.model();
      curved.pixels.z[1] = 0.01;
      std::ostringstream curved_out;
      write_camera(curved_out, tel_a, curved, focal_m);
      CHECK(!curved_out.str().empty());

      // Tilted pixels of a rotated camera: the normal slopes are in the same file frame as the
      // pixel positions, R(-rotation) applied to both.
      {
        CameraModel tilted = camera.model();
        const double rotation = 0.5;
        const double tilt = 0.1;
        tilted.pixel_rotation = rotation;
        tilted.pixels.nx[1] = tilt;
        tilted.pixels.nz[1] = std::sqrt(1.0 - tilt * tilt);
        std::ostringstream tilted_out;
        write_camera(tilted_out, tel_a, tilted, focal_m);
        std::istringstream tilted_in(tilted_out.str());
        const InstrumentFile f = read_instrument(tilted_in);
        const CameraSettings &c = *f.telescopes.at(tel_a).camera;
        CHECK(c.pixels_parallel == 0);
        CHECK(c.pixel_nx.size() == tilted.pixels.size());
        if (c.pixel_nx.size() == tilted.pixels.size()) {
          const double nz = tilted.pixels.nz[1];
          CHECK_NEAR(c.pixel_nx[1], std::cos(rotation) * tilt / nz, 1e-6);
          CHECK_NEAR(c.pixel_ny[1], -std::sin(rotation) * tilt / nz, 1e-6);
          CHECK_NEAR(c.pixel_nx[0], 0.0, 1e-9);
        }
      }

      // A normal along -z cannot be written (the reader would rebuild it as +z).
      CameraModel downward = camera.model();
      downward.pixels.nx[1] = 0.0;
      downward.pixels.ny[1] = 0.0;
      downward.pixels.nz[1] = -1.0;
      std::ostringstream sink;
      CHECK(rejected([&] { write_camera(sink, tel_a, downward, focal_m); }));
      CHECK(rejected([&] { (void)make_readout(tel_a, camera.model(), 0.0, 0.0, 1, {1, 2, 3}); }));

      TelescopeSummary two_types = a1.summary;
      two_types.trigger_bits = 0x3;
      const std::vector<TelescopeSummary> s2 = {two_types, b1.summary};
      CHECK(rejected([&] { (void)make_array_event(3, config, decision1, s2, readouts1); }));

      // Reserved trigger bits (4-7 and 11-31 of teltrg_type_mask) are rejected.
      TelescopeSummary reserved = a1.summary;
      reserved.trigger_bits = 0x10;
      const std::vector<TelescopeSummary> s3 = {reserved, b1.summary};
      CHECK(rejected([&] { (void)make_array_event(3, config, decision1, s3, readouts1); }));

      // Signs of the tracking setup are +1 or -1.
      TrackingSetup bad_sign;
      bad_sign.sign_az = 0.5;
      CHECK(rejected(
          [&] { (void)make_telescope_description_blocks(tel_a, camera.model(), bad_sign); }));

      // Telescope 2 is read out by the decision but has no readout.
      CHECK(rejected(
          [&] { (void)make_array_event(3, config, decision1, summaries1, {a1.readout}); }));
    }

    // Calibration event (2028, v0; hessio write_simtel_calib_event): the array event (2010) in a
    // container whose identifier is the calibration type. The container is written by
    // write_calibration_event and read back as a calibration event (not as an array event). The
    // expected bytes are built by hand: sync tag, the 2028 header (type | version << 20, the
    // identifier, the length with the sub-object bit 30) and the 2010 item without its sync tag.
    {
      std::ostringstream cal_out;
      write_calibration_event(cal_out, 1, 7, config, decision1, summaries1, readouts1);
      const std::string cal_bytes = cal_out.str();

      const std::string array_bytes =
          bytes_of({make_array_event(7, config, decision1, summaries1, readouts1)});
      const std::string item = array_bytes.substr(4); // 2010 item: header and body, no sync tag
      auto le32 = [](std::string &out, std::uint32_t v) {
        for (int i = 0; i < 4; ++i) {
          out.push_back(static_cast<char>((v >> (8 * i)) & 0xFFU));
        }
      };
      std::string hand;
      le32(hand, 0xD41F8A37U);        // sync tag
      le32(hand, 2028U | (0U << 20)); // type 2028, version 0
      le32(hand, 1U);                 // identifier: calibration type 1 (pedestal)
      le32(hand, static_cast<std::uint32_t>(item.size()) | 0x40000000U); // length, sub-objects
      hand += item;
      CHECK(cal_bytes == hand);

      std::istringstream cal_in(cal_bytes);
      const InstrumentFile cal = read_instrument(cal_in);
      CHECK(cal.events.empty());
      CHECK(cal.skipped.empty() && cal.unsupported.empty());
      CHECK(cal.calibration_events.size() == 1);
      if (cal.calibration_events.size() == 1) {
        const CalibrationEvent &c = cal.calibration_events[0];
        CHECK(c.calibration_type == 1);
        CHECK(c.event.event_id == 7);
        CHECK(c.event.central.has_value() && c.event.telescopes.size() == readouts1.size());
        for (std::size_t i = 0; i < c.event.telescopes.size() && i < readouts1.size(); ++i) {
          const TelescopeEvent &t = c.event.telescopes[i];
          const TelescopeReadout &r = readouts1[i];
          CHECK(t.telescope == r.telescope);
          CHECK(t.adc_samples.has_value() && !t.adc_sums.has_value());
          if (t.adc_samples) {
            CHECK(t.adc_samples->samples == r.samples);
            CHECK(t.adc_samples->n_gains == r.n_gains && t.adc_samples->n_pixels == r.n_pixels);
          }
        }
      }

      // A dark event (type 0) of the same array event, and a flat-field source (type 3).
      std::ostringstream dark_out;
      write_calibration_event(dark_out, 0, 8, config, decision2, summaries2, {});
      std::ostringstream laser_out;
      write_calibration_event(laser_out, 3, 9, config, decision1, summaries1, readouts1);
      std::istringstream multi_in(dark_out.str() + laser_out.str());
      const InstrumentFile multi = read_instrument(multi_in);
      CHECK(multi.calibration_events.size() == 2);
      if (multi.calibration_events.size() == 2) {
        CHECK(multi.calibration_events[0].calibration_type == 0);
        CHECK(multi.calibration_events[0].event.event_id == 8);
        CHECK(multi.calibration_events[0].event.telescopes.empty());
        CHECK(multi.calibration_events[1].calibration_type == 3);
        CHECK(multi.calibration_events[1].event.telescopes.size() == readouts1.size());
      }

      // A central event of version 2 (the layout of version 3 without the wavefront trailer, as
      // the hessio writers of some simulation runs write it) is read; the trailer is zero.
      {
        EventioBlock array = make_array_event(4, config, decision1, summaries1, readouts1);
        std::vector<EventioBlock> children;
        for (EventioBlock child : obdeect::stream::subblocks(array)) {
          if (child.type == trigger_information_type) {
            child.body.resize(child.body.size() - 12); // azimuth, altitude, wavefront speed
            child = make_block(trigger_information_type, 2, child.ident, child.body);
          }
          children.push_back(child);
        }
        std::ostringstream v2_out;
        write_block(v2_out, make_container(array_event_type, 0, 4, children));
        std::istringstream v2_in(v2_out.str());
        const InstrumentFile v2 = read_instrument(v2_in);
        CHECK(v2.events.size() == 1 && v2.events[0].central.has_value());
        if (v2.events.size() == 1 && v2.events[0].central) {
          const CentralEvent &c = *v2.events[0].central;
          CHECK((c.triggered_telescopes == std::vector<std::uint32_t>{tel_a, tel_b}));
          CHECK(c.trigger_times.size() == 2 &&
                c.trigger_times[1] == static_cast<float>(decision1.central_time[1]));
          CHECK((c.teltrg_type_mask == std::vector<std::uint32_t>{2, 2}));
          CHECK(c.azimuth == 0.0F && c.altitude == 0.0F && c.wavefront_speed == 0.0F);
        }
      }

      // A calibration event whose version is not read is rejected; with skip_unsupported it is
      // counted and the file reads on.
      std::string wrong_version = hand;
      wrong_version[6] = static_cast<char>(0x10); // version 1 (bit 20) in the type/version word
      std::istringstream wrong_in(wrong_version);
      CHECK(throws_with<std::runtime_error>([&] { (void)read_instrument(wrong_in); }, "version"));
      std::istringstream skip_in(wrong_version);
      ReadOptions skip;
      skip.skip_unsupported = true;
      const InstrumentFile skipped_file = read_instrument(skip_in, skip);
      CHECK(skipped_file.calibration_events.empty());
      CHECK(skipped_file.unsupported.at({2028U, 1U}) == 1);
    }

    // MC blocks of an event without a triggered telescope: the shower and the MC event are written,
    // the photo-electron sum only with pe_sum (sim_telarray writes it with the array event).
    {
      TelescopeSummary untriggered;
      untriggered.telescope = 1;
      TelescopeSummary fired = untriggered;
      fired.triggered = true;
      CHECK(!any_triggered({untriggered}) && any_triggered({untriggered, fired}));

      McShower shower;
      shower.shower = 9;
      shower.primary_id = 0;
      shower.energy_gev = 2000.0;
      shower.altitude_rad = 1.0;
      const std::vector<McPeSum> sums = {McPeSum{3, 12.5, 4.0}, McPeSum{}};
      for (const bool pe_sum : {false, true}) {
        std::ostringstream mc_out;
        write_mc_event(mc_out, 9, shower, sums, true, pe_sum);
        std::istringstream mc_in(mc_out.str());
        const InstrumentFile m = read_instrument(mc_in);
        // The reader counts the shower (2020) and the MC event (2021) as skipped; the
        // photo-electron sum (2026) is MC truth without an array event.
        CHECK(m.unsupported.empty() && m.events.empty());
        CHECK(m.skipped.count(2020) == 1 && m.skipped.count(2021) == 1);
        CHECK(m.mc_without_event.count(9) == (pe_sum ? 1U : 0U));
        if (m.mc_without_event.count(9) == 1) {
          const McEvent &mc = m.mc_without_event.at(9);
          CHECK(mc.pe_sum.has_value());
          if (pe_sum && mc.pe_sum) {
            CHECK(mc.pe_sum->num_pe == std::vector<std::int32_t>({3, 0}));
            CHECK(mc.pe_sum->photons == std::vector<float>({12.5F, 0.0F}));
            CHECK(mc.pe_sum->photons_atm == std::vector<float>({0.0F, 0.0F}));
            CHECK(mc.pe_sum->photons_atm_qe == std::vector<float>({4.0F, 0.0F}));
          }
        }
      }
    }

    // Pixel list (2027, code 0) of a triggered telescope, and photo-electron lists (1208 in 1204)
    // of an MC event without an array event (the reader keeps its lists with the MC truth).
    {
      const EventioBlock pl = encoding::make_pixel_list_block(7, {3, 9, 300});
      CHECK(pl.type == 2027 && pl.version == 0 && pl.ident == 7);
      // 1 + 1 pixel count and ids as int16: count 3, then 3, 9, 300.
      CHECK((pl.body == std::vector<std::uint8_t>{3, 0, 3, 0, 9, 0, 44, 1}));
      CHECK(rejected([&] { (void)encoding::make_pixel_list_block(7, {9, 3}); }));
      CHECK(rejected([&] { (void)encoding::make_pixel_list_block(7, {3, 3}); }));
      CHECK(rejected([&] { (void)encoding::make_pixel_list_block(1000000, {3}); }));

      TelescopeReadout r;
      r.telescope = 7;
      r.n_gains = 1;
      r.n_pixels = 4;
      r.n_samples = 2;
      r.samples.assign(8, 400);
      r.trigger_pixels = {1, 3};
      std::vector<std::uint32_t> types;
      for (const EventioBlock &child :
           obdeect::stream::subblocks(encoding::make_telescope_event(5, r, true))) {
        types.push_back(child.type);
      }
      CHECK((types == std::vector<std::uint32_t>{2011, 2013, 2027}));
      types.clear();
      for (const EventioBlock &child :
           obdeect::stream::subblocks(encoding::make_telescope_event(5, r, false))) {
        types.push_back(child.type);
      }
      CHECK((types == std::vector<std::uint32_t>{2011, 2013}));

      // Photo-electron list of telescope index 1 (telescope 2 with the usual numbering): pixels 1
      // and 299 with 2 and 1 photo-electrons.
      PhotoelectronRecord pe;
      pe.index = 1;
      pe.n_pixels = 300;
      pe.npe = 3;
      pe.pixels = {1, 299};
      pe.counts = {2, 1};
      pe.times = {1.5F, 2.5F, 4.0F};
      McShower shower;
      shower.shower = 11;
      shower.primary_id = 0;
      shower.energy_gev = 500.0;
      shower.altitude_rad = 1.0;
      std::ostringstream pe_out;
      write_mc_event(pe_out, 11, shower, {McPeSum{3, 0.0, 0.0}, McPeSum{}}, true, false, {pe});
      std::istringstream pe_in(pe_out.str());
      const InstrumentFile pm = read_instrument(pe_in);
      CHECK(pm.mc_without_event.count(11) == 1);
      if (pm.mc_without_event.count(11) == 1) {
        const McEvent &mc = pm.mc_without_event.at(11);
        CHECK(mc.photoelectrons.size() == 1);
        if (mc.photoelectrons.size() == 1) {
          const PhotoElectronList &a = mc.photoelectrons[0];
          CHECK(a.array == 0 && a.telescope == 2 && a.npe == 3 && a.n_pixels == 300);
          CHECK((a.pixels == std::vector<std::uint32_t>{1, 299}));
          CHECK((a.counts == std::vector<std::uint32_t>{2, 1}));
          CHECK((a.times == std::vector<float>{1.5F, 2.5F, 4.0F}));
        }
      }
      // Without a list the MC event has no photo-electron lists.
      std::ostringstream none_out;
      write_mc_event(none_out, 12, shower, {McPeSum{}, McPeSum{}}, true, true, {});
      std::istringstream none_in(none_out.str());
      const InstrumentFile nm = read_instrument(none_in);
      CHECK(nm.mc_without_event.count(12) == 1 &&
            nm.mc_without_event.at(12).photoelectrons.empty());
    }

    // MC truth in hessio units (io_hess.h): azimuth N->E in rad, first interaction height (m,
    // absolute value), core position (m). The bodies are read back as little-endian float32 values.
    {
      auto f32_at = [](const std::vector<std::uint8_t> &body, std::size_t offset) {
        std::uint32_t u = 0;
        for (std::size_t b = 0; b < 4; ++b) {
          u |= static_cast<std::uint32_t>(body[offset + b]) << (8 * b);
        }
        float f = 0.0F;
        std::memcpy(&f, &u, sizeof f);
        return f;
      };
      // sim_skeleton.c:809 with the array rotation equal to the CORSIKA azimuth: 180 deg = pi.
      CHECK(std::abs(hessio_azimuth(-0.0753F, -0.0753F) - std::numbers::pi) < 1e-6);
      CHECK(std::abs(hessio_azimuth(1.2, 0.25) - (std::numbers::pi - 0.95)) < 1e-12);
      CHECK(hessio_azimuth(0.0, 0.0) >= 0.0 && hessio_azimuth(0.0, 0.0) < 2.0 * std::numbers::pi);
      CHECK(std::abs(hessio_azimuth(0.0, 0.0) - std::numbers::pi) < 1e-12);

      McShower s;
      s.shower = 3;
      s.primary_id = 0;
      s.energy_gev = 2000.0;
      s.azimuth_rad = std::numbers::pi;
      s.altitude_rad = 1.0;
      s.first_interaction_m = 17836.63;
      s.core_x_m = 17.26;
      s.core_y_m = -124.05;
      const auto shower_body = make_mc_shower_block(s).body;
      CHECK(f32_at(shower_body, 4) == 2.0F);                                 // energy, TeV
      CHECK(f32_at(shower_body, 8) == static_cast<float>(std::numbers::pi)); // azimuth, rad
      CHECK(f32_at(shower_body, 20) == 17836.63F);                           // first interaction, m
      // An unknown height (NaN) is written as NaN; an infinite one is rejected.
      McShower unknown = s;
      unknown.first_interaction_m = std::numeric_limits<double>::quiet_NaN();
      CHECK(std::isnan(f32_at(make_mc_shower_block(unknown).body, 20)));
      unknown.first_interaction_m = std::numeric_limits<double>::infinity();
      CHECK(throws_with([&] { (void)make_mc_shower_block(unknown); }, "first interaction height"));
      const auto event_body = make_mc_event_block(7, s).body;
      CHECK(f32_at(event_body, 4) == 17.26F);   // core x, m
      CHECK(f32_at(event_body, 8) == -124.05F); // core y, m
    }

    // An array of more than 32 telescopes: the trigger and data patterns of the central event have
    // 32 bits (bit i is the i-th telescope of the configuration; later telescopes appear in the
    // lists only), and the lists and the telescope events are complete.
    {
      const CompiledCamera many(camera_fixtures::hex7());
      constexpr std::size_t n_array = 40;
      constexpr std::uint32_t first_id = 100;
      const std::vector<std::size_t> dark = {5, 35}; // no light: neither trigger nor readout
      ArrayTriggerConfig big;
      std::vector<std::uint32_t> ids;
      for (std::size_t i = 0; i < n_array; ++i) {
        const auto id = first_id + static_cast<std::uint32_t>(i);
        ids.push_back(id);
        big.telescopes.push_back(ArrayTelescope{
            .telescope = id, .x = 10.0 * static_cast<double>(i), .y = 0.0, .z = 0.0});
      }
      big.groups = {CoincidenceGroup{
          .telescopes = ids, .multiplicity = 2, .window = 50.0, .hard_stereo = false}};
      big.pointing_azimuth = 0.0;
      big.pointing_zenith = 0.0;

      const std::vector<PhotonChunk> light = {photons(200, 0.0, 0.0, 10.0)};
      std::vector<TelescopeSummary> summaries;
      std::vector<TelescopeReadout> readouts;
      std::vector<std::uint32_t> lit_ids;
      std::uint32_t pattern = 0;
      for (std::size_t i = 0; i < n_array; ++i) {
        const bool is_dark = std::find(dark.begin(), dark.end(), i) != dark.end();
        const Simulated s =
            simulate(many, ids[i], 1, is_dark ? std::vector<PhotonChunk>{} : light, 1);
        CHECK(s.triggered == !is_dark);
        summaries.push_back(s.summary);
        if (s.triggered) {
          readouts.push_back(s.readout);
          lit_ids.push_back(ids[i]);
          if (i < 32) {
            pattern |= 1U << i;
          }
        }
      }
      CHECK(lit_ids.size() == n_array - dark.size());
      CHECK(pattern == 0xFFFFFFDFU); // all of the first 32 telescopes but the dark telescope 5

      const ArrayDecision decision = decide(big, summaries);
      CHECK(decision.accepted);
      std::size_t read_out = 0;
      for (const auto flag : decision.readout) {
        read_out += flag != 0 ? 1 : 0;
      }
      CHECK(read_out == lit_ids.size());

      std::ostringstream out_stream;
      write_array_event(out_stream, 9, big, decision, summaries, readouts);
      std::istringstream in(out_stream.str());
      const InstrumentFile file = read_instrument(in);
      CHECK(file.skipped.empty() && file.unsupported.empty());
      CHECK(file.events.size() == 1);
      if (file.events.size() == 1) {
        const ArrayEvent &e = file.events[0];
        CHECK(e.central.has_value());
        if (e.central) {
          const CentralEvent &c = *e.central;
          CHECK(c.trigger_pattern == pattern && c.data_pattern == pattern);
          CHECK(c.triggered_telescopes == lit_ids);
          CHECK(c.telescopes_with_data == lit_ids);
          CHECK(c.trigger_times.size() == lit_ids.size());
          CHECK(c.teltrg_type_mask.size() == lit_ids.size());
        }
        // Telescope events of the telescopes from 32 on are written like the others.
        CHECK(e.telescopes.size() == lit_ids.size());
        std::vector<std::uint32_t> written;
        for (const TelescopeEvent &t : e.telescopes) {
          written.push_back(t.telescope);
        }
        CHECK(written == lit_ids);
      }

      // The writer rejects an array without telescopes, not one with more than 32.
      CHECK(rejected(
          [&] { (void)make_array_event(1, ArrayTriggerConfig{}, ArrayDecision{}, {}, {}); }));
    }
  });
}
