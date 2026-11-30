#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/eventio_input.hpp"
#include "obdeect/camera/eventio_output.hpp"

#include "obdeect/stream/eventio.hpp"
#include "obdeect/stream/photons.hpp"

#include <cmath>
#include <cstdint>
#include <numbers>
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

// Camera run of one telescope: photons, local trigger and readout of its own trigger.
struct Simulated {
  TelescopeSummary summary;
  TelescopeReadout readout;
  bool triggered{false};
};

Simulated simulate(const CompiledCamera &camera, std::uint32_t telescope, std::uint32_t event,
                   const std::vector<PhotonChunk> &chunks, std::uint32_t local_count) {
  const EventKey key{11, event, telescope, 0};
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

// ADC sums of a readout computed from its samples: per gain and pixel, over all samples.
std::vector<std::int64_t> sums_of(const TelescopeReadout &r) {
  std::vector<std::int64_t> sums;
  for (std::size_t array = 0; array < std::size_t{r.n_gains} * r.n_pixels; ++array) {
    std::int64_t sum = 0;
    for (std::size_t k = 0; k < r.n_samples; ++k) {
      sum += r.samples[array * r.n_samples + k];
    }
    sums.push_back(sum);
  }
  return sums;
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
    config.telescopes = {ArrayTelescope{tel_a, 0.0, 0.0, 0.0},
                         ArrayTelescope{tel_b, 40.0, 0.0, 0.0}};
    config.groups = {CoincidenceGroup{{tel_a, tel_b}, 2, 20.0, false}};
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
        CHECK(c.pixel_shape[i] == static_cast<std::int32_t>(PixelShape::hexagon));
      }
      const double area = (0.05 / 2.0) * (0.05 / 2.0) * 6.0 / std::sqrt(3.0);
      CHECK(c.pixel_area.size() == n_pixels && std::abs(c.pixel_area[0] - area) < 1e-9);
      CHECK(c.n_mirrors == 0 && c.mirror_area == 0.0F && c.camera_rotation == 0.0F);

      const CameraOrganisation &o = *d.organisation;
      CHECK(o.n_pixels == 7 && o.n_drawers == 1 && o.n_gains == 2);
      CHECK(o.module.size() == n_pixels && o.card.size() == 2 * n_pixels);
      CHECK(o.chip.size() == 2 * n_pixels && o.channel.size() == 2 * n_pixels);
      CHECK(o.sector_count.size() == n_pixels);

      // Pixel settings: no HV DAC values, no drawer entries, time slice 1 ns, sum bins = samples.
      const PixelSettings &p = *d.pixel_settings;
      CHECK(p.setup_id == 0 && p.trigger_mode == 0 && p.min_pixel_multiplicity == 0);
      CHECK(p.hv_dac.size() == n_pixels && p.time_slice == 1.0F);
      CHECK(p.sum_bins == static_cast<std::int32_t>(n_samples));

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
        CHECK(t.header.has_value() && t.adc_sums.has_value() && t.adc_samples.has_value());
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
        if (t.adc_sums) {
          const AdcSums &s = *t.adc_sums;
          CHECK(s.n_gains == 2 && s.n_pixels == n_pixels);
          CHECK(s.sums == sums_of(r)); // pedestal included
        }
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

    // Event 2: no trigger, so an empty central event and no telescope events or positions.
    {
      const ArrayEvent &e = file.events[1];
      CHECK(e.event_id == 2);
      CHECK(e.central.has_value());
      if (e.central) {
        CHECK(e.central->trigger_pattern == 0 && e.central->data_pattern == 0);
        CHECK(e.central->triggered_telescopes.empty() && e.central->trigger_times.empty());
        CHECK(e.central->telescopes_with_data.empty() && e.central->teltrg_type_mask.empty());
      }
      CHECK(e.telescopes.empty() && e.tracking.empty());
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
      const EventioBlock camera_v5 =
          make_block(out::camera_settings_type, 5, tel_a, camera_block.body);
      std::istringstream v5_in(bytes_of({camera_v5}));
      CHECK(throws_with<std::runtime_error>([&] { (void)read_instrument(v5_in); }, "version 5"));

      std::istringstream v5_allowed(bytes_of({camera_v5}));
      const InstrumentFile f = read_instrument(v5_allowed, ReadOptions{true});
      CHECK(f.unsupported.at({out::camera_settings_type, 5}) == 1);
      CHECK(f.telescopes.empty()); // nothing decoded from the unknown version
    }

    // A layout that is not decoded (a camera organisation with a sector table) is rejected, or
    // skipped and counted with skip_unsupported.
    {
      std::vector<std::uint8_t> org_body;
      obdeect::stream::ByteWriter w{org_body};
      w.i32(7); // pixels
      w.i32(1); // drawers
      w.i32(2); // gains
      w.i32(1); // sectors: not decoded
      const EventioBlock org = make_block(out::camera_organisation_type, 1, tel_a, org_body);
      std::istringstream org_in(bytes_of({org}));
      CHECK(throws_with<std::runtime_error>([&] { (void)read_instrument(org_in); }, "sectors"));
      std::istringstream org_skip(bytes_of({org}));
      const InstrumentFile f = read_instrument(org_skip, ReadOptions{true});
      CHECK(f.unsupported.at({out::camera_organisation_type, 1}) == 1);
      CHECK(f.telescopes.empty());
    }

    // Trailing bytes after the last field of an object are rejected (the sizes are exact).
    {
      EventioBlock run_block = out::make_run_header(run);
      run_block.body.insert(run_block.body.end(), {0, 0, 0, 0});
      std::istringstream trailing(bytes_of({run_block}));
      CHECK(throws_with<std::runtime_error>([&] { (void)read_instrument(trailing); }, "trailing"));
    }

    // Inputs that cannot be written faithfully are rejected, not dropped.
    {
      CameraModel curved = camera.model();
      curved.pixels.z[1] = 0.01;
      std::ostringstream sink;
      CHECK(rejected([&] { write_camera(sink, tel_a, curved, focal_m); }));
      CHECK(rejected([&] { (void)make_readout(tel_a, camera.model(), 0.0, 0.0, 1, {1, 2, 3}); }));

      // A pixel rotation has no field in camera settings: cam_rot rotates the image frame.
      CameraModel rotated = camera.model();
      rotated.pixel_rotation = 0.1;
      CHECK(rejected([&] { write_camera(sink, tel_a, rotated, focal_m); }));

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
  });
}
