#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/simulate.hpp"
#include "obdeect/camera/telescope.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <vector>

using namespace obdeect::camera;
using obdeect::stream::Column;
using obdeect::stream::Frame;
using obdeect::stream::PhotonChunk;

namespace {

// n unit-weight photons at (x, y), normal incidence, 400 nm, time t; photon ids from `first`.
PhotonChunk photons(std::size_t n, double x, double y, double t, std::uint64_t first) {
  PhotonChunk c;
  c.frame = Frame::camera;
  c.first_index = first;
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

struct Run {
  LocalTrigger local;
  std::vector<std::uint16_t> samples;
};

Run run(const CompiledCamera &camera, const std::vector<PhotonChunk> &chunks, const EventKey &key,
        bool nsb, double forced_time = 0.0) {
  TelescopeWorkspace ws;
  begin_task(ws);
  for (const PhotonChunk &c : chunks) {
    add_photons(camera, c, key, ws);
  }
  Run r;
  r.local = local_trigger(camera, key, nsb, ws);
  readout(camera, key, r.local.trigger.triggered ? r.local.trigger.time : forced_time, ws,
          r.samples);
  return r;
}

} // namespace

int main() {
  return run_checks([] {
    const EventKey key{.seed = 11, .event = 3, .telescope = 1, .reuse = 0};
    const CompiledCamera camera(camera_fixtures::hex7());
    const std::size_t n_samples = camera.model().electronics.n_samples;
    const std::size_t per_gain = camera.model().pixels.size() * n_samples;

    // No light, no NSB, no noise: no trigger and pedestal-only samples.
    {
      const Run r = run(camera, {}, key, false);
      CHECK(!r.local.trigger.triggered);
      CHECK(r.local.primary_photoelectrons == 0);
      CHECK(r.samples.size() == 2 * per_gain);
      bool pedestal = true;
      for (const std::uint16_t v : r.samples) {
        pedestal = pedestal && v == 400;
      }
      CHECK(pedestal);
    }

    // 200 photons in pixel 0 (QE 0.3 -> about 60 photoelectrons, 2 mV each, threshold 20 mV).
    // All PEs lie in [10, 10.06) ns, so the discriminator pulses start at the FADC bin 10 ns.
    // The shape onset is 0.25 ns, so the 20 mV crossing falls on the
    // sub-bin grid at 10.00 ns (trigger path, trace frame; no report offset here).
    // Times are on the event grid: the PE bin starts at the FADC bin of the grid that holds 10 ns
    // (grid origin + floor(10 ns - origin)). The grid origin is the event's time origin (the
    // median PE time minus fadc_delay) plus trace_start; the times are photon-frame times.
    const std::vector<PhotonChunk> one = {photons(200, 0.0, 0.0, 10.0, 0)};
    const Run lit = run(camera, one, key, false);
    const double origin = lit.local.time_origin + camera.model().electronics.trace_start;
    const double bin = origin + std::floor(10.0 - origin);
    CHECK(lit.local.trigger.triggered);
    CHECK(lit.local.primary_photoelectrons > 30);
    CHECK(lit.local.trigger.time >= bin && lit.local.trigger.time < bin + 0.25);
    // The event's time origin is the median PE time minus fadc_delay .
    CHECK(lit.local.time_origin < 10.0);
    // Trigger path and readout of one realization share the event grid: the trigger time lies on
    // the trigger grid of the origin, and the readout window on its FADC grid, inside the trace.
    {
      const Electronics &e = camera.model().electronics;
      const double steps = (lit.local.trigger.time - origin) / camera.model().trigger.time_step;
      CHECK(std::abs(steps - std::round(steps)) < 1e-9);
      const double start = readout_start(e, origin, lit.local.trigger.time);
      const double bins = (start - origin) * e.sampling_rate;
      CHECK(std::abs(bins - std::round(bins)) < 1e-9);
      CHECK(start >= e.trace_start - 1.0 && start <= e.trace_start + e.trace_length);
    }
    {
      // Discriminator frame: with trigger_path_offset = -2 ns the reported time is 2 ns later
      // (the trigger time is trace time - trigger_path_offset).
      CameraModel shifted = camera_fixtures::hex7();
      shifted.electronics.trigger_path_offset = -2.0;
      const CompiledCamera disc_camera(shifted);
      const Run r = run(disc_camera, one, key, false);
      CHECK(r.local.trigger.triggered);
      CHECK(r.local.trigger.time >= bin + 2.0 && r.local.trigger.time < bin + 2.25);
    }
    {
      // Readout window from trigger time - 10 ns: the pulse peak of pixel 0 is the largest
      // sample, above pedestal in both gains; other pixels stay at pedestal.
      const std::uint16_t *high = lit.samples.data();
      const std::uint16_t *low = lit.samples.data() + per_gain;
      CHECK(adc_sum(high, 0, n_samples, 400.0) > 100.0);
      CHECK(adc_sum(low, 0, n_samples, 400.0) > 5.0);
      CHECK(adc_sum(high, 0, n_samples, 400.0) > 10.0 * adc_sum(low, 0, n_samples, 400.0));
      CHECK(adc_sum(high + n_samples, 0, n_samples, 400.0) == 0.0);
    }

    // Chunking and chunk order do not change the result.
    {
      PhotonChunk a = photons(80, 0.0, 0.0, 10.0, 0);
      PhotonChunk b = photons(120, 0.0, 0.0, 10.0, 80);
      for (std::size_t i = 0; i < 120; ++i) {
        b[Column::t][i] = one[0][Column::t][80 + i];
      }
      const Run split = run(camera, {b, a}, key, false);
      CHECK(split.local.trigger.triggered == lit.local.trigger.triggered);
      CHECK(split.local.trigger.time == lit.local.trigger.time);
      CHECK(split.local.primary_photoelectrons == lit.local.primary_photoelectrons);
      CHECK(split.samples == lit.samples);
    }

    // Another event key gives another realization.
    {
      const Run other =
          run(camera, one, EventKey{.seed = 11, .event = 4, .telescope = 1, .reuse = 0}, false);
      CHECK(other.samples != lit.samples);
    }

    // NSB from the model rates: background photoelectrons, deterministic.
    {
      CameraModel m = camera_fixtures::hex7();
      for (double &rate : m.pixels.nsb_rate) {
        rate = 0.05;
      }
      const CompiledCamera nsb_camera(m);
      const Run a = run(nsb_camera, {}, key, true, 30.0);
      const Run b = run(nsb_camera, {}, key, true, 30.0);
      CHECK(a.local.nsb_photoelectrons > 0);
      CHECK(a.local.primary_photoelectrons == 0);
      CHECK(a.samples == b.samples);
      const Run off = run(nsb_camera, {}, key, false, 30.0);
      CHECK(off.local.nsb_photoelectrons == 0);
    }

    // Majority: two pixels with light trigger, one does not.
    {
      CameraModel m = camera_fixtures::hex7();
      m.trigger.kind = TriggerKind::majority;
      m.trigger.threshold = 10.0;
      m.trigger.groups[0].multiplicity = 2;
      const CompiledCamera majority(m);
      CHECK(!run(majority, one, key, false).local.trigger.triggered);
      const std::vector<PhotonChunk> two = {photons(200, 0.0, 0.0, 10.0, 0),
                                            photons(200, 0.0, 0.05, 10.0, 200)};
      CHECK(run(majority, two, key, false).local.trigger.triggered);
    }

    // Digital sum on the FADC samples of the first gain (step = 1 / sampling rate, with noise):
    // the trigger path and the readout share one noise realization.
    {
      CameraModel m = camera_fixtures::hex7();
      m.trigger.kind = TriggerKind::digital_sum;
      m.trigger.time_step = 1.0;
      m.trigger.threshold = 200.0; // counts above pedestal summed over the group
      m.electronics.gains[0].noise = 1.0;
      const CompiledCamera digital(m);
      const Run r = run(digital, one, key, false);
      CHECK(r.local.trigger.triggered);
      CHECK(!run(digital, {}, key, false).local.trigger.triggered);
      CameraModel wrong = m;
      wrong.trigger.time_step = 0.5;
      CHECK(throws_with([&] { const CompiledCamera c(wrong); }, "1 / sampling_rate"));
    }

    // A readout window outside the trace is clamped into it.
    // Trace -20 to 100 ns at 1 GHz (120 samples), 40 samples read out,
    // readout_offset -10 ns: before the trace the first window, after it the last one.
    {
      const Electronics &e = camera.model().electronics;
      CHECK_NEAR(readout_start(e, e.trace_start, -15.0), -20.0, 1e-12);
      CHECK_NEAR(readout_start(e, e.trace_start, 30.0), 20.0, 1e-12);
      CHECK_NEAR(readout_start(e, e.trace_start, 200.0), 60.0, 1e-12);
      // The grid origin of an event shifts the window grid with it (per-event FADC phase).
      CHECK_NEAR(readout_start(e, e.trace_start - 0.25, 30.0), 19.75, 1e-12);
    }

    // Fractional weights are rejected unless allowed (variance against unthinned light).
    {
      PhotonChunk c = photons(4, 0.0, 0.0, 10.0, 0);
      c[Column::w][1] = 2.5F;
      TelescopeWorkspace ws;
      begin_task(ws);
      CHECK(throws_with([&] { add_photons(camera, c, key, ws); }, "allow_weighted"));
      add_photons(camera, c, key, ws, true);
      CHECK(ws.counts.rows == 4);
    }

    // Trigger-path window (electronics.trigger_path_offset in ns, here
    // -3 ns). A photoelectron at -2.5 ns with a 100 mV triangle of half width 1 ns is 50 mV at -3
    // ns and above the 40 mV threshold from then on. The trigger is found at the window start, -3
    // ns, when the window is moved; with the window at the trace start (0 ns) there is no trigger.
    {
      CameraModel m = camera_fixtures::hex7();
      m.spe.amplitude_pdf = Curve{.x = {0.999999, 1.0, 1.000001}, .y = {0.0, 1.0, 0.0}};
      m.electronics.trace_start = 0.0;
      m.electronics.trace_length = 20.0;
      m.electronics.n_samples = 20; // the readout lies in the 20 ns trace
      m.trigger.pulse_shape = Curve{.x = {-1.0, 0.0, 1.0}, .y = {0.0, 1.0, 0.0}};
      m.trigger.amplitude = 100.0;
      m.trigger.threshold = 40.0;
      m.trigger.time_step = 0.25;
      // Geometry in the event's grid frame: the PE sits 2.5 ns before the grid origin. The grid
      // origin of a calibration event is -fadc_delay + trace_start (no photoelectron dependence),
      // so the case is the same for every event key.
      const EventKey key{.seed = 1, .event = 1, .telescope = 0, .reuse = 0};
      const auto local_for = [&m, &key](double offset) {
        CameraModel c = m;
        c.electronics.trigger_path_offset = offset;
        const CompiledCamera camera(c);
        const double origin =
            -fadc_delay(camera.model(), key) + camera.model().electronics.trace_start;
        TelescopeWorkspace ws;
        begin_task(ws);
        ws.photoelectrons.pixel.push_back(0);
        ws.photoelectrons.time.push_back(origin - 2.5);
        ws.photoelectrons.photon.push_back(0);
        return local_trigger(camera, key, false, ws, true);
      };
      // The PE (bin -3 ns) gives 50 mV at the window start -3 ns (grid frame). The reported time
      // is in the discriminator frame, grid - trigger_path_offset = -3 + 3 = 0 ns from the
      // origin.
      const double origin = -fadc_delay(m, key) + m.electronics.trace_start;
      const LocalTrigger shifted = local_for(-3.0);
      CHECK(shifted.trigger.triggered);
      CHECK_NEAR(shifted.trigger.time, origin, 1e-9);
      CHECK(!local_for(0.0).trigger.triggered);
      // Trigger-path window length (electronics.trigger_length, sim_telarray disc_bins): a PE
      // 30 ns after the grid origin lies beyond the 20 ns trace and is seen only by a window of
      // 40 ns. A window shorter than the trace does not see a PE at 15 ns.
      const auto local_with_length = [&m, &key](double length, double pe_time) {
        CameraModel c = m;
        c.electronics.trigger_length = length;
        const CompiledCamera camera(c);
        const double origin =
            -fadc_delay(camera.model(), key) + camera.model().electronics.trace_start;
        TelescopeWorkspace ws;
        begin_task(ws);
        ws.photoelectrons.pixel.push_back(0);
        ws.photoelectrons.time.push_back(origin + pe_time);
        ws.photoelectrons.photon.push_back(0);
        return local_trigger(camera, key, false, ws, true);
      };
      CHECK(!local_with_length(0.0, 30.0).trigger.triggered);
      CHECK(!local_with_length(20.0, 30.0).trigger.triggered);
      CHECK(local_with_length(40.0, 30.0).trigger.triggered);
      CHECK(local_with_length(0.0, 15.0).trigger.triggered);
      CHECK(!local_with_length(10.0, 15.0).trigger.triggered);
      // Digital sums are evaluated on the FADC samples of the trace, which cannot move.
      CameraModel digital = m;
      digital.electronics.trigger_path_offset = -3.0;
      digital.trigger.kind = TriggerKind::digital_sum;
      digital.trigger.time_step = 1.0;
      CHECK(throws_with([&] { const CompiledCamera c(digital); }, "digital sums"));
    }

    // Digital-sum pedestal with NSB (the pedestal plus the NSB baseline of the pixel). Hand value:
    // amplitude 4 counts per PE x rate
    // 0.5 GHz x 10 ns pulse area = 20 counts per sample, so the DC-coupled pedestal is 100 + 20 =
    // 120. With AC coupling the baseline is removed from the samples and the pedestal stays 100.
    {
      CameraModel m = camera_fixtures::hex7();
      Electronics &e = m.electronics;
      e.trace_start = 0.0;
      e.trace_length = 1000.0;
      e.gains[0].pedestal = 100.0;
      e.gains[0].amplitude = 4.0;
      e.gains[0].noise = 0.0;
      e.gains[0].max_signal = 10000.0;
      e.gains[0].pulse_shape = Curve{.x = {0.0, 10.0}, .y = {1.0, 1.0}}; // area 10 ns
      for (double &rate : m.pixels.nsb_rate) {
        rate = 0.5;
      }
      m.trigger.kind = TriggerKind::digital_sum;
      m.trigger.time_step = 1.0;
      m.trigger.threshold = 0.0;
      m.trigger.clipping = 0.0;
      const CompiledCamera dc(m);
      const EventKey k{.seed = 99, .event = 3, .telescope = 1, .reuse = 0};
      const std::size_t n_pix = m.pixels.size();
      const std::size_t n = 1000;

      PixelPulses pulses;
      build_pulses(m, dc.spe(), nullptr, nullptr, 0, k, true, 0.0, pulses);
      std::vector<double> pedestal;
      digital_pedestal(m, pulses, pedestal);
      CHECK_NEAR(pedestal[0], 120.0, 1e-12);
      CHECK_NEAR(pedestal[6], 120.0, 1e-12);

      // Mean of (samples - pedestal) over the trace is ~0 with the per-pixel pedestal; with the
      // common pedestal alone it is the 20-count baseline. Counts are truncated.
      std::vector<std::uint16_t> counts;
      digitize_samples(m, pulses, 0, 0, n, k, counts);
      std::vector<double> signal(counts.begin(), counts.end());
      TriggerInput in;
      in.signal = signal.data();
      in.n_pixels = n_pix;
      in.n_steps = n;
      in.dt = 1.0;
      in.pedestal = 100.0;
      in.pixel_pedestal = pedestal.data();
      std::vector<std::int64_t> z;
      digital_samples(m.trigger, m.pixels, m.electronics.sampling_rate, in, z);
      double sum = 0.0;
      for (std::size_t j = 0; j < n; ++j) {
        sum += static_cast<double>(z[j]);
      }
      CHECK(std::abs(sum / static_cast<double>(n)) < 3.0);
      in.pixel_pedestal = nullptr;
      digital_samples(m.trigger, m.pixels, m.electronics.sampling_rate, in, z);
      sum = 0.0;
      for (std::size_t j = 0; j < n; ++j) {
        sum += static_cast<double>(z[j]);
      }
      CHECK(sum / static_cast<double>(n) > 15.0);

      // AC coupling: the samples carry no baseline, the pedestal stays 100.
      CameraModel ac = m;
      ac.electronics.fadc_ac_coupled = true;
      const CompiledCamera ac_camera(ac);
      PixelPulses ac_pulses;
      build_pulses(ac, ac_camera.spe(), nullptr, nullptr, 0, k, true, 0.0, ac_pulses);
      std::vector<double> ac_pedestal;
      digital_pedestal(ac, ac_pulses, ac_pedestal);
      CHECK_NEAR(ac_pedestal[0], 100.0, 1e-12);
      // Without NSB in the signal there is no baseline in the pedestal either.
      PixelPulses no_nsb;
      build_pulses(m, dc.spe(), nullptr, nullptr, 0, k, false, 0.0, no_nsb);
      std::vector<double> dark;
      digital_pedestal(m, no_nsb, dark);
      CHECK_NEAR(dark[0], 100.0, 1e-12);
      // SiPM saturation scales the NSB pulses of the pixel, so it scales the baseline too:
      // saturation 0.5 gives a DC pedestal of 100 + 0.5 x 20 = 110.
      pulses.saturation.assign(n_pix, 1.0);
      pulses.saturation[0] = 0.5;
      digital_pedestal(m, pulses, pedestal);
      CHECK_NEAR(pedestal[0], 110.0, 1e-12);
      CHECK_NEAR(pedestal[1], 120.0, 1e-12);
    }

    // Time origin (median photoelectron time minus fadc_delay). The median: odd n the
    // middle value, even n the mean of the upper pair t[n/2], t[n/2 + 1] (n >= 4), n = 2 the mean.
    {
      std::vector<double> scratch;
      const double odd[] = {3.0, 1.0, 2.0};
      const double even4[] = {4.0, 1.0, 3.0, 2.0};
      const double pair[] = {1.0, 3.0};
      CHECK_NEAR(median_arrival_time(scratch, odd, 3), 2.0, 1e-12);
      CHECK_NEAR(median_arrival_time(scratch, even4, 4), 3.5, 1e-12); // (t[2] + t[3]) / 2, sorted
      CHECK_NEAR(median_arrival_time(scratch, pair, 2), 2.0, 1e-12);
      CHECK_NEAR(median_arrival_time(scratch, odd, 1), 3.0, 1e-12);
      // Ties do not matter for the value.
      const double ties[] = {5.0, 5.0, 5.0, 5.0, 1.0};
      CHECK_NEAR(median_arrival_time(scratch, ties, 5), 5.0, 1e-12);
    }

    // Time origin of the events: photoelectron events take median - fadc_delay (one PE: its own
    // median); events without photoelectrons take 0 and draw no phase; calibration events take
    // -fadc_delay whatever the photoelectrons.
    {
      const CompiledCamera camera(camera_fixtures::hex7());
      const CameraModel &m = camera.model();
      const EventKey key{.seed = 5, .event = 9, .telescope = 2, .reuse = 0};
      const double delay = fadc_delay(m, key);
      const double interval = 1.0 / m.electronics.sampling_rate;
      const double bins = std::round(m.electronics.trace_length * m.electronics.sampling_rate);
      CHECK_NEAR(delay, (0.2 * bins + 1.5) * interval + fadc_sampling_phase(key, interval), 1e-12);
      TelescopeWorkspace ws;
      begin_task(ws);
      const LocalTrigger empty = local_trigger(camera, key, false, ws);
      CHECK(empty.time_origin == 0.0);
      begin_task(ws);
      ws.photoelectrons.pixel.push_back(0);
      ws.photoelectrons.time.push_back(40.0);
      ws.photoelectrons.photon.push_back(0);
      const LocalTrigger one = local_trigger(camera, key, false, ws);
      CHECK_NEAR(one.time_origin, 40.0 - delay, 1e-12);
      begin_task(ws);
      ws.photoelectrons.pixel.push_back(0);
      ws.photoelectrons.time.push_back(40.0);
      ws.photoelectrons.photon.push_back(0);
      const LocalTrigger calibration = local_trigger(camera, key, false, ws, true);
      CHECK_NEAR(calibration.time_origin, -delay, 1e-12);
    }

    // Shift invariance: the same shower-like light at t and at t + 500 ns gives the same trigger,
    // trigger time and readout in the event's ADC frame (time origin = median - fadc_delay), with
    // NSB on. Photon-frame times differ by the shift.
    {
      CameraModel m = camera_fixtures::hex7();
      m.electronics.trace_start = 0.0;
      m.electronics.photon_delay = 19.0;
      m.electronics.trace_length = 75.0 / 1.0; // fadc_bins = 75 at 1 GHz
      m.electronics.n_samples = 40;
      m.electronics.gains[0].pedestal = 400.0;
      m.electronics.gains[0].noise = 1.0;
      m.spe.amplitude_pdf = Curve{.x = {0.999, 1.0, 1.001}, .y = {0.0, 1.0, 0.0}};
      m.trigger.kind = TriggerKind::analog_sum;
      m.trigger.time_step = 0.25;
      m.trigger.threshold = 20.0;
      m.trigger.pulse_shape = Curve{.x = {-4.0, 0.0, 4.0}, .y = {0.0, 1.0, 0.0}};
      m.trigger.amplitude = 2.0;
      m.electronics.trigger_path_offset = -2.0;
      m.electronics.nsb_autoscale_airmass = {0.0, 0.0};
      const CompiledCamera camera(m);
      const EventKey key{.seed = 31, .event = 4, .telescope = 1, .reuse = 0};
      const auto shower = [](double t) {
        std::vector<PhotonChunk> chunks;
        chunks.push_back(photons(150, 0.0, 0.0, t, 0));
        chunks.push_back(photons(90, 0.0, 0.0, t + 12.0, 150));
        chunks.push_back(photons(60, 0.02, 0.01, t + 30.0, 240));
        return chunks;
      };
      const Run base = run(camera, shower(0.0), key, true);
      const Run late = run(camera, shower(500.0), key, true);
      CHECK(base.local.trigger.triggered);
      CHECK(late.local.trigger.triggered == base.local.trigger.triggered);
      CHECK_NEAR(late.local.time_origin - base.local.time_origin, 500.0, 1e-9);
      CHECK_NEAR(late.local.trigger.time - late.local.time_origin,
                 base.local.trigger.time - base.local.time_origin, 1e-9);
      CHECK(late.local.trigger.first_group == base.local.trigger.first_group);
      CHECK(late.local.primary_photoelectrons == base.local.primary_photoelectrons);
      CHECK(late.local.nsb_photoelectrons == base.local.nsb_photoelectrons);
      CHECK(late.samples == base.samples);
      // The readout window starts inside the trace, in the ADC frame of the event.
      const double grid_base = base.local.time_origin + m.electronics.trace_start;
      const double start_adc =
          readout_start(m.electronics, grid_base, base.local.trigger.time) - base.local.time_origin;
      CHECK(start_adc >= m.electronics.trace_start - 1e-9);
      CHECK(start_adc +
                static_cast<double>(m.electronics.n_samples) / m.electronics.sampling_rate <=
            m.electronics.trace_start + m.electronics.trace_length + 1e-9);
    }

    // AC coupling removes the NSB baseline with the same mean amplitude as the NSB pulses have.
    // The SPE table has mean 0.8 (not 1): the NSB amplitudes are 0.8 x gain on average, so the
    // expected baseline is trigger amplitude x 0.8 x gain_scale x rate x pulse area. Without the
    // spe_mean factor the discriminator input keeps a DC offset of -0.2 x rate x amplitude x area
    // (-0.2 mV here) per pixel. Its time average must be zero within the shot noise (~0.02 mV).
    {
      CameraModel m = camera_fixtures::hex7();
      m.spe.amplitude_pdf = Curve{.x = {0.799999, 0.8, 0.800001}, .y = {0.0, 1.0, 0.0}};
      m.electronics.disc_ac_coupled = true;
      m.electronics.fadc_ac_coupled = true;
      m.electronics.nsb_autoscale_airmass = {0.0, 0.0};
      m.electronics.trace_start = 0.0;
      m.electronics.trace_length = 2000.0;
      m.electronics.n_samples = 40;
      m.trigger.kind = TriggerKind::analog_sum;
      m.trigger.threshold = 1e9; // no trigger: only the trigger-path signal is examined
      for (double &rate : m.pixels.nsb_rate) {
        rate = 0.2;
      }
      const CompiledCamera camera(m);
      const EventKey k{.seed = 71, .event = 2, .telescope = 0, .reuse = 0};
      TelescopeWorkspace ws;
      begin_task(ws);
      const LocalTrigger nsb_only = local_trigger(camera, k, true, ws);
      CHECK(nsb_only.nsb_photoelectrons > 0);
      // Time averages per pixel. The shot noise of a 2 us window at 0.2 /ns is about 0.02 mV per
      // pixel (Campbell: sqrt(rate x integral of (amplitude x pulse)^2 / T)), so each pixel is
      // within 5 sigma of zero and the pixel average within 6 sigma / sqrt(7). Without the spe_mean
      // factor every pixel sits at -0.2 mV.
      const std::size_t n_pix = m.pixels.size();
      const std::size_t n_steps = camera.trigger_steps();
      double total = 0.0;
      for (std::size_t p = 0; p < n_pix; ++p) {
        double mean = 0.0;
        for (std::size_t j = 0; j < n_steps; ++j) {
          mean += ws.trigger_signal[p * n_steps + j];
        }
        mean /= static_cast<double>(n_steps);
        total += mean;
        CHECK(std::abs(mean) < 0.1);
      }
      CHECK(std::abs(total / static_cast<double>(n_pix)) < 0.05);
      // FADC path with the same NSB: AC-coupled samples average to the pedestal (400 counts).
      PixelPulses pulses;
      build_pulses(m, camera.spe(), nullptr, nullptr, 0, k, true, 0.0, pulses);
      std::vector<std::uint16_t> samples;
      digitize_samples(m, pulses, 0, 0, 1500, k, samples);
      double sum = 0.0;
      for (std::size_t j = 0; j < samples.size(); ++j) {
        sum += static_cast<double>(samples[j]);
      }
      CHECK(std::abs(sum / static_cast<double>(samples.size()) - 400.0) < 0.5);
    }

    // NSB spectrum in the baselines: signal amplitudes have mean 1, NSB amplitudes
    // (spe.amplitude_pdf_nsb) mean 0.8. The baselines use the signal (prompt) mean, as the
    // reference does, so the AC-coupled trigger input keeps the residual (0.8 - 1.0) x amplitude x
    // gain x rate x area per pixel, and the AC-coupled FADC samples keep the same residual in
    // counts.
    {
      CameraModel m = camera_fixtures::hex7();
      m.spe.amplitude_pdf = Curve{.x = {0.999999, 1.0, 1.000001}, .y = {0.0, 1.0, 0.0}};
      m.spe.amplitude_pdf_nsb = Curve{.x = {0.799999, 0.8, 0.800001}, .y = {0.0, 1.0, 0.0}};
      m.electronics.disc_ac_coupled = true;
      m.electronics.fadc_ac_coupled = true;
      m.electronics.nsb_autoscale_airmass = {0.0, 0.0};
      m.electronics.trace_start = 0.0;
      m.electronics.trace_length = 2000.0;
      m.electronics.n_samples = 40;
      m.trigger.kind = TriggerKind::analog_sum;
      m.trigger.threshold = 1e9; // no trigger: only the trigger-path signal is examined
      for (double &rate : m.pixels.nsb_rate) {
        rate = 0.2;
      }
      const CompiledCamera camera(m);
      const EventKey k{.seed = 72, .event = 2, .telescope = 0, .reuse = 0};
      TelescopeWorkspace ws;
      begin_task(ws);
      const LocalTrigger nsb_only = local_trigger(camera, k, true, ws);
      CHECK(nsb_only.nsb_photoelectrons > 0);
      CHECK_NEAR(ws.pulses.signal_spe_mean, 1.0, 1e-3);
      CHECK_NEAR(camera.nsb_spe().mean(), 0.8, 1e-3);
      // Residual per pixel: (NSB mean - signal mean) x trigger amplitude x gain x rate x area of
      // the discriminator shape. With amplitude 2 mV, rate 0.2 /ns and gain 1 it is about -0.2 mV.
      const double residual_factor = 0.8 - 1.0;
      const std::size_t n_pix = m.pixels.size();
      const std::size_t n_steps = camera.trigger_steps();
      const double trigger_area = camera.discriminator_shape().area();
      double total = 0.0;
      double total_expected = 0.0;
      for (std::size_t p = 0; p < n_pix; ++p) {
        double mean = 0.0;
        for (std::size_t j = 0; j < n_steps; ++j) {
          mean += ws.trigger_signal[p * n_steps + j];
        }
        mean /= static_cast<double>(n_steps);
        const double expected = residual_factor * m.trigger.amplitude * m.pixels.gain_scale[p] *
                                pixel_nsb_rate(m, p) * trigger_area;
        total += mean;
        total_expected += expected;
        CHECK(std::abs(mean - expected) < 0.1);
      }
      CHECK(std::abs((total - total_expected) / static_cast<double>(n_pix)) < 0.05);
      // FADC path with the same NSB: AC-coupled samples average to the pedestal plus the residual
      // (NSB mean - signal mean) x amplitude x rate x pulse area (400 counts + about -1 count).
      PixelPulses pulses;
      build_pulses(m, camera.spe(), camera.nsb_spe(), nullptr, nullptr, 0, k, true, 0.0, pulses);
      std::vector<std::uint16_t> samples;
      digitize_samples(m, pulses, 0, 0, 1500, k, samples);
      double sum = 0.0;
      for (const std::uint16_t v : samples) {
        sum += static_cast<double>(v);
      }
      const GainChannel &g = m.electronics.gains[0];
      const double fadc_residual =
          residual_factor * g.amplitude * 1.0 * 0.2 * pulse_area(g.pulse_shape);
      CHECK(std::abs(sum / static_cast<double>(samples.size()) - (g.pedestal + fadc_residual)) <
            0.5);
    }

    // Digital-sum pedestal (DC coupled) with an NSB spectrum: the NSB baseline carries the signal
    // mean (1.0), not the NSB mean (0.5).
    {
      CameraModel m = camera_fixtures::hex7();
      m.spe.amplitude_pdf = Curve{.x = {0.999, 1.0, 1.001}, .y = {0.0, 1.0, 0.0}};
      m.spe.amplitude_pdf_nsb = Curve{.x = {0.499, 0.5, 0.501}, .y = {0.0, 1.0, 0.0}};
      m.electronics.fadc_ac_coupled = false;
      m.electronics.nsb_autoscale_airmass = {0.0, 0.0};
      for (double &rate : m.pixels.nsb_rate) {
        rate = 0.3;
      }
      const CompiledCamera camera(m);
      const EventKey k{.seed = 73, .event = 1, .telescope = 0, .reuse = 0};
      PixelPulses pulses;
      build_pulses(m, camera.spe(), camera.nsb_spe(), nullptr, nullptr, 0, k, true, 0.0, pulses);
      std::vector<double> pedestal;
      digital_pedestal(m, pulses, pedestal);
      const GainChannel &g0 = m.electronics.gains[0];
      const double expected = g0.pedestal + nsb_baseline_per_sample(g0, pulse_area(g0.pulse_shape),
                                                                    1.0, 0.3, camera.spe().mean());
      CHECK_NEAR(camera.spe().mean(), 1.0, 1e-3);
      CHECK_NEAR(camera.nsb_spe().mean(), 0.5, 1e-3);
      CHECK_NEAR(pedestal[0], expected, 1e-9);
    }

    // Skip cut (trigger.min_photons, trigger.min_photoelectrons): strict below the minimum; 0 is
    // off.
    {
      Trigger t;
      t.min_photons = 100.0;
      t.min_photoelectrons = 5;
      CHECK(below_min_photons(t, 99.999));
      CHECK(!below_min_photons(t, 100.0));
      CHECK(!below_min_photons(t, 100.001));
      CHECK(below_min_photoelectrons(t, 4));
      CHECK(!below_min_photoelectrons(t, 5));
      CHECK(!below_min_photoelectrons(t, 6));
      const Trigger off;
      CHECK(!below_min_photons(off, 0.0));
      CHECK(!below_min_photoelectrons(off, 0));
    }

    // Skip cut on the fiducial photon count (telescope_end photons_fiducial) when it is given;
    // without it the photons entering the camera (the weight sum). Unit-weight photons: n photons
    // sum to n.
    {
      CameraModel m = camera_fixtures::hex7();
      m.trigger.min_photons = 100.0;
      const CompiledCamera cut(m);
      const auto event = [&](std::size_t n, std::optional<double> fiducial,
                             bool calibration = false) {
        const PhotonChunk c = photons(n, 0.0, 0.0, 10.0, 0);
        PhotonColumns cols;
        cols.rows = n;
        for (const Column column : {Column::x, Column::y, Column::cx, Column::cy, Column::cz,
                                    Column::t, Column::w, Column::wavelength}) {
          cols.arrays.push_back({column, c[column].data()});
        }
        EventOptions options;
        options.seed = 11;
        options.event = 3;
        options.telescope = 1;
        options.photons_fiducial = fiducial;
        options.calibration = calibration;
        if (calibration) {
          options.forced_readout_time = 0.0;
        }
        return simulate_event(cut, cols, options);
      };
      const double nan = std::numeric_limits<double>::quiet_NaN();

      // 50 photons in the camera, 150 at the fiducial sphere: simulated, the photons are counted.
      const EventResult kept = event(50, 150.0);
      CHECK(!kept.skipped);
      CHECK(kept.counts.rows == 50);
      CHECK_NEAR(kept.counts.weight_in, 50.0, 1e-9);
      CHECK_NEAR(kept.photons_fiducial, 150.0, 1e-12);

      // 150 photons in the camera, 50 at the fiducial sphere: skipped, weight_in is still the sum.
      const EventResult skipped = event(150, 50.0);
      CHECK(skipped.skipped);
      CHECK(skipped.counts.rows == 150);
      CHECK_NEAR(skipped.counts.weight_in, 150.0, 1e-9);
      CHECK_NEAR(skipped.photons_fiducial, 50.0, 1e-12);
      CHECK(!skipped.read);

      // The minimum is strict: exactly 100 at the fiducial sphere is kept.
      CHECK(!event(10, 100.0).skipped);
      CHECK(event(10, 99.999).skipped);

      // Fallback without the key: the weight sum decides, and photons_fiducial is NaN.
      const EventResult fallback_below = event(50, std::nullopt);
      CHECK(fallback_below.skipped);
      CHECK(std::isnan(fallback_below.photons_fiducial));
      const EventResult fallback_above = event(150, std::nullopt);
      CHECK(!fallback_above.skipped);
      CHECK(std::isnan(fallback_above.photons_fiducial));

      // Calibration events are never skipped, whatever the count.
      CHECK(!event(50, 0.0, true).skipped);

      // A count that is not finite or negative is rejected.
      CHECK(throws_with([&] { event(10, -1.0); }, "photons_fiducial"));
      CHECK(throws_with([&] { event(10, nan); }, "photons_fiducial"));
      CHECK(throws_with([&] { event(10, std::numeric_limits<double>::infinity()); },
                        "photons_fiducial"));
    }

    // Skip cut of a thinned stream (no photons_fiducial): a stream thinned with efficiency bounds
    // keeps a photon with the probability bound_qe x bound_filter, so each kept photon stands for
    // 1 / (bound_qe x bound_filter) photons of the unthinned stream, and the minimum refers to
    // that count. Without bounds the weight sum decides (tested above).
    {
      const auto event = [&](const CameraModel &m, std::size_t n, float weight,
                             bool calibration = false) {
        const CompiledCamera cut(m);
        PhotonChunk c = photons(n, 0.0, 0.0, 10.0, 0);
        for (std::size_t i = 0; i < n; ++i) {
          c[Column::w][i] = weight;
        }
        PhotonColumns cols;
        cols.rows = n;
        for (const Column column : {Column::x, Column::y, Column::cx, Column::cy, Column::cz,
                                    Column::t, Column::w, Column::wavelength}) {
          cols.arrays.push_back({column, c[column].data()});
        }
        EventOptions options;
        options.seed = 11;
        options.event = 3;
        options.telescope = 1;
        options.allow_weighted = true;
        options.calibration = calibration;
        if (calibration) {
          options.forced_readout_time = 0.0;
        }
        return simulate_event(cut, cols, options);
      };
      const auto bounded = [](double qe_bound, double filter_bound) {
        CameraModel m = camera_fixtures::hex7();
        m.trigger.min_photons = 100.0;
        if (qe_bound > 0.0) {
          m.detection.quantum_efficiency_bound =
              Curve{.x = {300.0, 600.0}, .y = {qe_bound, qe_bound}};
        }
        if (filter_bound > 0.0) {
          m.detection.filter_bound = Curve{.x = {300.0, 600.0}, .y = {filter_bound, filter_bound}};
        }
        return m;
      };

      // Unbounded reference: 60 photons are below the minimum of 100.
      CHECK(event(bounded(0.0, 0.0), 60, 1.0F).skipped);

      // QE bound 0.5: 60 kept photons stand for 120 (kept), 49 for 98 (skipped), 50 for exactly
      // 100 (kept, the minimum is strict).
      CHECK(!event(bounded(0.5, 0.0), 60, 1.0F).skipped);
      CHECK(event(bounded(0.5, 0.0), 49, 1.0F).skipped);
      CHECK(!event(bounded(0.5, 0.0), 50, 1.0F).skipped);

      // Filter bound alone, and both bounds multiplied (0.5 x 0.25 = 0.125: 13 photons are 104).
      CHECK(!event(bounded(0.0, 0.5), 50, 1.0F).skipped);
      CHECK(event(bounded(0.0, 0.5), 49, 1.0F).skipped);
      CHECK(!event(bounded(0.5, 0.25), 13, 1.0F).skipped);
      CHECK(event(bounded(0.5, 0.25), 12, 1.0F).skipped);

      // The photon weights enter: 25 photons of weight 2 are 50 kept photons.
      CHECK(!event(bounded(0.5, 0.0), 25, 2.0F).skipped);
      CHECK(event(bounded(0.5, 0.0), 24, 2.0F).skipped);

      // A skipped event still reports the raw weight sum (not the corrected count), and no readout.
      const EventResult skipped = event(bounded(0.5, 0.0), 24, 2.0F);
      CHECK(skipped.skipped && !skipped.read);
      CHECK(skipped.counts.rows == 24);
      CHECK_NEAR(skipped.counts.weight_in, 48.0, 1e-9);
      CHECK(std::isnan(skipped.photons_fiducial));

      // Calibration events are never skipped.
      CHECK(!event(bounded(0.5, 0.0), 10, 1.0F, true).skipped);

      // A photon outside the wavelength range of a bound is an error, not a silent count.
      CameraModel narrow = bounded(0.5, 0.0);
      narrow.detection.quantum_efficiency_bound = Curve{.x = {300.0, 350.0}, .y = {0.5, 0.5}};
      CHECK(throws_with<std::out_of_range>([&] { (void)event(narrow, 10, 1.0F); },
                                           "outside the efficiency bound"));
    }

    // Photo-electron list (store_photoelectrons): kept for an event with at least
    // max(min_photoelectrons, store_photoelectrons) primary photo-electrons, sorted by pixel then
    // time; photon-skipped events have none; no list when store_photoelectrons is -1 (default).
    {
      const auto run = [](const CompiledCamera &cam, std::size_t n, std::optional<double> fiducial,
                          double t) {
        const PhotonChunk c = photons(n, 0.0, 0.0, t, 0);
        PhotonColumns cols;
        cols.rows = n;
        for (const Column column : {Column::x, Column::y, Column::cx, Column::cy, Column::cz,
                                    Column::t, Column::w, Column::wavelength}) {
          cols.arrays.push_back({column, c[column].data()});
        }
        EventOptions options;
        options.seed = 11;
        options.event = 3;
        options.telescope = 1;
        options.photons_fiducial = fiducial;
        return simulate_event(cam, cols, options);
      };
      CameraModel off = camera_fixtures::hex7();
      const CompiledCamera off_cam(off);
      CHECK(!run(off_cam, 50, std::nullopt, 10.0).pe_list);

      CameraModel store = camera_fixtures::hex7();
      store.trigger.store_photoelectrons = 0;
      const CompiledCamera store_cam(store);
      const EventResult kept = run(store_cam, 50, std::nullopt, 10.0);
      CHECK(kept.pe_list);
      CHECK(kept.pe_pixel.size() == kept.local.primary_photoelectrons);
      CHECK(kept.pe_pixel.size() == kept.pe_time.size());
      bool sorted = true;
      for (std::size_t i = 1; i < kept.pe_pixel.size(); ++i) {
        sorted =
            sorted &&
            (kept.pe_pixel[i - 1] < kept.pe_pixel[i] ||
             (kept.pe_pixel[i - 1] == kept.pe_pixel[i] && kept.pe_time[i - 1] <= kept.pe_time[i]));
      }
      CHECK(sorted);
      // Times are absolute arrival times (as sim_telarray's): photons at 1000 ns give list times
      // of at least 1000 ns, not times relative to the event's time origin.
      const EventResult late = run(store_cam, 50, std::nullopt, 1000.0);
      CHECK(late.pe_list);
      CHECK(!late.pe_time.empty());
      for (const float t : late.pe_time) {
        CHECK(t >= 1000.0F);
      }

      // A minimum above the primary photo-electrons: no list.
      CameraModel high = camera_fixtures::hex7();
      high.trigger.store_photoelectrons = 1000;
      CHECK(!run(CompiledCamera(high), 50, std::nullopt, 10.0).pe_list);

      // A photon-skipped event (below min_photons) has no photo-electrons, hence no list.
      CameraModel skip = camera_fixtures::hex7();
      skip.trigger.store_photoelectrons = 0;
      skip.trigger.min_photons = 100.0;
      CHECK(!run(CompiledCamera(skip), 50, 50.0, 10.0).pe_list);
    }
  });
}
