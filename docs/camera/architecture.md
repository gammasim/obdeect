# Architecture

Each telescope camera runs as an independent task up to its local trigger. An array step joins
the compact trigger results and decides which telescopes are read out. The readout then uses the
signal and noise realization of the trigger step. The C++ core is header-only and uses only the
standard library.

| Header | Role |
| --- | --- |
| `model.hpp`, `curve.hpp` | Immutable camera model and tabulated response curves |
| `geometry.hpp` | Pixel lookup in the focal-surface x/y projection (`PixelIndex`) |
| `detection.hpp` | Photons to primary photoelectrons, with loss accounting |
| `electronics.hpp` | Single-photoelectron amplitudes, jitter, NSB, analog signals, FADC samples, ADC sums |
| `trigger.hpp` | Local trigger: analog sum, discriminator majority, digital sum |
| `array_trigger.hpp` | Central times, coincidence groups, hard stereo, mono fallback, readout mask |
| `telescope.hpp` | Telescope task: chains the kernels and keeps the workspace for the readout |

## Telescope task

1. `add_photons`: for each chunk, find the pixel, compute the incidence angle on the pixel
   normal, and the detection probability QE(λ) · qe_scale · filter(θ, λ) · light_guide(θ) ·
   collection efficiency. The filter angle θ is the pixel-normal angle or, with `filter_angle`
   `camera_axis`, the camera-axis angle of the photon (`docs/camera/model.md`, "Detection filter"). Photons are given on the focal surface of the optical model; the
   flight time z / (cz c) over the pixel's axial offset z from that surface is added together
   with the pixel time offset.
2. Photoelectron counts: a row with integer weight n ≤ 2048 is a bunch of n photons with one
   Bernoulli trial each (binomial). Other weights (efficiency-corrected) draw Poisson(w p). Compared
   with an unthinned control (`test_statistics.cpp`), unit photons and bunches reproduce the
   binomial mean and variance. Thinned, efficiency-weighted photons keep the mean but add
   N p² (1 − f) / f to the variance (about 2.5 times the control at p = 0.3 and f = 0.3, a few
   percent at p = 0.02). The term comes from the thinning upstream. The telescope task therefore
   rejects fractional weights unless the caller passes `allow_weighted`
   (`obdeect camera run --allow-weighted`).
3. `local_trigger`: photoelectrons are sorted by photon index, then single-photoelectron
   amplitudes, transit-time jitter and NSB (Poisson process from the per-pixel rates) are drawn.
   The trigger path is evaluated on the model's trigger grid over the simulated trace. A digital
   sum uses the FADC samples of the first gain, so trigger and readout share the same noise.
   Majority and analog sum groups follow sim_telarray's discriminator and group logic on
   discriminator sub-bins (`docs/camera/model.md`, trigger semantics).
4. `readout`: after the array decision, the readout window starts at the trigger time plus
   `readout_offset`, moved down to the FADC grid and clamped into the trace (sim_telarray,
   `sim_signal.c:2873-2877`). All gains are digitized from the same pulses. An untriggered
   telescope has no trigger time: the CLI reads it out at a forced time (`--readout-all`), and
   calibration (pedestal) events use `calibration` (read out at the forced time even when they
   trigger, as sim_telarray's PEDESTAL_EVENTS, which have no trigger).

## Timing conventions

Reference: sim_telarray b8f2494 (`common/sim_signal.c`, `sim_config.c`, `common/mc_aux.h`). Units
ns; FADC bin I = 1 / sampling_rate; DISC_BITS_PER_BIN = 4 (discriminator sub-bin I/4);
OVERSAMPLING = 40 (FADC phase bins). Every rule below is a fixed convention of sim_telarray,
not a model field, except `trigger_path_offset`, which is the exporter's `disc_start`.

- FADC pulse shape (`fill_traces`, `sim_signal.c:1466-1470`; the 40 phase tables are sampled at
  `ti = (j+1 - (i+0.5)/40) I`, `read_pulse_shape`). Sample b (bin [bI, (b+1)I)) takes the shape at the
  end of its bin, relative to the PE time quantised to the centre of its 1/40-sample phase bin:
  `shape((b+1) I - t_q)`, `t_q = (floor(40 t/I) + 0.5) I / 40`. The 40 phases are a quantisation of
  the PE time, not a bin average. Shape times are the file's times (no shift). Implemented as
  `accumulate_fadc_pulses` and `fadc_phase_time` (`electronics.hpp`).
- Discriminator and analog sum input (`fill_traces` 1479-1487): a PE's pulse starts at the FADC
  bin that holds it, `o = floor(t / I) I`, and the sub-bin at time tau takes the shape at
  `tau - o + onset`. `onset` (`read_pulse_shape`, discriminator part) is the first point, walking
  down from the peak in I/4 steps, with |shape| >= 1e-3 of the peak, plus I/4. For the LSTN-01
  discriminator table it is 4.36 ns, so the pulse is placed 4.36 ns before its bin start, not
  at file time 0. Implemented as `discriminator_shape_onset` and `accumulate_discriminator_pulses`.
- FADC clock phase (stream 9, `random-numbers.md`): the event grid origin is `trace_start` - phase,
  with phase = (u - 1/2) I, u uniform in (0, 1). sim_telarray draws `phase_delay` per event and
  sets `t0 = median - fadc_delay` (`sim_signal.c:1203-1208`, `sim_telarray.c:3582`), so its trace,
  discriminator grid and readout all move by the same phase. Native: `fadc_grid_origin`
  (`electronics.hpp`) is stored in `PixelPulses::grid_origin`; the FADC samples, the trigger grid
  (origin + trigger_path_offset) and the readout window (`readout_start`) use it. Reported times
  are photon-frame times on this grid. Sim's origin also depends on the per-event median pulse
  time (the constant `median - fadc_delay - trace_start` is an exporter convention); native has
  no median anchor, and the uniform phase makes the grid offset mod one sample uniform either way.
- disc_start (`trigger_path_offset` = -disc_start I): the discriminator frame is the trace frame
  plus disc_start I, and disc_start cancels in the pulse placement. The analog-sum and majority
  trigger times are reported in the discriminator frame (`sim_signal.c:3503, 3424`; no disc_start
  correction, unlike the fallback at `sim_signal.c:3775`). The readout is anchored to that time
  (`istart = trigger_time / I - noff`, `sim_signal.c:2873`). Native: `TriggerInput::report_offset`
  = -trigger_path_offset, applied to all reported group and camera times and to the readout.
- Analog sum (`sim_signal.c:2590-2612, 3478-3510`): the group sums the members' sub-bin
  signals (asum_shaping none = delta; asum_offset shifts by whole sub-bins), clips each pixel
  when `asum_clipping` > 0, and reports the first sub-bin whose sum is strictly above
  `asum_threshold`. The time is the sub-bin start. The model's grid step must be I / 4
  (checked by the model validation).
- Majority: the same discriminator input and the same reporting (`sim_signal.c:3424`).

Checked against sim_telarray (LSTN-01 7.0.0, NSB off, 200 events, `compare-lstn01` README,
section "Timing investigation (v4)"): summed-pulse peak, realized run, sim - native
+0.019 +- 0.002 ns; analog trigger time in the discriminator frame, realized, -0.009 +- 0.010 ns.
Residual effects of the nominal (not realized) run are in the same section.

## Array trigger

The central time of a telescope is ADC time origin + local trigger time + delay + (s · r) / c,
with s the unit vector towards the pointing direction and r the telescope position. Times of a
plane front from the pointing direction are then equal. A group is satisfied when a window
holds at least `multiplicity` triggered members (strict `<`, as in sim_telarray). Hard stereo
is a group property. As in sim_telarray, a triggered telescope of a hard-stereo group is read
out only if it is a mono telescope, belongs to a non-hard group, or belongs to a satisfied hard
group. When no group is satisfied, triggered mono telescopes accept the event and are read out
alone. Missing (absent or failed) telescopes are reported separately from untriggered or
skipped ones. The decision does not depend on the order of the summaries.
A group with `min_separation` (sim_telarray `minsep`) also needs separated members; see
[array trigger](array-trigger.md) for the configuration format and the rules.

## Not yet covered

- Pinned sim_telarray reference fixtures and parity comparisons.
- Native stream input of `obdeect camera` beyond one run and one array index per event.
- EventIO from the array decision: pedestal events, curved cameras and per-telescope delays are not
  written (see eventio.md).
- Required trigger types in array groups, and the sim_telarray parity of the array decision.
- Discriminator AC coupling and per-pixel output amplitude variations (sim_telarray).
- Afterpulses, AC coupling, gain switching, long sums and other active model settings that the
  schema cannot represent yet; the exporter must reject them.
- Worker pool and event scheduling.
