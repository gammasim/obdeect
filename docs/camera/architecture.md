# Architecture

Each telescope camera runs as an independent task up to its local trigger. An array step joins
the compact trigger results and decides which telescopes are read out. The readout then uses the
signal and noise realization of the trigger step. The C++ core is header-only and uses only the
standard library.

| Header | Role |
| --- | --- |
| `model.hpp`, `curve.hpp` | Immutable camera model and tabulated response curves |
| `geometry.hpp` | Pixel lookup: the photon's crossing with the pixel planes (`PixelIndex::locate`) |
| `detection.hpp` | Photons to primary photoelectrons, with loss accounting |
| `electronics.hpp` | Single-photoelectron amplitudes, jitter, NSB, analog signals, FADC samples, ADC sums |
| `trigger.hpp` | Local trigger: analog sum, discriminator majority, digital sum |
| `array_trigger.hpp` | Central times, coincidence groups, hard stereo, mono fallback, readout mask |
| `telescope.hpp` | Telescope task: chains the kernels and keeps the workspace for the readout |

## Telescope task

0. Skip cut (`trigger.min_photons`, `trigger.min_photoelectrons`; `docs/camera/model.md`, "Telescope
   skip cut"): the photon weights of the event are summed before detection and compared with
   `min_photons`; below it the photons are checked but not detected. Otherwise the primary
   photoelectrons are compared with `min_photoelectrons` after detection. A skipped event runs no
   electronics, NSB, trigger or readout (also not a forced readout), and reports `skipped`.
1. `add_photons`: for each chunk, locate the pixel the photon reaches (`PixelIndex::locate`,
   `docs/camera/model.md`, "Pixel assignment"), compute the incidence angle on the pixel normal,
   and the detection probability QE(λ) · qe_scale · filter(θ, λ) · light_guide(θ) · collection
   efficiency. The filter angle θ is the pixel-normal angle or, with `filter_angle`
   `camera_axis`, the camera-axis angle of the photon (`docs/camera/model.md`, "Detection filter").
   The flight time is the path from the photon's start to the pixel plane divided by c, added
   together with the pixel time offset.

   Efficiency status (`obdeect camera run`, [efficiency status](../stream/efficiency-status.md)):
   the run-level and telescope-level status of each telescope event (telescope overrides run per
   factor) sets the QE and filter factors. Absent or pending: applied in full. Envelope: the stream
   photons were thinned by the bound f_env(λ), so the camera applies the factor divided by the bound
   (QE / f_env, filter / f_env). The bound is a per-event table of `CameraModel.detection`, not part
   of the model file. A probability above 1, or a wavelength outside the bound, is an error. Applied
   is rejected, since the camera would apply the factor again. The constant camera transmission
   (`detection.camera_transmission`) follows the same rule for `applied` and `pending`/absent: the
   camera uses the model value for pending or absent and 1 when it is applied upstream; an envelope
   is an error (see [efficiency status](../stream/efficiency-status.md#camera-transmission)).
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
   Signal amplitudes come from `spe.amplitude_pdf`; NSB amplitudes come from `spe.amplitude_pdf_nsb`
   when the model has one, else from `spe.amplitude_pdf`.
   The trigger path is evaluated on the model's trigger grid over the simulated trace. A digital
   sum uses the FADC samples of the first gain, so trigger and readout share the same noise.
   Majority and analog sum groups use the discriminator and group logic on discriminator
   sub-bins (`docs/camera/model.md`, trigger semantics).
4. `readout`: after the array decision, the readout window starts at the trigger time plus
   `readout_offset`, moved down to the FADC grid and clamped into the trace. All gains are
   digitized from the same pulses. An untriggered
   telescope has no trigger time: the CLI reads it out at a forced time (`--readout-all`), and
   calibration (pedestal) events use `calibration` (read out at the forced time even when they
   trigger; calibration events have no trigger).

## Timing conventions

Units ns; FADC bin I = 1 / sampling_rate; discriminator sub-bin I/4; 40 FADC phase bins per
sample. The rules below are fixed conventions of the camera model, not model fields, except
`trigger_path_offset`.

- FADC pulse shape (the 40 phase tables are sampled at `ti = (j+1 - (i+0.5)/40) I`). Sample b
  (bin [bI, (b+1)I)) takes the shape at the
  end of its bin, relative to the PE time quantised to the centre of its 1/40-sample phase bin:
  `shape((b+1) I - t_q)`, `t_q = (floor(40 t/I) + 0.5) I / 40`. The 40 phases are a quantisation of
  the PE time, not a bin average. Shape times are the file's times (no shift). Implemented as
  `accumulate_fadc_pulses` and `fadc_phase_time` (`electronics.hpp`).
- Discriminator and analog sum input: a PE's pulse starts at the FADC
  bin that holds it, `o = floor(t / I) I`, and the sub-bin at time tau takes the shape at
  `tau - o + onset`. `onset` (discriminator part of the shape) is the first point, walking
  down from the peak in I/4 steps, with |shape| >= 1e-3 of the peak, plus I/4. The discriminator
  shape is the clamped cubic spline through the table nodes (`SplineCurve`, zero end slopes), not
  the linear curve, both for the onset and for the sub-bin samples; a table with fewer than four
  nodes stays linear. The onset of a 0.5 ns table (SST) is one sub-bin later with the spline than
  with the linear curve, which moves the trigger time by that sub-bin. Implemented as
  `discriminator_shape_onset` and `accumulate_discriminator_pulses`.
- Time origin t0. Each telescope event has one time origin in the photon frame:
  `t0 = median - fadc_delay`, where `median` is the median of the primary photoelectron arrival
  times (photon frame, before transit-time jitter and transit delay) and
  `fadc_delay = (0.2 fadc_bins + 1.5 + phase) I + photon_delay`. `fadc_bins` is the trace length in
  FADC bins (`trace_length` x `sampling_rate`), `photon_delay` is `electronics.photon_delay`
  (a model parameter; 0 when absent), and `phase = (u - 1/2) I` with u
  uniform from stream 9 (one draw per telescope event, `random-numbers.md`). The shower light
  therefore sits about 0.2 fadc_bins + 1.5 + photon_delay bins after the trace start, whatever its
  arrival time in the stream.
  - Median: odd n, the middle value; even n, the mean of the sorted values t[n/2] and t[n/2 + 1]
    (0-based), i.e. the upper pair rather than the usual lower and upper pair; n = 2 takes the
    mean of the two. The median is computed on the arrival times of the detected photoelectrons.
    Native: `median_arrival_time` and `event_time_origin` (`telescope.hpp`).
  - No photoelectrons: t0 = 0 and no phase is drawn.
  - Calibration (no-signal) events: t0 = -fadc_delay, with the phase.
  - The trace starts at t0 + `trace_start` (exporter value 0). The FADC
    samples, the trigger grid (t0 + trace_start + trigger_path_offset) and the NSB window all lie on
    this grid. `PixelPulses::grid_origin` is the photon-frame grid origin, `PixelPulses::time_origin`
    the photon-frame t0.
  - Reported times. Trigger times and group times (npz, `TelescopeResult`) are ADC-frame times
    (ns from t0); the photon-frame time of an ADC time t is t + t0. The grid origin of the npz and
    `TelescopeResult` is an ADC-frame time. The readout start of the npz and the readout time of
    the EventIO telescope event are photon-frame times, t0 + the readout start (ADC). The
    relative trigger time of the EventIO is the trigger time minus the readout start (both ADC), so
    the photon-frame trigger time is readout time + relative trigger time. The photon-frame
    `pe_first_time` is unchanged.
  - Array: the central time is t0 + trigger time + delay + (s · r) / c, i.e.
    `time_offset + trigger + delays`, so the array sees the photon-frame
    trigger time plus the telescope delay and the wavefront term. The central times reported
    (npz `array_central_time`, EventIO central event) are relative to the earliest triggered
    telescope of the array event, which is at 0 ns; the decision uses differences only.
  - Shift invariance: light shifted by any amount in the stream gives the same ADC-frame trigger,
    readout and samples (tests `test_telescope.cpp`, `test_simulate.py`). The flasher tests compare
    photon-frame times (t0 + ADC time, `obdeect-validation` camera timing).
  - The FADC phase is inside t0: trace, trigger grid and readout of one realization share it.
  - Parity with sim_telarray of the median-anchored origin and the photon-delay term has not been
    established.
- Trigger-path offset (`trigger_path_offset` = -disc_start I): the discriminator frame is the trace
  frame plus disc_start I, and the offset cancels in the pulse placement. The analog-sum and
  majority trigger times are reported in the discriminator frame, with no further correction. The
  readout is anchored to that time (`istart = trigger_time / I - noff`). Native: `TriggerInput::report_offset`
  = -trigger_path_offset, applied to all reported group and camera times and to the readout.
- Analog sum: the group sums the members' sub-bin
  signals (`asum_shape` empty = delta; `asum_offset` shifts by whole sub-bins), clips each pixel
  when `clipping` > 0, and reports the first sub-bin whose sum is strictly above
  `threshold` (keys as in `docs/camera/model.md`, trigger). The time is the sub-bin start. The model's grid step must be I / 4
  (checked by the model validation).
- Majority: the same discriminator input and the same reporting.

## Array trigger

The central time of a telescope is its time origin t0 + local trigger time + delay + (s · r) / c,
with s the unit vector towards the telescope pointing (zenith from the vertical, azimuth from north
towards east, the simtools convention of ray tracing; the pointing comes from `--pointing-zenith-deg`
and `--pointing-azimuth-deg`, the array configuration, or the run keys `telescope_pointing_zenith_rad`
and `telescope_pointing_azimuth_rad`, never the CORSIKA shower direction) and r the telescope position
relative to the array origin. Times of a plane front from the pointing direction are then equal.
The reported central times are relative to the earliest triggered telescope (see Timing
conventions). A group is satisfied when a window
anchored at a triggered member holds at least `multiplicity` triggered members, allowing
0.1 ns below the anchor and strictly less than the window above it. This matches the
source-derived gate check in sim_telarray revision `37bf9f2040f1f29c42b2c51bd776666eef0a8420`
(`common/sim_signal.c`). The native regression uses analytic inputs to that gate. Hard stereo
is a group property. A triggered telescope of a hard-stereo group is read
out only if it is a mono telescope, belongs to a non-hard group, or belongs to a satisfied hard
group. When no group is satisfied, triggered mono telescopes accept the event and are read out
alone. Missing (absent or failed) telescopes are reported separately from untriggered or
skipped ones. The decision does not depend on the order of the summaries.
A group with `min_separation` also needs separated members; see
[array trigger](array-trigger.md) for the configuration format and the rules.

## Named conventions

Deliberate choices in the code that differ from a plain physical model. "Convention taken from
sim_telarray" marks choices whose physics reason is not recorded in the code; the physics-first
alternative is what a model without the convention would do.

| Quantity | What the code does | Physics-first alternative | Status |
| --- | --- | --- | --- |
| FADC phase quantisation | PE time quantised to the centre of 1/40-sample phase bins (`fadc_phase_time`); the pulse is sampled at that phase, so the phase error is at most I/80 | Integrate the pulse over each sample bin | Convention taken from sim_telarray |
| FADC latency term | `fadc_delay = (0.2 fadc_bins + 1.5 + phase) I + photon_delay`; t0 = median - fadc_delay | Anchor the trace to a documented, fixed position of the light | Convention taken from sim_telarray; parity not established |
| Median of an even count | Mean of the sorted values t[n/2] and t[n/2 + 1] (upper pair) | Mean of t[n/2 - 1] and t[n/2] (standard median); the two differ by (t[n/2 + 1] - t[n/2 - 1]) / 2 | Convention taken from sim_telarray; differs from the standard median |
| Multiplicity offset | Group sum counted as (sum - offset) / 100 with the offset in whole percent. The default -0.5 gives (sum + 50) / 100, the output sum rounded to the nearest pixel; it acts in amplitude mode only | Count the output sum as a continuous number and compare it with the multiplicity | Integer-percent resolution; default active in amplitude mode |
| Discriminator output amplitude | Per-pixel output in whole percent of nominal (round half up) | Fractional output | Rounding to 1 % |
| Ramp and sub-bin rounding | Rise and fall lengths in whole discriminator sub-bins, `(int)((t x 4 + 0.5) / I)` (`disc_bits_per_bin` = 4) | Fractional ramp lengths on a continuous time axis | Convention taken from sim_telarray; sub-bin grid I/4 |
| Array gate allowance | A member up to 0.1 ns before the anchor is accepted; a member at or above anchor + window is not | Strict window with no allowance, or an allowance set by the timing resolution | Convention taken from sim_telarray (`common/sim_signal.c`); see [array trigger](array-trigger.md) |
| SiPM saturation | All pulses of a pixel with n primary photo-electrons scale by exp(-(n - 1) / cells) | Explicit cell model with N cells: n photons fire N (1 - exp(-n / N)) cells | Physical reading: a new photon finds an unfired cell with probability exp(-(n - 1) / N) when the n - 1 earlier photons hit distinct random cells; the form is as in sim_telarray (`sim_signal.c`) |
| NSB airmass law | `X = (1 - 0.96 sin^2 z)^(-1/2)`; scale `((1 - a) + a X) exp(-e (X - 1))` | Compute X from the spherical-atmosphere geometry (altitude, Earth radius) | The constant 0.96 has no derivation in the code; a and e are model inputs |
| Minimum photons, minimum photoelectrons | A telescope event below the minimum is skipped: no electronics, trigger or readout | Keep every event and correct the statistics for the selection | Off by default (0); a selection on truth-level quantities that biases the statistics of the kept events |

## Limitations

- The camera command accepts at most one run record. EventIO output requires array index 0 and
  does not include pedestal events or curved cameras; see [EventIO](eventio.md).
- Required trigger types in array groups are not represented. Scientific validation of the array
  decision against a sim_telarray simulation is incomplete; see [array trigger](array-trigger.md).
- The camera model cannot represent all simulation-model settings; see [camera model](model.md#limits).
- The trigger-sector list of the telescope event header (2011) and its per-sector times: the
  EventIO writer writes no sector table.
