# Camera model

A camera model is the immutable, resolved description of one telescope camera. simtools
writes it as JSON from the resolved simulation-model parameters. obdeect never fills in CTAO
values: every field is required unless marked optional, and unknown keys are rejected.

Schema `obdeect.camera.model`, version `0.1.0`. Readers reject other major versions.

## Units and frames

Lengths in m, times in ns, wavelengths in nm, angles in rad, rates in GHz (photoelectrons per
ns). Analog trigger amplitudes and thresholds use the trigger-path unit (mV); digital sums use
FADC counts. Photon streams in the C frame give x, y and t at the photon's hit point on the
focal surface of the optical model (a plane or an asphere; z is implied by the surface). Pixel
x, y are the pixel centres on that surface (telescope axes), and pixel z is the axial offset of
the sensitive surface from the focal surface (0 when the pixels sit on it). The camera adds the
flight time z / (cz c) of that offset and looks pixels up by x, y. Pixel normals point along the travel direction of the detected light, as
photon directions in the C frame (`cz > 0` towards the camera), so `cos(incidence) = d · n`.

Pixel shapes: `size` is the flat-to-flat width of a hexagon, the side of a square and the
diameter of a circle. At `pixel_rotation = 0` a hexagon has two vertices on the x axis and a
square has sides parallel to the axes. `pixel_rotation` turns all pixel shapes
counter-clockwise.

## Layout

```text
schema            "obdeect.camera.model"
schema_version    "0.1.0"
name              string
pixel_shape       "hexagon" | "square" | "circle"
pixel_size        m
pixel_rotation    rad
pixels            columns, one value per pixel:
  x y z           m, pixel centre
  nx ny nz        unit normal
  id module       integers, preserved identifiers and order
  enabled         0 | 1
  qe_scale        relative QE/PDE
  gain_scale      relative gain
  nsb_rate        GHz, night-sky photoelectron rate of the pixel before the QE and the
                  collection efficiency (sim_telarray nightsky, sim_config.c:6016). The effective
                  rate of the pixel is nsb_rate x detection.collection_efficiency x qe_scale
                  (`pixel_nsb_rate`, sim_config.c:6448-6449); realize_run changes qe_scale (the QE
                  draw) and leaves nsb_rate as it is, so the QE is applied once.
  time_offset     ns, for example the transit time
detection
  quantum_efficiency    curve {x: nm, y: 1}
  filter                optional table {u: rad (incidence), v: nm, values: row-major}; the full
                        transmission (see "Detection filter")
  filter_angle          optional, default "pixel_normal": angle at which the filter is evaluated,
                        "pixel_normal" (angle to the pixel normal) or "camera_axis" (angle to the
                        camera axis, sim_telarray camera filter). Needs a filter table.
  light_guide           optional curve {x: rad (incidence), y: 1}
  collection_efficiency 0..1
spe
  amplitude_pdf   curve over amplitude in units of the mean single-photoelectron amplitude.
                  Negative values that are negligible (|y| <= 1e-9 of the peak, e.g. the -1e-64
                  tails of measured tables) are read as 0; sim_telarray integrates them with no
                  visible effect. Clearly negative values are rejected.
  time_jitter     ns (Gaussian sigma)
electronics
  sampling_rate   GHz
  n_samples       samples per readout
  readout_offset  ns, readout window start relative to the telescope trigger time
  analog_step     ns, step of the oversampled analog signal
  trace_start     ns, start of the simulated signal relative to the event time origin. Each event's
                  FADC grid starts at trace_start minus its clock phase (within half a sample;
                  random-numbers.md, stream 9)
  trace_length    ns
  gains           list, high gain first: {pulse_shape: curve (ns, peak 1), amplitude: counts
                  per mean photoelectron at the peak, pedestal: counts per sample, noise: counts,
                  max_signal: counts}
  fadc_ac_coupled optional boolean, default false: subtract the expected NSB baseline from the
                  FADC samples (sim_telarray FADC_AC_COUPLED)
  disc_ac_coupled optional boolean, default false: the same for the trigger input (DISC_AC_COUPLED)
  n_samples       must not exceed trace_length x sampling_rate: the readout window lies in the
                  trace (checked at load time)
  trigger_path_offset optional ns, default 0: start of the trigger-path window relative to
                  trace_start; the window is trace_length long. sim_telarray starts the
                  discriminator window disc_start FADC bins before the readout window
                  (sim_signal.c:1479, sim_config.c:5260-5268), so the exporter writes
                  -disc_start / sampling_rate. Analog and majority trigger times are reported
                  in the discriminator frame (trace time + disc_start / sampling_rate, as
                  sim_telarray reports them); the readout is anchored to them. See
                  docs/camera/architecture.md, timing conventions. Not allowed for digital sums.
  nsb_autoscale_airmass optional [a, e], default [0, 0] = inactive: sim_telarray's zenith
                  auto-scale of the NSB (sim_config.c:4036-4045, 5933-5942). For a telescope at
                  zenith z, X = (1 - 0.96 sin^2 z)^(-1/2) and the NSB scale is
                  ((1 - a) + a X) exp(-e (X - 1)). LSTN-01 at 20 deg: [0.84, 0.29] gives 1.033.
                  Applied when the camera is compiled with the zenith (`zenith`, `--zenith-deg`);
                  not combined with an explicit NSB scale.
  pixel_current   optional object, absent = inactive (sim_telarray TRIGGER_CURRENT_LIMIT):
                  {limit_ua: uA, pm_gain: photomultiplier gain (sim ref_pm_gain),
                  spe_norm: achieved / expected mean single-p.e. signal (sim spe_norm),
                  elementary_charge_c: C}. The exporter passes 1.609e-19 to reproduce sim_telarray
                  (sim_signal.c:890). See the channel variations for the pixel current.
trigger
  kind            "analog_sum" | "majority" | "digital_sum"
  groups          list of {pixels: [index], required: [0|1], multiplicity, presum_from: optional
                  list per member of [index] (majority and digital sum pre-summation, see below;
                  not allowed for analog sums)}
  pulse_shape     curve (ns, peak 1); required for analog paths. Discriminator pulse for the
                  majority and analog sum kinds (sim_telarray DISCRIMINATOR_PULSE_SHAPE)
  amplitude       trigger-path amplitude per mean photoelectron (analog paths)
  threshold       mV (analog sum or majority discriminator) or counts (digital sum)
  clipping        per-pixel clipping, 0 = none; analog sum: after the shaping; digital sum:
                  DSUM_CLIPPING, after shaping and prescale (counts, integer)
  gate_length     ns, discriminator output gate (majority). Only the absolute value is used
  hysteresis      mV, discriminator hysteresis (majority)
  time_step       ns, step of the trigger evaluation. Majority and analog sum: one
                  discriminator sub-bin, (1 / sampling_rate) / DISC_BITS_PER_BIN (4 in the
                  sim_telarray CTA and HESS builds, common/mc_aux.h)
  delay           ns, added to the local trigger time
  optional sim_telarray parameters (the default is inactive; absent keys mean the default):
  threshold_scale         1; majority: discriminator threshold = threshold x threshold_scale
  time_over_threshold     0 ns; majority: a discriminator must stay over threshold this long
  sigsum_over_threshold   0 mV ns; majority: and the integral of (signal - threshold) over it
                          must reach this value
  gate_strict             false; majority: strict gate, one output gate per over-threshold
                          episode (sim_telarray: negative DISCRIMINATOR_GATE_LENGTH)
  output_amplitude        0 mV; majority: discriminator output amplitude, which converts
                          min_sigsum to pixel steps (0 = no minimum integral)
  output_rise_time        0 ns; majority: output rise. output_fall_time 0 ns: output fall.
                          Both 0 selects the binary logic of sim_telarray
  multiplicity_offset     -0.5; majority, amplitude output: the group sum is (sum - offset) / 100
                          pixels, offset in -0.5 .. 0.5 (sim_telarray MULTIPLICITY_OFFSET)
  min_time                0 ns; majority group: minimum time over the group threshold
  min_sigsum              0 mV ns; majority group: minimum integral over the group threshold
  asum_shape              empty list; analog sum: shaping sampled at time_step (empty = delta,
                          as sim_telarray with ASUM_SHAPING_FILE none)
  asum_offset             0 ns; analog sum: the shaped sample k takes the input at k + asum_offset /
                          time_step (sim_telarray ASUM_OFFSET, truncated to steps)
  digital sum (sim_telarray DSUM_*; FADC counts and samples; defaults inactive except dsum_pedsub):
  dsum_pedsub             true; subtract the gain-0 pedestal, truncated to an integer (DSUM_PEDSUB)
  dsum_pre_clipping       0 counts; clip after pedestal subtraction, before shaping (DSUM_PRE_CLIPPING)
  dsum_shape              empty list; integer FIR taps over the FADC samples (DSUM_SHAPING, the
                          file values as read by sim_telarray; empty = delta)
  dsum_shape_offset       0 samples; shape offset (sim dsum_shape_offset, the shape centre)
  dsum_offset             0 ns; added to the shape offset as (int)(dsum_offset x sampling_rate)
                          samples (DSUM_OFFSET)
  dsum_ignore_below       0 counts; shaped samples below this are set to 0 (DSUM_IGNORE_BELOW)
  dsum_zero_clip          0; > 0 sets negative shaped samples to 0 when ignore_below is 0;
                          < 0 clamps pre-summed patch sums at 0 (DSUM_ZERO_CLIP)
  dsum_prescale           [1, 1]; [numerator, denominator]; shaped samples x num / den, truncated
                          toward zero; equal entries are inactive (DSUM_PRESCALE)
  dsum_presum_shift       0; right bit shift of patch sums (DSUM_PRESUM_SHIFT)
  dsum_presum_max         0; upper limit of patch sums before the shift, 0 = none (DSUM_PRESUM_MAX)
provenance
  model_version   string
  telescope       string
  parameters      {name: {instrument, version, unit, sha256}} for model parameters, or
                  {source, ref, value} for values taken from sim_telarray defaults or constants
  ignored         optional list of {name, value}: active simulation-model settings that the
                  schema cannot represent and that the exporter dropped on explicit request
variations        optional; absent = no channel variation (see below)
  qe_relative_sigma                   relative sigma of QE per pixel (QE_VARIATION)
  gain_relative_sigma                 relative sigma of gain per pixel (GAIN_VARIATION)
  voltage_relative_sigma              relative sigma of the total voltage (PM_VOLTAGE_VARIATION)
  sensitivity_relative_sigma          list per gain: FADC sensitivity (FADC_VAR_SENSITIVITY)
  pedestal_sigma                      list per gain: counts (FADC_VAR_PEDESTAL, FADC_LG_VAR_PEDESTAL)
  discriminator_threshold_sigma       mV (DISCRIMINATOR_VAR_THRESHOLD x DISCRIMINATOR_SCALE_THRESHOLD)
  discriminator_gate_length_sigma     ns (DISCRIMINATOR_VAR_GATE_LENGTH)
  discriminator_time_over_threshold_sigma  ns (DISCRIMINATOR_VAR_TIME_OVER_THRESHOLD)
  transit_time_sigma                  ns, per event and pixel (TRANSIT_TIME_RANDOM)
  pedestal_event_sigma                list per gain: counts, per event (FADC_SYSVAR_PEDESTAL)
  flatfielding                        boolean (FLATFIELDING)
  sensitivity_shared_between_gains    optional boolean, default false: one sensitivity draw of gain 0
                                      for all gains (FADC_LG_SENSITIVITY and FADC_LG_VAR_SENSITIVITY
                                      = -1, sim_signal.c:783-785); equal sigmas required
  transit_time_error                  optional ns, run-level Gaussian per pixel (TRANSIT_TIME_ERROR)
  transit_time_compensate_step        optional ns (TRANSIT_TIME_COMPENSATE_STEP)
  transit_time_compensate_error       optional ns (TRANSIT_TIME_COMPENSATE_ERROR)
  discriminator_output_var_percent    optional percent (DISCRIMINATOR_OUTPUT_VAR_PERCENT)
  voltage         {transit_time, transit_time_first_dynode: ns (PM_TRANSIT_TIME[0], [1]),
                  first_dynode_fraction: 0..1 (PM_TRANSIT_TIME[2] / [3]), gain_index (PM_GAIN_INDEX)}
```

Curves are `{"x": [...], "y": [...]}` with strictly increasing `x`, linear between nodes and zero
outside the tabulated range. Tables are `{"u": [...], "v": [...], "values": [...]}`, bilinear
inside and zero outside.

Pixel indices in trigger groups refer to the order of the `pixels` columns.

Per-pixel variations (`trigger.pixel_threshold_offset` mV, `pixel_gate_length` ns,
`pixel_time_over_threshold` ns; empty = nominal) replace the nominal value for the majority
discriminators.

### Trigger semantics (sim_telarray)

Reference: `sim_telarray/common/sim_signal.c` (discriminator 2326-2420, logic 2275-2300, output
shaping 2446-2520, analog sum shaping 2588-2616, majority group 3258-3440, analog sum group
3467-3510, group times 3424 and 3503), `sim_config.c` (rise and fall steps 5314-5330, analog sum
5351-5366, discriminator settings 6100-6112), `hess/cta_defaults.h` 228-320. Discriminator
threshold and gate: `sim_signal.c` 1142-1185.

- Discriminator (per pixel, per step): over threshold while the signal is at or above
  `threshold x threshold_scale`, lowered by `hysteresis` only inside an episode. The discriminator
  fires when the episode lasts `time_over_threshold` and the integral of (signal - threshold)
  reaches `sigsum_over_threshold`. Gate: `gate_length` steps from the firing step (strict: a new
  gate starts only when none is open).
- Majority group, logic (`output_rise_time = output_fall_time = 0`): count of fired members with
  an open gate. Amplitude: sum of the outputs in percent (rise and fall ramps as sim_telarray),
  n = (sum - offset) / 100. The group is over threshold while n (or the count) reaches the
  multiplicity; it fires at the first step that is over threshold for `min_time` with an
  integral excess of at least `min_sigsum / output_amplitude` pixel steps, and whose required
  members are all at full output.
- Majority pre-summation (`presum_from`, sim_telarray `head[a,b]` with discriminator inputs,
  `sim_imaging.c:6810-6850, 7110-7124`): the analog signal rows of the listed pixels are added to
  the discriminator input of their head pixel, before the discriminator (`sim_signal.c:1764-1793`).
  The listed pixels have no discriminator of their own (`sim_signal.c:2247-2254`) and do not fire.
  The head is the group member. A source feeds one head for the whole camera, as sim_telarray
  assigns `disc_input_to` globally (`sim_imaging.c:7116-7124`); the validation rejects a source
  listed for two heads, a head that is a source, a source that is a member, and a pixel listed
  as its own source. Trigger masks: a masked head does not fire, a masked source contributes
  nothing, a trigger-disabled source still contributes (sums do not check the flag).
- Analog sum: shaping (`asum_shape`, `asum_offset`), then clipping per pixel, then the group sum,
  which fires at the first step strictly above the threshold. sim_telarray has no analog-sum
  pre-summation (`sim_imaging.c:6816-6821` accepts `head[a,b]` only for majority and digital
  sum groups), so the model rejects `presum_from` for this kind.
- Group time is the sample time t0 + k * time_step (+ delay); the camera time is the earliest group.
- Majority output per pixel: with `trigger.pixel_output_amplitude` (realized, per pixel, mV) the full
  output of a pixel is 100 x value / output_amplitude percent (sim_telarray disc_output_intamp, an
  integer rounded half up), used for the ramps and for the required-member test (amp >= full).
- Trigger-disabled pixels (`pixel_trigger_disabled`, realized) never fire a discriminator but still
  contribute to analog and digital sums, as in sim_telarray (`sim_signal.c` 2382; the sums do not
  check the flag).

### Digital sum (sim_telarray)

Reference: `sim_telarray/common/sim_signal.c` (per pixel 2638-2796, group 3562-3733, time 3674-3678),
`sim_config.c` (setup 5369-5447, shape reading `read_shape` 4460-4560), `common/sim_imaging.c`
(pre-summation of trigger members 6810-6850, 7022-7044), `hess/cta_defaults.h` 250-260, 262.
Integer arithmetic (`dsum_t` is `int` unless `DSUM_DOUBLE`, `common/mc_aux.h` 1169-1173).

For each pixel, in this order (masked and trigger-disabled pixels give 0):

1. `z = counts - (dsum_pedsub ? (int) pedestal_p : 0)`; `pedestal_p` is the gain-0 pedestal of
   pixel p, truncated. It is the calibrated per-pixel pedestal, `pedestal` + the realized
   `pixels.pedestal_offset[0][p]` (sim_signal.c:1085), plus the mean NSB baseline of the pixel,
   `amplitude x gain_scale x nsb_rate x integral(pulse shape)` (sim_signal.c:986-988), when the FADC
   is DC coupled (`fadc_ac_coupled` false) and the NSB is in the signal. sim_telarray subtracts
   `pedestal_nsb[0]` (sim_signal.c:2644). With AC coupling the baseline is removed from the samples
   instead, so the pedestal is the plain one. The event-level pedestal offset (`pedestal_event_sigma`)
   and the calibration error of the pedestal (`FADC_ERR_PEDESTAL`) are not in sim_telarray's
   `pedestal_nsb` and are not subtracted here.
2. `z = min(z, dsum_pre_clipping)` if `dsum_pre_clipping > 0`.
3. Shaping: `s[j] = sum_i shape[i] z[clamp(j - i + ks)]`, `ks = dsum_shape_offset +
   (int)(dsum_offset x sampling_rate)`. Indices are clamped to the trace (the first and last sample
   are extended as constants). An empty shape is the delta `{1}`, which still applies `ks`.
4. `dsum_ignore_below > 0`: `s < ignore_below` gives 0; otherwise `dsum_zero_clip > 0`: `s < 0`
   gives 0.
5. Prescale, if the entries differ: `s = (s x num) / den` in integer arithmetic, truncated toward zero.
6. `dsum_clipping > 0`: `s = min(s, clipping)`.

Per group, the members are the pixels of the group. With pre-summation (`presum_from`, sim
`head[a,b]`), member j is the patch `s[head] + sum s[presum_from]`. If the presum path is active
(`dsum_presum_shift > 0`, `dsum_presum_max > 0` or `dsum_zero_clip < 0`), the patch is limited to
`[0, presum_max]` (`presum_max` 0 means 2^24 - 1) and shifted right by `dsum_presum_shift`. Without
pre-summation each pixel is shifted by `dsum_presum_shift`. The group sum is strictly compared with
the threshold, `sum > threshold`, and fires at the first sample where that holds. The group time is
the sample time `t0 + k / sampling_rate` plus `delay`. sim_telarray uses `k x interval -
trigger_delay_compensation[2]`, so the exporter writes `delay = -trigger_delay_compensation[2]`.

A digital sum runs on FADC samples: `time_step` must equal `1 / sampling_rate` (checked by
`CompiledCamera`), and the counts must be integers. The `dsum_shaping` file must hold integer taps
(sim_telarray rejects non-integer values); `dsum_shaping_renormalize` is not represented and must be
false. For the FlashCam model 7.0.0 (`MSTx-FlashCam`): `dsum_pedsub` false, `dsum_shape` = [1, 1, -1,
-1] with `dsum_shape_offset` 0 (the centre of gravity of this kernel is undefined, sim gives 0),
`dsum_zero_clip` 1, `dsum_prescale` [42, 256], `dsum_clipping` 85, `dsum_presum_shift` 1,
`dsum_presum_max` 127, `threshold` 55, `dsum_pre_clipping` 0, `dsum_ignore_below` 0, `dsum_offset`
0 ns, `trigger_delay_compensation` 0, 48 FADC bins at 250 MHz (`dsum_threshold` 2.0.1,
`dsum_prescale` 2.0.0, other parameters version 1.0.0).

AC coupling of the trigger path (`electronics.disc_ac_coupled`) subtracts the mean background
baseline from the trigger-path signal in the telescope task, before every trigger kind. Not
implemented: a shaping file with a centre of gravity (the exporter must pass `dsum_shape_offset` and `asum_offset`),
and pixel trigger times. The analog and majority paths do not use `dsum_*`.

### Detection filter (sim_telarray camera filter)

Reference: `sim_config.c:5801-5848` (read and apply), `rpolator.c:1095-1106` (zxmax),
`rpolator.c:3111-3121` (1-D lookup of the zxmax envelope, scheme -1), `sim_telarray.c:3166-3171`
(per-photon factor). The SSTS-01 table is `camera_filter-3.0.0` (SSTS-design; 401 wavelengths
200-1000 nm in 1 nm steps, 71 incidence angles 0-70 deg in 1 deg steps, transmission up to 0.957),
read from `simulation-models/.../SSTS-design/camera_filter/camera_filter-3.0.0.ecsv`. Its wavelength
column is the table x axis, its incidence angle the y axis (`yscale=deg2rad`).

sim_telarray splits a 2-D filter `q(lambda, theta)` into two factors:

- cover projection `cover(lambda) = max over theta of q(lambda, theta)` (sim `zxmax`, the upper
  envelope along the angle, linear in wavelength). It multiplies the QE table of the telescope
  (`sim_config.c:5828-5829`, evaluated at `i + 0.5` nm).
- per photon: `releff *= q(lambda, ti) / cover(lambda)` with `ti = atan(sqrt(xscam^2 + yscam^2))`,
  the angle of the photon to the camera axis (`sim_telarray.c:3166-3171`); no change when the
  cover is zero, where sim sets `releff = 0`.

The product is `QE x cover x q / cover = QE x q`. obdeect applies `q` directly, so the QE curve
must not contain the cover factor: the exporter writes `quantum_efficiency` as it is and the full
2-D table as `filter`. `filter_cover` (C++, `detection.hpp`) gives the cover projection.

Angle reference: `filter_angle` selects the angle in `q`. `pixel_normal` (default, the earlier
behaviour) uses the angle between the photon and the pixel normal. `camera_axis` uses
`atan2(sqrt(cx^2 + cy^2), cz)` of the photon direction in the C frame, which equals sim's `ti` for
`cz > 0`. Light guides keep the pixel-normal angle. A photon behind the pixel surface
(`d . n <= 0`) is still counted as back-side (`weight_back`) in both cases.

Outside its range the filter table takes its edge values, as sim_telarray's `rpolate_2d` with clip 0
(`rpolator.c:2958-3000`); other curves are zero outside their range.
The SSTS-01 table covers 200-1000 nm and 0-70 deg. Also, obdeect's QE is continuous in wavelength,
whereas sim_telarray samples QE and cover at 1 nm bins (`sim_telarray.c:2826`, `lambda = (int)
rlambda`), so the probabilities agree up to that binning.

## Channel variations

The `variations` section holds the pixel-to-pixel and event-to-event spread of the electronics
in sim_telarray. The run-level settings are drawn once per run and telescope by
`realize_run` (`realize.hpp`), which fills the per-pixel columns (`qe_scale`, `gain_scale`,
`nsb_rate`, `time_offset`, `Pixels::pedestal_offset`, `Pixels::sensitivity`) and the realized
discriminator arrays of `trigger`. Its output has zero run-level sigmas, so realizing it again
changes nothing. The event-level settings (`transit_time_sigma`, `pedestal_event_sigma`) stay in
the model and are drawn for each event by the telescope task.

Semantics as in sim_telarray (`sim_telarray/common/`): each draw is Gaussian with mean 1
(relative) or 0 (offsets). Relative QE, gain, voltage and sensitivity factors are truncated to
positive values by rejection, as the `do { } while (<= 0)` loops in `sim_signal.c` (796-797,
812-814, 849-850, 914-915); the pedestal and threshold offsets are not truncated (1026, 1142).
The gain is divided by the QE factor when flatfielded and by the sensitivity factor in both
cases, so the digitized amplitude per photoelectron is `gain / QE` (sensitivity cancels for one
FADC per channel), while the trigger amplitude keeps `1 / sensitivity` (`sim_signal.c:849-864`).
The voltage follows the gain ratio through the gain index and sets the transit time
`(transit_time - transit_time_first_dynode) (1/sqrt(v) - 1)` (`sim_signal.c:906-933`). The NSB rate
follows the pixel QE scale (`sim_config.c:6448-6449`, `pixel_nsb_rate`); the QE draw is applied
through `qe_scale` only.

Event-level: the transit time is drawn once per pixel and applies to its primary photoelectrons
(`sim_signal.c:1814-1816, 1850`). The pedestal offset is common to all pixels of an event and is
applied to the digitized samples (`sim_signal.c:1716, 2134-2135`).

AC coupling: with `fadc_ac_coupled`, the expected NSB baseline per sample, `amplitude x gain x
rate x integral(pulse shape)`, is subtracted before digitization (`sim_signal.c:969-972, 2104`).
The same for the trigger input with `disc_ac_coupled` (`sim_signal.c:1145-1154, 1771`). The
decoupled default keeps the NSB baseline in the signal, which is the behaviour of the earlier
schema. sim_telarray's default for both flags is coupled (`hess/cta_defaults.h:313, 366`).

Shared sensitivity: with `sensitivity_shared_between_gains`, every gain uses the draw of gain 0 of
its pixel (sim_telarray: one draw when `FADC_LG_SENSITIVITY` and `FADC_LG_VAR_SENSITIVITY` are both
-1, `sim_signal.c:783-785, 819-820`). `realize_run` draws the same value for both gains.

Transit-time error and compensation (`sim_signal.c:906-946`): the delay of a pixel is the voltage
term, plus a Gaussian error with sigma `transit_time_error`. With `transit_time_compensate_step`
= s > 0, the electronics remove the delay rounded to whole steps: the delay is offset by a
Gaussian with sigma `transit_time_compensate_error` before rounding, and the residual
`delay - s floor(delay / s + 1/2)` remains. The residual is added to `pixels.time_offset`. The
draws are run-level (`realize_run`, Philox parameters 6 and 7). sim_telarray's special value
`TRANSIT_TIME_ERROR = -1` (uniform in one FADC bin) is rejected. `TRANSIT_TIME_CALIB_ERROR` only
affects the calibration times of sim_telarray and does not change the signal, so it is not
represented.

Discriminator output amplitude (`sim_signal.c:882-883`): per pixel, the output is
`round(100 + sigma N(0, 1))` percent of nominal, with sigma `discriminator_output_var_percent`
(not truncated, as sim_telarray). `realize_run` stores `output_amplitude x percent / 100` in
`trigger.pixel_output_amplitude` (mV). Only majority triggers use it; analog sums and digital sums
do not use the discriminator output in sim_telarray.

Pixel current limit (`sim_signal.c:885-896`): the DC current of a pixel is
`rate x 1e9 x gain_scale x pm_gain x elementary_charge x 1e6 x spe_norm` in uA, with the realized
effective NSB rate (nsb_rate x collection efficiency x realized qe_scale) and the realized gain. `realize_run` sets
`trigger.pixel_trigger_disabled = 1` for pixels at or above `limit_ua` and for pixels that are off.
The flag is evaluated once per run and telescope (sim_telarray evaluates it at initialization and
again only when the telescope is re-aligned, `sim_config.c:6440-6458, 6809-6818`; that case is not
represented). sim_telarray excludes a disabled pixel from discriminator firing only; the analog
sum keeps it.

NSB window: the background is generated over the trace and the trigger window, extended before the
earlier of the two by the pre-history `nsb_prehistory`: the longest end of the model's pulse shapes
(FADC gains and discriminator path) plus one sampling interval. A sample sees a photoelectron only
up to the shape's end, so this covers every pulse that reaches the first sample (the discriminator
bin placement and shaping memory fall within the extra interval). This is sim_telarray's
REVISED_NSB_HANDLING (`sim_signal.c:1941-1955`, the NSB starts bkg_shape_length bins before the
trace). Without it the first samples miss the NSB pulses that started before the trace, and an
AC-coupled baseline sits about 4 ADC low in those samples. With it, every sample averages to the
pedestal (AC coupling) or to pedestal plus the expected baseline (DC coupling), checked for a
150 ns FADC shape at 4 ns samples (test_electronics). For the FlashCam model (MSTS-02, 145 ns shape,
250 MHz), a pedestal run with NSB is flat from sample 0 (242.5 ADC; 243.4 with the NSB scale of the
sim run, see the MST comparison).

Readout window: a trigger time before the trace (or after its end) is clamped so that the window
lies in the trace, as sim_telarray does (`sim_signal.c:2873-2877`); no valid model fails.

Trigger-path window: `trigger_path_offset` moves the start of the trigger grid. The background is
generated over both the trace and the trigger window. A PE's discriminator pulse starts at the
FADC bin that holds it (sim_telarray placement), so a pulse that lies before `trace_start` can
trigger, as in sim_telarray with `disc_start > 0`.

Not represented: sim_telarray's sigsum-over-threshold variation, the high-gain/low-gain ratio
variation (`HG_LG_VARIATION`), the uniform transit-time error (`TRANSIT_TIME_ERROR = -1`) and more
than one FADC per channel. The exporter must still fail on an active setting it cannot represent.

## Limits

This version represents one trigger kind per camera, FADC values point-sampled at the bin end with
1/40-sample phase quantisation (sim_telarray timing, see docs/camera/architecture.md) and an effective
single-photoelectron spectrum. An exporter fails on any active simulation-model setting that
the schema cannot represent, instead of dropping it, unless the caller names that setting
explicitly; it is then listed in `provenance.ignored`, and a model with ignored settings cannot
claim parity for them. A wavelength-only window or filter table is written as an
angle-independent `filter` table, as sim_telarray applies it. A 2-D camera filter is written as the
full table with `filter_angle: "camera_axis"`, and the QE without the cover factor (see
"Detection filter").
