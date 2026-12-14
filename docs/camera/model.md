# Camera model

A camera model is the immutable, resolved description of one telescope camera. simtools
writes it as JSON from the resolved simulation-model parameters. obdeect never fills in CTAO
values: every field is required unless marked optional, and unknown keys are rejected.

Schema `obdeect.camera.model`, version `0.1.0`. Readers reject other major versions.

## Units and frames

Lengths in m, times in ns, wavelengths in nm, angles in rad, rates in GHz (photoelectrons per
ns). Analog trigger amplitudes and thresholds use the trigger-path unit (mV); digital sums use
FADC counts. A photon starts at (x, y, z) in the C frame with direction (cx, cy, cz), `cz > 0`
towards the camera (`cz < 0` for a dual-mirror model with `pixel_frame` "T", see
[](#pixel-frame)), and time t at that point. The optional z column is the hit height on a curved
focal surface; without it z = 0 (a hit on the camera plane). Pixel x, y, z are the pixel centres
(telescope axes, z the height of the centre above the camera plane). Each pixel's sensitive surface
is the plane through its centre with the unit normal (nx, ny, nz), so `cos(incidence) = d · n`.
The camera follows the photon along its direction to the pixel plane it reaches: the pixel is the
one whose plane crossing lies inside its shape (see [](#pixel-assignment)), and the flight time
from the start to that crossing, path / c, is added to t together with the pixel time offset.
For flat pixels on the camera plane the crossing is the photon's own x, y and the path is 0. The
C-frame convention is in [](../stream/format.md#camera-frame-convention).

(pixel-assignment)=
### Pixel assignment

The photon is intersected with the plane of the nearest pixel centre; if the crossing lies inside
that pixel's shape in the plane, the pixel is hit. Otherwise the crossing is looked up again and
the search repeats (at most 16 steps; a photon that does not settle is in no pixel). A crossing
behind the start is accepted, since a hit on a curved surface can lie slightly behind its tangent
plane. Module-tilted pixels of a curved focal surface (simtools exports one
normal per module, the tangent at the module centre, and the module's mean height) therefore pick
the module plane the photon actually reaches. The aperture axes follow the shortest rotation
from the camera axis to the pixel normal, as in sim_telarray's module tilt.
This fixes the orientation of a square or hexagonal aperture within its pixel plane.

Pixel shapes: `size` is the flat-to-flat width of a hexagon, the side of a square and the
diameter of a circle. At `pixel_rotation = 0` a hexagon has two vertices on the x axis and a
square has sides parallel to the axes. `pixel_rotation` turns all pixel shapes
counter-clockwise.

(pixel-frame)=
### Pixel frame and mirror class

`pixel_frame` says in which orientation the pixel data are given. Absent (or null) means
`"sim_telarray"`, the orientation sim_telarray uses, and is the behaviour of models without the
key. `"T"` is the telescope-aligned orientation. For a dual-mirror camera (mirror class 2) the pixel
positions are the camera-file positions with no flip, the pixel normals point to -z (nz < 0), and
`pixel_rotation` has the camera-file sign. The EventIO writer converts such a model to the
sim_telarray orientation before it writes the camera settings, by negating y, z, ny, nz and
`pixel_rotation` (nx is not negated), so the EventIO bytes are the same as for the sim_telarray
model. A single-mirror camera (mirror class 1) is the same in both orientations.
With `pixel_frame` absent or "sim_telarray" the camera requires cz > 0, as before.

`mirror_class` (integer 1 for a single mirror, 2 for a dual mirror) is required if and only if
`pixel_frame` is `"T"`. Other values of `pixel_frame`, other values of `mirror_class`, and a
`mirror_class` with `pixel_frame` absent or `"sim_telarray"` are errors. With `"T"` every pixel
normal must point the way the light travels: nz > 0 for mirror class 1 and nz < 0 for mirror class
2; a normal with the other sign would count every photon as a back-side hit, so the model is
rejected. A model with either key
is rejected by a reader that does not know the keys (the key check rejects unknown keys), so an
older obdeect does not orient a T-frame model wrongly.

## Layout

```text
schema            "obdeect.camera.model"
schema_version    "0.1.0"
name              string
pixel_shape       "hexagon" | "square" | "circle"
pixel_size        m
pixel_rotation    rad
pixel_frame       optional: "sim_telarray" (absent) | "T", see the pixel frame section
mirror_class      optional: 1 | 2, required with pixel_frame "T" and not given otherwise
pixels            columns, one value per pixel:
  x y z           m, pixel centre
  nx ny nz        unit normal
  id module       integers, preserved identifiers and order
  enabled         0 | 1
  qe_scale        relative QE/PDE
  gain_scale      relative gain
  nsb_rate        GHz, night-sky photoelectron rate of the pixel before the QE and the
                  collection efficiency. The effective
                  rate of the pixel is nsb_rate x detection.collection_efficiency x qe_scale
                  (`pixel_nsb_rate`); realize_run changes qe_scale (the QE
                  draw) and leaves nsb_rate as it is, so the QE is applied once.
  time_offset     ns, for example the transit time
detection
  quantum_efficiency    curve {x: nm, y: 1}
  filter                optional table {u: rad (incidence), v: nm, values: row-major}; the full
                        transmission (see "Detection filter")
  filter_angle          optional, default "pixel_normal": angle at which the filter is evaluated,
                        "pixel_normal" (angle to the pixel normal) or "camera_axis" (angle to the
                        camera axis, for a camera filter). Needs a filter table.
  light_guide           optional curve {x: rad (incidence), y: 1}
  collection_efficiency 0..1
  camera_transmission   optional, (0, 1], default 1: constant factor of the detected photons. The
                        camera applies it to camera-frame photons whose efficiency status says
                        `camera_transmission` is pending or absent, and not when it is `applied`
                        (the ray tracing applied it). It is not applied to the night-sky rate.
                        Its efficiency status `envelope` is an error. See
                        [efficiency status](../stream/efficiency-status.md#camera-transmission).
  pixel_cells           optional integer, default 0 = no saturation: SiPM cells per pixel. A pixel
                        with n primary photo-electrons scales all its pulses (signal and NSB) by
                        exp(-(n - 1) / pixel_cells). Physical reading: after n - 1 photo-electrons have
                  hit random SiPM cells, a new one finds a free cell with probability
                  exp(-(n - 1) / cells). The NSB
                        baseline is the event-independent unsaturated expectation, so a saturated
                        pixel shows a negative residual (sat - 1) x baseline in AC-coupled traces
                        and triggers, with sat the scale factor above.
spe
  amplitude_pdf   curve over amplitude in units of the mean single-photoelectron amplitude.
                  Negative values that are negligible (|y| <= 1e-9 of the peak, e.g. the -1e-64
                  tails of measured tables) are read as 0, with no visible effect on the
                  distribution. Clearly negative values are rejected. Signal photoelectrons draw
                  their amplitudes from it.
                  `obdeect.camera.simulate.spe_mean` returns the mean sampled amplitude.
  amplitude_pdf_nsb  optional curve, same units and checks: the amplitude distribution of the
                  night-sky photoelectrons. If absent, NSB uses amplitude_pdf. The NSB amplitudes
                  are drawn from this table. The NSB baselines (FADC
                  and discriminator AC coupling, digital-sum pedestal) use the mean of
                  `amplitude_pdf` (the signal, prompt spectrum). With AC
                  coupling the NSB pulses then leave a residual of (NSB mean - signal mean) in the
                  signal. The NSB baseline is the event-independent unsaturated expectation, so a
                  saturated pixel (`pixel_cells`) shows a negative residual (sat - 1) x baseline.
  time_jitter     ns (Gaussian sigma)
electronics
  sampling_rate   GHz
  n_samples       samples per readout
  readout_offset  ns, readout window start relative to the telescope trigger time
  analog_step     ns, step of the oversampled analog signal
  trace_start     ns, start of the simulated signal relative to the event time origin t0 (exporter
                  value 0). t0 = median photoelectron time - fadc_delay per event
                  (architecture.md, timing conventions); the FADC grid starts at t0 + trace_start.
  trace_length    ns; trace_length x sampling_rate must be a whole number of FADC bins
  photon_delay    optional ns, default 0 (the value comes from the model, not the code). It is
                  part of fadc_delay, so the light sits photon_delay later in the trace.
  gains           list, high gain first: {pulse_shape: curve (ns, peak 1), amplitude: counts
                  per mean photoelectron at the peak, pedestal: counts per sample, noise: counts,
                  max_signal: counts}
  fadc_ac_coupled optional boolean, default false: subtract the expected NSB baseline from the
                  FADC samples
  disc_ac_coupled optional boolean, default false: the same for the trigger input
  n_samples       must not exceed trace_length x sampling_rate: the readout window lies in the
                  trace (checked at load time)
  trigger_path_offset optional ns, default 0: start of the trigger-path window relative to
                  trace_start; the window is trace_length long. A negative value starts the
                  discriminator window before the readout window; the exporter writes
                  -disc_start / sampling_rate (disc_start in FADC bins). Analog and majority
                  trigger times are reported in the discriminator frame (trace time -
                  trigger_path_offset); the readout is anchored to them. See
                  docs/camera/architecture.md, timing conventions. Not allowed for digital sums.
  nsb_autoscale_airmass optional [a, e], default [0, 0] = inactive: zenith
                  auto-scale of the NSB. For a telescope at
                  zenith z, X = (1 - 0.96 sin^2 z)^(-1/2) and the NSB scale is
                  ((1 - a) + a X) exp(-e (X - 1)).
                  Applied when the camera is compiled with the zenith (`zenith`, `--zenith-deg`);
                  not combined with an explicit NSB scale.
  pixel_current   optional object, absent = inactive:
                  {limit_ua: uA, pm_gain: photomultiplier gain,
                  spe_norm: achieved / expected mean single-p.e. signal,
                  elementary_charge_c: C}. `elementary_charge_c` must be the exact SI value,
                  1.602176634e-19 C. The exporter is outside this repository and must pass it.
                  The core checks only that it is finite and > 0, not its value. See the channel
                  variations for the pixel current.
trigger
  kind            "analog_sum" | "majority" | "digital_sum"
  groups          list of {pixels: [index], required: [0|1], multiplicity, presum_from: optional
                  list per member of [index] (majority and digital sum pre-summation, see below;
                  not allowed for analog sums)}
  pulse_shape     curve (ns, peak 1); required for analog paths. Discriminator pulse for the
                  majority and analog sum kinds
  amplitude       trigger-path amplitude per mean photoelectron (analog paths)
  threshold       mV (analog sum or majority discriminator) or counts (digital sum)
  clipping        per-pixel clipping, 0 = none; analog sum: after the shaping; digital sum:
                  digital sum clipping, after shaping and prescale (counts, integer)
  gate_length     ns, discriminator output gate (majority). Only the absolute value is used
  hysteresis      mV, discriminator hysteresis (majority)
  time_step       ns, step of the trigger evaluation. Majority and analog sum: one
                  discriminator sub-bin, (1 / sampling_rate) / 4
  delay           ns, added to the local trigger time
  min_photons     optional, default 0 = off: telescope skip cut on the photons entering the camera
                  (sum of the photon weights before detection, see "Telescope skip cut")
  min_photoelectrons  optional integer, default 0 = off: telescope skip cut on the primary
                  photoelectrons (after detection, before the electronics)
  store_photoelectrons  optional integer, default -1 = off: keep the primary photoelectron list
                  (pixel, time) of a telescope event with at least max(min_photoelectrons,
                  store_photoelectrons) photoelectrons for the EventIO output (see eventio.md);
                  values below -1 are rejected
  optional parameters (absent keys take the default listed in [](#defaults)):
  threshold_scale         1; majority: discriminator threshold = threshold x threshold_scale
  time_over_threshold     0 ns; majority: a discriminator must stay over threshold this long
  sigsum_over_threshold   0 mV ns; majority: and the integral of (signal - threshold) over it
                          must reach this value
  gate_strict             false; majority: strict gate, one output gate per over-threshold
                          episode (negative gate length)
  output_amplitude        0 mV; majority: discriminator output amplitude, which converts
                          min_sigsum to pixel steps (0 = no minimum integral)
  output_rise_time        0 ns; majority: output rise. output_fall_time 0 ns: output fall.
                          Both 0 selects the binary logic
  multiplicity_offset     -0.5; majority, amplitude output: the group sum is (sum - offset) / 100
                          pixels, offset in -0.5 .. 0.5
  min_time                0 ns; majority group: minimum time over the group threshold
  min_sigsum              0 mV ns; majority group: minimum integral over the group threshold
  asum_shape              empty list; analog sum: shaping sampled at time_step (empty = delta)
  asum_offset             0 ns; analog sum: the shaped sample k takes the input at k + asum_offset /
                          time_step (truncated to steps)
  digital sum (FADC counts and samples; defaults in [](#defaults)):
  dsum_pedsub             true; subtract the gain-0 pedestal, truncated to an integer
  dsum_pre_clipping       0 counts; clip after pedestal subtraction, before shaping
  dsum_shape              empty list; integer FIR taps over the FADC samples (empty = delta)
  dsum_shape_offset       0 samples; shape offset (the shape centre)
  dsum_offset             0 ns; added to the shape offset as (int)(dsum_offset x sampling_rate)
                          samples
  dsum_ignore_below       0 counts; shaped samples below this are set to 0
  dsum_zero_clip          0; > 0 sets negative shaped samples to 0 when ignore_below is 0;
                          < 0 clamps pre-summed patch sums at 0
  dsum_prescale           [1, 1]; [numerator, denominator]; shaped samples x num / den, truncated
                          toward zero; equal entries are inactive
  dsum_presum_shift       0; right bit shift of patch sums
  dsum_presum_max         0; upper limit of patch sums before the shift, 0 = none
provenance
  model_version   string
  telescope       string
  parameters      {name: {instrument, version, unit, sha256}} for model parameters, or
                  {source, ref, value} for values taken from defaults or constants
  ignored         optional list of {name, value}: active simulation-model settings that the
                  schema cannot represent and that the exporter dropped on explicit request
  applied_upstream  optional list of {name, applied_by, value}: factors of camera-frame photons
                  that an upstream module applies, not the camera. The exporter (simtools) writes
                  none; the constant camera transmission is detection.camera_transmission.
optics            optional; absent = not given. The EventIO camera settings need a focal length:
                  from here, or from the caller (`--focal-length`), which must then agree.
  focal_length            m, nominal focal length
  effective_focal_length  m, effective focal length, 0 = unknown. Otherwise
                  within [0.9, 1.25] x focal_length; the exporter writes 0 for a value outside
                  that range.
variations        optional; absent = no channel variation (see below)
  qe_relative_sigma                   relative sigma of QE per pixel
  gain_relative_sigma                 relative sigma of gain per pixel
  voltage_relative_sigma              relative sigma of the total voltage
  sensitivity_relative_sigma          list per gain: FADC sensitivity
  pedestal_sigma                      list per gain: counts
  pedestal_calibration_sigma          optional list per gain: counts, calibration estimate error
  discriminator_threshold_sigma       mV
  discriminator_gate_length_sigma     ns
  discriminator_time_over_threshold_sigma  ns
  transit_time_sigma                  ns, per event and pixel
  pedestal_event_sigma                list per gain: counts, per event
  flatfielding                        boolean
  sensitivity_shared_between_gains    optional boolean, default false: one sensitivity draw of gain 0
                                      for all gains; equal sigmas required
  transit_time_error                  optional ns, run-level Gaussian per pixel
  transit_time_compensate_step        optional ns
  transit_time_compensate_error       optional ns
  discriminator_output_var_percent    optional percent
  voltage         {transit_time, transit_time_first_dynode: ns,
                  first_dynode_fraction: 0..1, gain_index}
```

Curves are `{"x": [...], "y": [...]}` with strictly increasing `x`, linear between nodes and zero
outside the tabulated range. Tables are `{"u": [...], "v": [...], "values": [...]}`, bilinear
inside and zero outside.

Pixel indices in trigger groups refer to the order of the `pixels` columns.

Per-pixel variations (`trigger.pixel_threshold_offset` mV, `pixel_gate_length` ns,
`pixel_time_over_threshold` ns; empty = nominal) replace the nominal value for the majority
discriminators.

### Trigger semantics

- Discriminator (per pixel, per step): over threshold while the signal is at or above
  `threshold x threshold_scale`, lowered by `hysteresis` only inside an episode. The discriminator
  fires when the episode lasts `time_over_threshold` and the integral of (signal - threshold)
  reaches `sigsum_over_threshold`. Gate: `gate_length` steps from the firing step (strict: a new
  gate starts only when none is open).
- Majority group, logic (`output_rise_time = output_fall_time = 0`): count of fired members with
  an open gate. Amplitude: sum of the outputs in percent (rise and fall ramps as above),
  n = (sum - offset) / 100. The group is over threshold while n (or the count) reaches the
  multiplicity; it fires at the first step that is over threshold for `min_time` with an
  integral excess of at least `min_sigsum / output_amplitude` pixel steps, and whose required
  members are all at full output.
- Majority pre-summation (`presum_from`, `head[a,b]` lists): the analog signal rows of the listed
  pixels are added to the discriminator input of their head pixel, before the discriminator. The
  listed pixels have no discriminator of their own and do not fire. The head is the group member.
  A source feeds one head for the whole camera; the validation rejects a source listed for two
  heads, a head that is a source, a source that is a member, and a pixel listed as its own source.
  Trigger masks: a masked head does not fire, a masked source contributes nothing, a
  trigger-disabled source still contributes (sums do not check the flag).
- Analog sum: shaping (`asum_shape`, `asum_offset`), then clipping per pixel, then the group sum,
  which fires at the first step strictly above the threshold. The analog sum has no pre-summation
  (`presum_from` is rejected for this kind).
- Group time is the sample time t0 + k * time_step (+ delay); the camera time is the earliest group.
- Majority output per pixel: with `trigger.pixel_output_amplitude` (realized, per pixel, mV) the full
  output of a pixel is 100 x value / output_amplitude percent (an integer rounded half up), used for
  the ramps and for the required-member test (amp >= full).
- Trigger-disabled pixels (`pixel_trigger_disabled`, realized) never fire a discriminator but still
  contribute to analog and digital sums (the sums do not check the flag).

### Telescope skip cut

A telescope event below `min_photons` or `min_photoelectrons` is skipped, in this order:
the photon count is compared before detection (no detection is run), the photoelectron count after
detection and before the electronics. A skipped event has no
electronics, no NSB, no trigger and no readout, not even a forced readout (`--readout-all`,
`forced_readout_time`). Its counts keep the photons (`rows`, `weight_in`) and, for a
photoelectron skip, the detected photoelectrons. The comparison is strict: an event with exactly
the minimum is kept. A minimum of 0 is off. Calibration (pedestal) events are never skipped,
since they have no photons. The array decision reads a skipped telescope as `skipped`: it is
neither missing nor in coincidence (`docs/camera/architecture.md`).

The photon count of `min_photons` is the `photons_fiducial` of the event's `telescope_end` record
when the stream gives it: the sum of the CORSIKA bunch sizes at the telescope's fiducial sphere,
before mirrors and quantum efficiency, as sim_telarray applies its `min_photons`. Without that key
the count is the photons entering the camera: the sum of the photon weights, each divided by its
efficiency bound when the efficiency status gives one (so thinned photons count as the unthinned
photons they stand for). The count is taken before detection, so an event below `min_photons` is
skipped without detection, whatever its photoelectrons would be. `weight_in` is the plain weight sum
in both cases; `photons_fiducial` (npz, when given) holds the key's value.

### Digital sum

For each pixel, in this order (masked and trigger-disabled pixels give 0):

1. `z = counts - (dsum_pedsub ? (int) pedestal_p : 0)`; `pedestal_p` is the gain-0 pedestal of
   pixel p, truncated. It is the calibrated per-pixel pedestal, `pedestal` + the realized
   `pixels.pedestal_offset[0][p]` and the realized calibration estimate error, plus the mean NSB baseline of the pixel,
   `amplitude x signal_mean x gain_scale x nsb_rate x integral(pulse shape)` (signal_mean: the mean
   of `amplitude_pdf`, the signal spectrum, also when `amplitude_pdf_nsb` is set), when the FADC is DC coupled
   (`fadc_ac_coupled` false) and the NSB is in the signal. With AC coupling the baseline is removed
   from the samples instead, so the pedestal is the plain one. The event-level pedestal offset
   (`pedestal_event_sigma`) is not subtracted here.
2. `z = min(z, dsum_pre_clipping)` if `dsum_pre_clipping > 0`.
3. Shaping: `s[j] = sum_i shape[i] z[clamp(j - i + ks)]`, `ks = dsum_shape_offset +
   (int)(dsum_offset x sampling_rate)`. Indices are clamped to the trace (the first and last sample
   are extended as constants). An empty shape is the delta `{1}`, which still applies `ks`.
4. `dsum_ignore_below > 0`: `s < ignore_below` gives 0; otherwise `dsum_zero_clip > 0`: `s < 0`
   gives 0.
5. Prescale, if the entries differ: `s = (s x num) / den` in integer arithmetic, truncated toward zero.
6. `dsum_clipping > 0`: `s = min(s, clipping)`.

Per group, the members are the pixels of the group. With pre-summation (`presum_from`),
member j is the patch `s[head] + sum s[presum_from]`. If the presum path is active
(`dsum_presum_shift > 0`, `dsum_presum_max > 0` or `dsum_zero_clip < 0`), the patch is limited to
`[0, presum_max]` (`presum_max` 0 means 2^24 - 1) and shifted right by `dsum_presum_shift`. Without
pre-summation each pixel is shifted by `dsum_presum_shift`. The group sum is strictly compared with
the threshold, `sum > threshold`, and fires at the first sample where that holds. The group time is
the sample time `t0 + k / sampling_rate` plus `delay`. The exporter writes
`delay = -trigger_delay_compensation[2]`.

A digital sum runs on FADC samples: `time_step` must equal `1 / sampling_rate` (checked by
`CompiledCamera`), and the counts must be integers. `dsum_shape` holds the integer taps inline in
the model (non-integer values are rejected); the model has no renormalisation option. A shaping kernel whose centre of gravity is undefined (for example [1, 1, -1, -1]) takes
`dsum_shape_offset` 0.

AC coupling of the trigger path (`electronics.disc_ac_coupled`) subtracts the mean background
baseline from the trigger-path signal in the telescope task, before every trigger kind. The
baseline is `amplitude x signal_mean x gain_scale x nsb_rate x integral(trigger pulse)`, with
`signal_mean` the mean of `amplitude_pdf` (the signal spectrum), the same convention as the FADC and
digital-sum baselines. The baseline is event-independent and unsaturated, so a saturated pixel
(`pixel_cells`) gives a negative residual (sat - 1) x baseline in the trigger path. Not
implemented: a shaping file with a centre of gravity (the exporter must pass `dsum_shape_offset` and
`asum_offset`), and pixel trigger times. The analog and majority paths do not use `dsum_*`.

### Detection filter

The filter is the camera-filter table of the telescope, a 2-D function
`q(lambda, theta)` of wavelength and incidence angle. It is split into two factors:

- cover projection `cover(lambda) = max over theta of q(lambda, theta)` (the upper envelope along
  the angle, linear in wavelength). It multiplies the QE table of the telescope, evaluated at the
  photon wavelength (see "Photon-sum weight").
- per photon: `releff *= q(lambda, ti) / cover(lambda)` with `ti = atan(sqrt(xscam^2 + yscam^2))`,
  the angle of the photon to the camera axis; no change when the cover is zero, where the
  efficiency is set to 0.

The detection probability applies `q` directly, so the QE curve must not contain the cover factor:
the exporter writes `quantum_efficiency` as it is and the full 2-D table as `filter`. The
photon-sum weight applies the cover once, as described under "Photon-sum weight". `filter_cover`
(C++, `detection.hpp`) gives the cover projection.

### Photon-sum weight

The photon-sum weight is the angle-independent, efficiency-weighted photon count of a telescope:
the sum over its photons of

    w x QE(lambda) x cover(lambda) x collection_efficiency x camera_transmission

where `w` is the photon weight after the atmosphere. It is written as `photons_atm_qe` in the
EventIO output (interop name) and as `weight_qe` in the camera npz output. `cover` is the
envelope of the camera filter (`filter_cover`), or 1 without a filter. It is evaluated at the photon
wavelength, linear between the nodes of the QE table and of the cover, and held at the edges of the
filter table. The light guide, the pixel factor `qe_scale` and the angle-dependent filter factor
are not included. The weight is written for every photon of the telescope, including photons that
are not detected (gaps, disabled pixels, photons from behind a pixel) and photons of skipped
events.

Wavelength binning: QE and cover are evaluated at the photon wavelength, not on a wavelength grid.
A model with tabulated bins (for example 1 nm bins evaluated at the bin edge or centre) differs for a
monochromatic line by the change of the cover over the bin offset: about half a per cent for a
filter slope of 1 % per nm and an offset of 0.5 nm. Broadband spectra average out the difference.

Angle reference: `filter_angle` selects the angle in `q`. `pixel_normal` (default) uses the angle
between the photon and the pixel normal. `camera_axis` uses `atan2(sqrt(cx^2 + cy^2), |cz|)` of
the photon direction in the C frame, the angle from the camera axis for either sign of cz (for
`cz > 0` it equals `ti`). Light guides keep the pixel-normal angle. A photon behind the pixel
surface (`d . n <= 0`) is still counted as back-side
(`weight_back`) in both cases.

Outside its range the filter table takes its edge values; other curves are zero outside their range.

## Channel variations

The `variations` section holds the pixel-to-pixel and event-to-event spread of the electronics.
The run-level settings are drawn once per run and telescope by
`realize_run` (`realize.hpp`), which fills the per-pixel columns (`qe_scale`, `gain_scale`,
`nsb_rate`, `time_offset`, `Pixels::pedestal_offset`, `Pixels::pedestal_calibration_offset`,
`Pixels::sensitivity`) and the realized discriminator arrays of `trigger`. Its output has zero
run-level sigmas, so realizing it again changes nothing. The event-level settings
(`transit_time_sigma`, `pedestal_event_sigma`) stay in the model and are drawn for each event by
the telescope task.

Each draw is Gaussian with mean 1 (relative) or 0 (offsets). Relative QE, gain, voltage and
sensitivity factors are truncated to positive values by rejection (the draws are repeated until
positive); the pedestal and threshold offsets are not truncated. The gain is divided by the QE
factor when flatfielded and by the sensitivity factor in both cases, so the digitized amplitude per
photoelectron is `gain / QE` (sensitivity cancels separately for each FADC channel), while the trigger
amplitude keeps the gain-0 `1 / sensitivity` factor. Readout noise retains each channel’s sensitivity. The voltage follows the gain ratio through the gain index and
sets the transit time `(transit_time - transit_time_first_dynode) (1/sqrt(v) - 1)`. The NSB rate
follows the pixel QE scale (`pixel_nsb_rate`); the QE draw is applied through `qe_scale` only.

Event-level: the transit time is drawn once per pixel and applies to its primary photoelectrons.
The pedestal offset is common to all pixels of an event and is applied to the digitized samples.

`pedestal_calibration_sigma` sets the Gaussian error of the initial pedestal estimate per gain
and pixel, in ADC counts per sample. It is drawn once per run and telescope independently of
the physical pedestal variation. It affects digital-sum pedestal subtraction, not raw samples.
Calibration updates and interleaved-ADC-specific estimates are not modeled.

AC coupling: with `fadc_ac_coupled`, the expected NSB baseline per sample, `amplitude x signal_mean x
gain x rate x integral(pulse shape)`, is subtracted before digitization. The same holds for the trigger
input with `disc_ac_coupled`. With an NSB spectrum the subtracted mean is the signal mean, so AC-coupled
samples keep (NSB mean - signal mean) x amplitude x gain x rate x integral. The decoupled default
keeps the NSB baseline in the signal. The default is decoupled.

Shared sensitivity: with `sensitivity_shared_between_gains`, every gain uses the draw of gain 0 of
its pixel. `realize_run` draws the same value for both gains.

Transit-time error and compensation: the delay of a pixel is the voltage term, plus a Gaussian
error with sigma `transit_time_error`. With `transit_time_compensate_step` = s > 0, the electronics
remove the delay rounded to whole steps: the delay is offset by a Gaussian with sigma
`transit_time_compensate_error` before rounding, and the residual `delay - s floor(delay / s + 1/2)`
remains. The residual is added to `pixels.time_offset`. The draws are run-level (`realize_run`,
Philox parameters 6 and 7). A uniform error within one FADC bin (a special value of the transit-time
error) is rejected. A calibration-time error does not change the signal and is not represented.

Discriminator output amplitude: per pixel, the output is `round(100 + sigma N(0, 1))` percent of
nominal, with sigma `discriminator_output_var_percent` (not truncated). `realize_run` stores
`output_amplitude x percent / 100` in `trigger.pixel_output_amplitude` (mV). Only majority triggers
use it; analog sums and digital sums do not use the discriminator output.

Pixel current limit: the DC current of a pixel is
`rate x 1e9 x gain_scale x pm_gain x elementary_charge x 1e6 x spe_norm` in uA, with the realized
effective NSB rate (nsb_rate x collection efficiency x realized qe_scale) and the realized gain.
`realize_run` sets `trigger.pixel_trigger_disabled = 1` for pixels at or above `limit_ua` and for
pixels that are off. The flag is evaluated once per run and telescope; re-alignment of the telescope
during a run is not represented. A disabled pixel is excluded from discriminator firing only; the
analog sum keeps it.

NSB window: the background is generated over the trace and the trigger window, extended before the
earlier of the two by the pre-history `nsb_prehistory`: the longest end of the model's pulse shapes
(FADC gains and discriminator path) plus one sampling interval. A sample sees a photoelectron only
up to the shape's end, so this covers every pulse that reaches the first sample (the discriminator
bin placement and shaping memory fall within the extra interval). Without the pre-history the first
samples miss the NSB pulses that started before the trace, and an AC-coupled baseline sits about
4 ADC low in those samples. With it, every sample averages to the pedestal (AC coupling) or to
pedestal plus the expected baseline (DC coupling).

Readout window: a trigger time before the trace (or after its end) is clamped so that the window
lies in the trace; no valid model fails.

Trigger-path window: `trigger_path_offset` moves the start of the trigger grid. The background is
generated over both the trace and the trigger window. A PE's discriminator pulse starts at the
FADC bin that holds it, so a pulse that lies before `trace_start` can trigger when the trigger-path
window starts earlier than the readout window.

Not represented: the sigsum-over-threshold variation, the high-gain/low-gain ratio variation, the
uniform transit-time error and more than one FADC per channel. The exporter must still fail on an
active setting it cannot represent.

(defaults)=
## Defaults

The native loader (`cpp/bindings/core.cpp`) applies these values when the key is absent; the
Python check writes nothing into the model. "Active" means the default changes the result;
"inactive" means it has no effect; "identity" means the default leaves the value unchanged.

| Key | Default | Status |
| --- | --- | --- |
| `electronics.photon_delay` | 0 ns | inactive (adds nothing to `fadc_delay`) |
| `electronics.trigger_path_offset` | 0 ns | inactive |
| `electronics.fadc_ac_coupled` | false | inactive (NSB baseline stays in the samples) |
| `electronics.disc_ac_coupled` | false | inactive |
| `electronics.pixel_current` | absent | inactive (no current limit) |
| `electronics.nsb_autoscale_airmass` | [0, 0] | inactive (no zenith scaling) |
| `detection.pixel_cells` | 0 | inactive (no cell saturation) |
| `detection.camera_transmission` | 1 | identity |
| `detection.filter_angle` | "pixel_normal" | active when a `filter` table is given |
| `detection.filter`, `detection.light_guide` | absent | inactive |
| `spe.amplitude_pdf_nsb` | absent | NSB uses `amplitude_pdf` (active: NSB draws from the signal spectrum) |
| `variations` | absent | inactive (no channel variation) |
| `variations.sensitivity_shared_between_gains` | false | inactive |
| `optics` | absent | the caller gives the focal length |
| `pixel_frame` | "sim_telarray" | identity (the orientation of models without the key) |
| `mirror_class` | absent | inactive (required with `pixel_frame` "T" only) |
| `trigger.min_photons` | 0 | inactive (no telescope skip cut) |
| `trigger.min_photoelectrons` | 0 | inactive (no telescope skip cut) |
| `trigger.store_photoelectrons` | -1 | inactive (no photoelectron list in the EventIO output) |
| `trigger.threshold_scale` | 1 | identity |
| `trigger.time_over_threshold` | 0 ns | inactive |
| `trigger.sigsum_over_threshold` | 0 mV ns | inactive |
| `trigger.gate_strict` | false | inactive (non-strict gate) |
| `trigger.output_amplitude` | 0 mV | inactive (no amplitude mode) |
| `trigger.output_rise_time`, `trigger.output_fall_time` | 0 ns, 0 ns | active: binary logic |
| `trigger.multiplicity_offset` | -0.5 | active in amplitude mode: the output sum is rounded to the nearest pixel |
| `trigger.min_time` | 0 ns | inactive |
| `trigger.min_sigsum` | 0 mV ns | inactive |
| `trigger.asum_shape` | [] | active as delta: analog sum without shaping |
| `trigger.asum_offset` | 0 ns | inactive |
| `trigger.dsum_pedsub` | true | active: the gain-0 pedestal is subtracted |
| `trigger.dsum_pre_clipping` | 0 | inactive |
| `trigger.dsum_shape` | [] | inactive as delta (the shape offset still applies) |
| `trigger.dsum_shape_offset` | 0 | inactive |
| `trigger.dsum_offset` | 0 ns | inactive |
| `trigger.dsum_ignore_below` | 0 | inactive |
| `trigger.dsum_zero_clip` | 0 | inactive |
| `trigger.dsum_prescale` | [1, 1] | identity |
| `trigger.dsum_presum_shift` | 0 | inactive |
| `trigger.dsum_presum_max` | 0 | inactive (no upper limit) |
| `groups[].presum_from` | absent | inactive (no pre-summation) |
| `provenance.ignored`, `provenance.applied_upstream` | absent | empty list (no entries) |

## Limits

This version represents one trigger kind per camera, FADC values point-sampled at the bin end with
1/40-sample phase quantisation (see docs/camera/architecture.md) and an effective
single-photoelectron spectrum. An exporter fails on any active simulation-model setting that
the schema cannot represent, instead of dropping it, unless the caller names that setting
explicitly; it is then listed in `provenance.ignored`, and a model with ignored settings cannot
claim parity for them. A wavelength-only window or filter table is written as an
angle-independent `filter` table. A 2-D camera filter is written as the
full table with `filter_angle: "camera_axis"`, and the QE without the cover factor (see
"Detection filter").
