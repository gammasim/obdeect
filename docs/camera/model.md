# Camera model

A camera model is the immutable, resolved description of one telescope camera. simtools
writes it as JSON from the resolved simulation-model parameters. obdeect never fills in CTAO
values: every field is required unless marked optional, and unknown keys are rejected.

Schema `obdeect.camera.model`, version `1.0.0`. Readers reject other major versions.

## Units and frames

Lengths in m, times in ns, wavelengths in nm, angles in rad, rates in GHz (photoelectrons per
ns). Analog trigger amplitudes and thresholds use the trigger-path unit (mV); digital sums use
FADC counts. A photon starts at (x, y, z) in the C frame with direction (cx, cy, cz), `cz > 0`
towards the camera (`cz < 0` for a dual-mirror model with `camera.pixels.frame` "T", see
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

`camera.pixels.frame` says in which orientation the pixel data are given. Absent (or null) means
`"sim_telarray"`, the orientation sim_telarray uses, and is the behaviour of models without the
key. `"T"` is the telescope-aligned orientation. For a dual-mirror camera (mirror class 2) the pixel
positions are the camera-file positions with no flip, the pixel normals point to -z (nz < 0), and
`camera.pixels.rotation` has the camera-file sign. The EventIO writer converts such a model to the
sim_telarray orientation before it writes the camera settings, by negating y, z, ny, nz and
`camera.pixels.rotation` (nx is not negated), so the EventIO bytes are the same as for the sim_telarray
model. A single-mirror camera (mirror class 1) is the same in both orientations.
With `camera.pixels.frame` absent or "sim_telarray" the camera requires cz > 0, as before.

`camera.pixels.mirror_class` (integer 1 for a single mirror, 2 for a dual mirror) is required if and only if
`frame` is `"T"`. Other values of `camera.pixels.frame`, other values of `camera.pixels.mirror_class`, and a
`camera.pixels.mirror_class` with `camera.pixels.frame` absent or `"sim_telarray"` are errors. With `"T"` every pixel
normal must point the way the light travels: nz > 0 for mirror class 1 and nz < 0 for mirror class
2; a normal with the other sign would count every photon as a back-side hit, so the model is
rejected. A model with either key
is rejected by a reader that does not know the keys (the key check rejects unknown keys), so an
older obdeect does not orient a T-frame model wrongly.

## Layout

The sections mirror the canonical simulation-model paths (`telescope.camera.pixel` is
`camera.pixels`, `telescope.camera.trigger` is `camera.trigger`, and so on), and
field names are the canonical field names. A field that varies carries its Gaussian sigma next to
its value (`threshold` and `threshold_sigma`). Values are in the units below. Absent optional keys
take the defaults of the defaults table; `null` marks an inactive optional object.

```text
schema                  "obdeect.camera.model"
schema_version          "1.0.0"
name                    string
camera
  pixels
    shape               "hexagon" | "square" | "circle"
    size                m
    rotation            rad
    frame               optional: "sim_telarray" (absent) | "T", see the pixel frame section
    mirror_class        optional: 1 | 2, required with frame "T" and not given otherwise
    layout              columns, one value per pixel:
      id                integer, unique pixel identifier; trigger groups refer to pixels by id
      module            integer, module of the pixel
      enabled           0 | 1
      x y z             m, pixel centre
      nx ny nz          unit normal of the sensitive surface
      relative_qe       relative QE of the pixel (nominal 1)
      relative_gain     relative gain of the pixel (nominal 1)
      nsb_rate          GHz, night-sky photoelectron rate of the pixel before the QE and the
                        collection efficiency (derived, see "Derived values"). The effective rate
                        is nsb_rate x photodetector.collection_efficiency x qe (`pixel_nsb_rate`);
                        realize_run changes the QE draw and leaves nsb_rate as it is.
      time_offset       ns, for example the transit time
    light_guide         null | curve {x: rad (incidence), y: 1}: light-guide response of the pixels
  entrance
    transmission        optional, (0, 1], default 1: constant factor of the detected photons. The
                        camera applies it to camera-frame photons whose efficiency status says
                        `camera_transmission` is pending or absent, and not when it is `applied`
                        (the ray tracing applied it). It is not applied to the night-sky rate.
                        Its efficiency status `envelope` is an error. See
                        [efficiency status](../stream/efficiency-status.md#camera-transmission).
    window              null (no camera window) | {type: "traced"} |
                        {type: "filter", filter: {u, v, values, angle}}
                        filter: u rad (incidence), v nm, values row-major (see "Detection filter");
                        angle "pixel_normal" (angle to the pixel normal) or "camera_axis" (angle to
                        the camera axis, for a camera filter). A traced window applies no filter.
  photodetector
    type                "pmt" | "sipm"
    detection_efficiency
                        curve {x: nm, y: 1}; relative_sigma: relative sigma of the QE per pixel
    collection_efficiency
                        0..1
    gain                {value: photomultiplier gain (1 for SiPM), relative_sigma}
    sipm                null | {cell_count: integer >= 0, 0 = no cell saturation}: SiPM cells per
                        pixel. A pixel with n primary photo-electrons scales all its pulses (signal
                        and NSB) by exp(-(n - 1) / cell_count). Physical reading: after n - 1
                        photo-electrons have hit random SiPM cells, a new one finds a free cell with
                        probability exp(-(n - 1) / cells). The NSB baseline is the event-independent
                        unsaturated expectation, so a saturated pixel shows a negative residual
                        (sat - 1) x baseline in AC-coupled traces and triggers, with sat the scale
                        factor above.
    pmt                 null | {transit_time, transit_time_first_dynode, first_dynode_fraction,
                        gain_index, relative_sigma}: ns, ns, 0..1, gain index, relative sigma of the
                        total voltage. Null gives zero transit times and no voltage relation.
    timing              {measurement_error: ns, photon_jitter: ns, event_sigma: ns}
                        measurement_error: run-level Gaussian error of the transit time per pixel;
                        photon_jitter: Gaussian sigma per photo-electron; event_sigma: Gaussian
                        sigma of the transit time per event and pixel (the primary photo-electrons
                        of a pixel share it).
    single_pe_response  {amplitude_pdf: curve, amplitude_pdf_nsb: optional curve}
                        amplitude_pdf: curve over amplitude in units of the mean single-photoelectron
                        amplitude. Negative values that are negligible (|y| <= 1e-9 of the peak, e.g.
                        the -1e-64 tails of measured tables) are read as 0, with no visible effect on
                        the distribution. Clearly negative values are rejected. Signal photoelectrons
                        draw their amplitudes from it. `obdeect.camera.simulate.spe_mean` returns the
                        mean sampled amplitude.
                        amplitude_pdf_nsb: optional curve, same units and checks: the amplitude
                        distribution of the night-sky photoelectrons. If absent, NSB uses
                        amplitude_pdf. The NSB baselines (FADC and discriminator AC coupling,
                        digital-sum pedestal) use the mean of `amplitude_pdf` (the signal, prompt
                        spectrum). With AC coupling the NSB pulses then leave a residual of
                        (NSB mean - signal mean) in the signal.
    equalisation        {flatfielding: true | false}
  signal_chain
    coupling            true: AC-coupled FADC samples (the expected NSB baseline is subtracted,
                        see "Channel variations"); false: DC coupled (default false)
    photon_delay        optional ns, default 0: the light sits photon_delay later in the trace; it
                        is part of fadc_delay.
    sensitivity_shared_between_gains
                        optional true | false, default false: every gain uses the sensitivity draw
                        of gain 0 of its pixel (equal sigmas required)
    transit_time_compensation
                        {step: ns, error: ns}; step 0 = off. See "Channel variations".
    gain_channels       list, high gain first; one or two entries:
      name              "high_gain" | "low_gain"
      pulse_shape       curve (ns, peak 1)
      intensity_templates
                        optional list (see below)
      amplitude         counts per mean photoelectron at the peak
      pedestal          counts per sample; pedestal_sigma: counts, run-level;
                        pedestal_event_sigma: counts, per event; pedestal_calibration_sigma:
                        optional counts, calibration estimate error of the initial pedestal
      noise             counts
      saturation        counts, maximum signal of the channel
      sensitivity_relative_sigma
                        relative sigma of the FADC sensitivity of the channel
  digitiser
    sampling_rate       GHz
  readout
    window              {bins: integer, samples per readout, offset: ns, readout window start
                        relative to the telescope trigger time}
  trigger
    algorithm           "analog_sum" | "majority" | "digital_sum"
    groups              list of {id: integer, pixels: [pixel id], required: [0 | 1] (one per
                        member), multiplicity: integer, presum_from: optional list per member, each
                        a list of pixel ids (majority and digital sum pre-summation, see below; not
                        allowed for analog sums)}
    delay_compensation  ns, delay compensation of the trigger (the core applies the sign)
    time_step           ns, step of the trigger evaluation: one discriminator sub-bin, (1 / sampling_rate) / 4
                        for analog and majority triggers, 1 / sampling_rate for digital sums
    current_limit       null | {limit: uA, spe_norm, elementary_charge_c}: DC current limit of a
                        pixel (see "Channel variations"). The gain of the current is
                        photodetector.gain.value; spe_norm: achieved / expected mean single-p.e. signal;
                        elementary_charge_c: C, the exact SI value 1.602176634e-19. The core checks
                        only that it is finite and > 0, not its value.
    pixel_signal        null (digital sum) | {amplitude: mV per photoelectron, coupling: true |
                        false (AC-coupled discriminator input, see "Channel variations"),
                        pulse_shape: curve (ns, peak 1)}. The discriminator pulse of the majority
                        and analog sum kinds.
    analog_sum          null | {threshold: mV, clipping: mV (after the shaping), offset: ns}
    majority            null | {threshold: mV, threshold_sigma: mV (the canonical sigma times
                        threshold_scaling, see "Derived values"), threshold_scaling: 1,
                        gate_length: ns, gate_length_sigma: ns, gate_strict: true | false,
                        hysteresis: mV, time_over_threshold: ns, time_over_threshold_sigma: ns,
                        signal_integral_threshold: mV ns, output_amplitude: mV,
                        output_amplitude_sigma_percent: percent, rise_time: ns, fall_time: ns,
                        multiplicity_offset: optional, default -0.5}
    digital_sum         null | {threshold: counts, clipping: counts, input_threshold: counts,
                        offset: ns, pedestal_subtraction: true | false, pre_clipping: counts,
                        shaping: list of integer FIR taps (empty = delta), shaping_centre:
                        integer sample of the shape centre, prescale: {multiplier, divisor},
                        presummation_limit: null | integer, presummation_shift: integer,
                        zero_clipping: "none" | "after_shaping" | "after_presummation"}
    sector_output       null | {minimum_time: ns, minimum_signal_sum: mV ns} (majority only)
conditions
  night_sky
    airmass_scaling     null | {airglow_fraction: 0..1, extinction_coefficient}
                        Zenith auto-scale of the NSB. For a telescope at zenith z,
                        X = (1 - 0.96 sin^2 z)^(-1/2) and the NSB scale is
                        ((1 - a) + a X) exp(-e (X - 1)) with a = airglow_fraction and
                        e = extinction_coefficient. Applied when the camera is compiled with the
                        zenith (`zenith`, `--zenith-deg`); not combined with an explicit NSB scale.
optics              optional; absent = not given. The EventIO camera settings need a focal length:
                    from here, or from the caller (`--focal-length`), which must then agree.
  focal_length            m, nominal focal length
  effective_focal_length  m, effective focal length, 0 = unknown. Otherwise within
                          [0.9, 1.25] x focal_length; the exporter writes 0 for a value outside
                          that range.
run                 settings of the simulation without a model counterpart
  analog_step       ns, step of the oversampled analog signal
  trace_start       ns, start of the simulated signal relative to the event time origin t0 (exporter
                    value 0). t0 = median photoelectron time - fadc_delay per event
                    (architecture.md, timing conventions); the FADC grid starts at t0 + trace_start.
  trace_length      ns; trace_length x sampling_rate must be a whole number of FADC bins
  trigger_path_offset
                    optional ns, default 0: start of the trigger-path window relative to
                    trace_start; the window is trigger_length long. A negative value starts the
                    discriminator window before the readout window; the exporter writes
                    -disc_start / sampling_rate (disc_start in FADC bins). Analog and majority
                    trigger times are reported in the discriminator frame (trace time -
                    trigger_path_offset); the readout is anchored to them. See
                    docs/camera/architecture.md, timing conventions. Not allowed for digital sums.
  trigger_length    optional ns, default 0 = trace_length: length of the trigger-path window (the
                    exporter writes disc_bins / sampling_rate). It may be shorter or longer than
                    trace_length; discriminator signals beyond it are not simulated, and the
                    background covers the union of the trace and the trigger window. Not allowed
                    for digital sums (evaluated on the FADC trace).
  min_photons       optional, default 0 = off: telescope skip cut on the photons of the event
                    (before detection, see "Telescope skip cut")
  min_photoelectrons  optional integer, default 0 = off: telescope skip cut on the primary
                    photoelectrons (after detection, before the electronics)
  store_photoelectrons  optional integer, default -1 = off: keep the primary photoelectron list
                    (pixel, time) of a telescope event with at least max(min_photoelectrons,
                    store_photoelectrons) photoelectrons for the EventIO output (see eventio.md);
                    values below -1 are rejected
provenance
  model_version     string
  telescope         string
  parameters        {path: parameter version} for the model parameters read, or {source, ref,
                    value} for values taken from defaults or constants
  ignored           optional list of {name, value}: active simulation-model settings that the
                    schema cannot represent and that the exporter dropped on explicit request
  applied_upstream  optional list of {name, applied_by, value}: factors of camera-frame photons
                    that an upstream module applies, not the camera. The exporter (simtools) writes
                    none; the constant camera transmission is entrance.transmission.
```

Curves are `{"x": [...], "y": [...]}` with strictly increasing `x`, linear between nodes and zero
outside the tabulated range. Tables are `{"u": [...], "v": [...], "values": [...]}`, bilinear
inside and zero outside.

Pixel ids in trigger groups refer to `camera.pixels.layout.id`; the core maps them to the pixel
columns. Gain channels and trigger members are named or listed explicitly; no list position carries
an identity other than the order of the gain channels (high gain first).

Derived values are computed once, by the Python builder (`obdeect.camera.bundle`): the trigger
`time_step`, the pixel
night-sky rate (`layout.nsb_rate`), the normals and heights of module-tilted pixels, the mirrored
frame of dual-mirror telescopes, the PMT voltage relation (`pmt`), the SPE normalisation
(`current_limit.spe_norm`), the digital-sum taps and centre, and the zenith scaling switch. The core
does not recompute them.

### Trigger semantics

- Discriminator (per pixel, per step): over threshold while the signal is at or above
  `threshold x threshold_scaling`, lowered by `hysteresis` only inside an episode. The discriminator
  fires when the episode lasts `time_over_threshold` and the integral of (signal - threshold)
  reaches `signal_integral_threshold`. Gate: `gate_length` steps from the firing step (strict: a new
  gate starts only when none is open).
- Majority group, logic (`rise_time = fall_time = 0`): count of fired members with
  an open gate. Amplitude: sum of the outputs in percent (rise and fall ramps as above),
  n = (sum - offset) / 100. The group is over threshold while n (or the count) reaches the
  multiplicity; it fires at the first step that is over threshold for `sector_output.minimum_time` with an
  integral excess of at least `minimum_signal_sum / output_amplitude` pixel steps, and whose required
  members are all at full output.
- Majority pre-summation (`presum_from`, `head[a,b]` lists): the analog signal rows of the listed
  pixels are added to the discriminator input of their head pixel, before the discriminator. The
  listed pixels have no discriminator of their own and do not fire. The head is the group member.
  A source feeds one head for the whole camera; the validation rejects a source listed for two
  heads, a head that is a source, a source that is a member, and a pixel listed as its own source.
  Trigger masks: a masked head does not fire, a masked source contributes nothing, a
  trigger-disabled source still contributes (sums do not check the flag).
- Analog sum: shaping (`analog_sum.offset`; no shaping), then clipping per pixel, then the group sum,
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

1. `z = counts - (digital_sum.pedestal_subtraction ? (int) pedestal_p : 0)`; `pedestal_p` is the gain-0 pedestal of
   pixel p, truncated. It is the calibrated per-pixel pedestal, `pedestal` + the realized
   `pixels.pedestal_offset[0][p]` and the realized calibration estimate error, plus the mean NSB baseline of the pixel,
   `amplitude x signal_mean x gain_scale x nsb_rate x integral(pulse shape)` (signal_mean: the mean
   of `amplitude_pdf`, the signal spectrum, also when `amplitude_pdf_nsb` is set), when the FADC is DC coupled
   (`signal_chain.coupling` false) and the NSB is in the signal. With AC coupling the baseline is removed
   from the samples instead, so the pedestal is the plain one. The event-level pedestal offset
   (`pedestal_event_sigma`) is not subtracted here.
2. `z = min(z, digital_sum.pre_clipping)` if `digital_sum.pre_clipping > 0`.
3. Shaping: `s[j] = sum_i shape[i] z[clamp(j - i + ks)]`, `ks = digital_sum.shaping_centre +
   (int)(digital_sum.offset x sampling_rate)`. Indices are clamped to the trace (the first and last sample
   are extended as constants). An empty shape is the delta `{1}`, which still applies `ks`.
4. `digital_sum.input_threshold > 0`: `s < ignore_below` gives 0; otherwise `digital_sum.zero_clipping > 0`: `s < 0`
   gives 0.
5. Prescale, if the entries differ: `s = (s x num) / den` in integer arithmetic, truncated toward zero.
6. `digital_sum.clipping > 0`: `s = min(s, clipping)`.

Per group, the members are the pixels of the group. With pre-summation (`presum_from`),
member j is the patch `s[head] + sum s[presum_from]`. If the presum path is active
(`digital_sum.presummation_shift > 0`, `digital_sum.presummation_limit > 0` or `digital_sum.zero_clipping < 0`), the patch is limited to
`[0, presum_max]` (`presum_max` 0 means 2^24 - 1) and shifted right by `digital_sum.presummation_shift`. Without
pre-summation each pixel is shifted by `digital_sum.presummation_shift`. The group sum is strictly compared with
the threshold, `sum > threshold`, and fires at the first sample where that holds. The group time is
the sample time `t0 + k / sampling_rate` plus `delay`, the delay compensation of the trigger with
the sign reversed (`delay = -delay_compensation`).

A digital sum runs on FADC samples: `time_step` must equal `1 / sampling_rate` (checked by
`CompiledCamera`), and the counts must be integers. `digital_sum.shaping` holds the integer taps inline in
the model (non-integer values are rejected); the model has no renormalisation option. A shaping kernel whose centre of gravity is undefined (for example [1, 1, -1, -1]) takes
`digital_sum.shaping_centre` 0.

AC coupling of the trigger path (`camera.trigger.pixel.signal.coupling`) subtracts the mean background
baseline from the trigger-path signal in the telescope task, before every trigger kind. The
baseline is `amplitude x signal_mean x gain_scale x nsb_rate x integral(trigger pulse)`, with
`signal_mean` the mean of `amplitude_pdf` (the signal spectrum), the same convention as the FADC and
digital-sum baselines. The baseline is event-independent and unsaturated, so a saturated pixel
(`sipm.cell_count`) gives a negative residual (sat - 1) x baseline in the trigger path. Not
implemented: a shaping file with a centre of gravity (the exporter must pass `digital_sum.shaping_centre` and
`analog_sum.offset`), and pixel trigger times. The analog and majority paths do not use the digital-sum fields.

### Detection filter

The camera window is described once (`telescope.camera.window.model`). With the `filter`
branch, the filter is the window's transmission table (`telescope.camera.window.filter.transmission`),
a 2-D function `q(lambda, theta)` of wavelength and incidence angle. With the `traced` branch the
window transmission is traced by the optical model, so the camera writes no `filter`; a filter
table next to a traced window is rejected, and so is a traced window next to a filter selection.
The filter is split into two factors:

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
filter table. The light guide, the pixel factor `relative_qe` and the angle-dependent filter factor
are not included. The weight is written for every photon of the telescope, including photons that
are not detected (gaps, disabled pixels, photons from behind a pixel) and photons of skipped
events.

Wavelength binning: QE and cover are evaluated at the photon wavelength, not on a wavelength grid.
A model with tabulated bins (for example 1 nm bins evaluated at the bin edge or centre) differs for a
monochromatic line by the change of the cover over the bin offset: about half a per cent for a
filter slope of 1 % per nm and an offset of 0.5 nm. Broadband spectra average out the difference.

Angle reference: `window.filter.angle` selects the angle in `q`. `pixel_normal` (default) uses the angle
between the photon and the pixel normal. `camera_axis` uses `atan2(sqrt(cx^2 + cy^2), |cz|)` of
the photon direction in the C frame, the angle from the camera axis for either sign of cz (for
`cz > 0` it equals `ti`). Light guides keep the pixel-normal angle. A photon behind the pixel
surface (`d . n <= 0`) is still counted as back-side
(`weight_back`) in both cases.

Outside its range the filter table takes its edge values; other curves are zero outside their range.

## Channel variations

The variation sigmas sit next to the values they vary (see the layout). They hold the pixel-to-pixel and
event-to-event spread of the electronics.
The run-level settings are drawn once per run and telescope by
`realize_run` (`realize.hpp`), which fills the per-pixel columns (`relative_qe`, `relative_gain`,
`nsb_rate`, `time_offset`, `Pixels::pedestal_offset`, `Pixels::pedestal_calibration_offset`,
`Pixels::sensitivity`) and the realized discriminator arrays of `trigger`. Its output has zero
run-level sigmas, so realizing it again changes nothing. The event-level settings
(`timing.event_sigma`, `pedestal_event_sigma`) stay in the model and are drawn for each event by
the telescope task.

Each draw is Gaussian with mean 1 (relative) or 0 (offsets). Relative QE, gain, voltage and
sensitivity factors are truncated to positive values by rejection (the draws are repeated until
positive); the pedestal and threshold offsets are not truncated. The gain is divided by the QE
factor when flatfielded and by the sensitivity factor in both cases, so the digitized amplitude per
photoelectron is `gain / QE` (sensitivity cancels separately for each FADC channel), while the trigger
amplitude keeps the gain-0 `1 / sensitivity` factor. Readout noise retains each channel’s sensitivity. The voltage follows the gain ratio through the gain index and
sets the transit time `(transit_time - transit_time_first_dynode) (1/sqrt(v) - 1)`. The NSB rate
follows the pixel QE scale (`pixel_nsb_rate`); the QE draw is applied through `relative_qe` only.

Event-level: the transit time is drawn once per pixel and applies to its primary photoelectrons.
The pedestal offset is common to all pixels of an event and is applied to the digitized samples.

`pedestal_calibration_sigma` sets the Gaussian error of the initial pedestal estimate per gain
and pixel, in ADC counts per sample. It is drawn once per run and telescope independently of
the physical pedestal variation. It affects digital-sum pedestal subtraction, not raw samples.
Calibration updates and interleaved-ADC-specific estimates are not modeled.

AC coupling: with `signal_chain.coupling`, the expected NSB baseline per sample, `amplitude x signal_mean x
gain x rate x integral(pulse shape)`, is subtracted before digitization. The same holds for the trigger
input with `pixel_signal.coupling`. With an NSB spectrum the subtracted mean is the signal mean, so AC-coupled
samples keep (NSB mean - signal mean) x amplitude x gain x rate x integral. The decoupled default
keeps the NSB baseline in the signal. The default is decoupled.

Shared sensitivity: with `sensitivity_shared_between_gains`, every gain uses the draw of gain 0 of
its pixel. `realize_run` draws the same value for both gains.

Transit-time error and compensation: the delay of a pixel is the voltage term, plus a Gaussian
error with sigma `timing.measurement_error`. With `transit_time_compensation.step` = s > 0, the electronics
remove the delay rounded to whole steps: the delay is offset by a Gaussian with sigma
`transit_time_compensation.error` before rounding, and the residual `delay - s floor(delay / s + 1/2)`
remains. The residual is added to `pixels.time_offset`. The draws are run-level (`realize_run`,
Philox parameters 6 and 7). A uniform error within one FADC bin (a special value of the transit-time
error) is rejected. A calibration-time error does not change the signal and is not represented.

Discriminator output amplitude: per pixel, the output is `round(100 + sigma N(0, 1))` percent of
nominal, with sigma `output_amplitude_sigma_percent` (not truncated). `realize_run` stores
`output_amplitude x percent / 100` in `trigger.pixel_output_amplitude` (mV). Only majority triggers
use it; analog sums and digital sums do not use the discriminator output.

Pixel current limit (`camera.trigger.pixel.current_limit`): the DC current of a pixel is
`rate x 1e9 x gain_scale x pm_gain x elementary_charge x 1e6 x spe_norm` in uA, with the realized
effective NSB rate (nsb_rate x collection efficiency x realized relative_qe) and the realized gain.
`realize_run` sets `trigger.pixel_trigger_disabled = 1` for pixels at or above `current_limit.limit` and for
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

Trigger-path window: `trigger_path_offset` moves the start of the trigger grid and `trigger_length` sets its length
(default: the trace length). The background is generated over both the trace and the trigger window. A PE's discriminator pulse starts at the
FADC bin that holds it, so a pulse that lies before `trace_start` can trigger when the trigger-path
window starts earlier than the readout window.

Not represented: the signal-integral-threshold variation, the high-gain/low-gain ratio variation, the
uniform transit-time error and more than one FADC per channel. The exporter must still fail on an
active setting it cannot represent.

## Building the model from a resolved bundle

`obdeect camera build-model --bundle DIR --site-bundle DIR --analog-step NS --trace-start NS
--output model.json` builds the model directly from the resolved bundle of a telescope and the
resolved bundle of its site (`obdeect.camera.bundle.camera_model_from_bundle`). The bundle format
is the resolved-bundle format read by `obdeect.stream.model_bundle`. The table maps the canonical
paths to the model fields; the model field has the canonical name of the path's last element.
Table units come from the ECSV headers and are converted explicitly.

| Canonical path (bundle) | Model field |
| --- | --- |
| `telescope.camera.pixel.layout` (table: `pixel_id`, `type_id`, `module`, `x`, `y`, `z_offset`) | `camera.pixels.layout` `id`, `module`, `x`, `y`, `z` (cm to m) |
| `telescope.camera.pixel.enabled` (table keyed by `pixel_id`) | `camera.pixels.layout` `enabled` |
| `telescope.camera.photodetector.relative_detection_efficiency` (table keyed by `pixel_id`) | `camera.pixels.layout` `relative_qe` |
| `telescope.camera.photodetector.relative_gain` (table keyed by `pixel_id`) | `camera.pixels.layout` `relative_gain` |
| `telescope.camera.pixel.layout` (`normal_x`, `normal_y`) | `camera.pixels.layout` `nx`, `ny`, `nz` (derived) |
| `telescope.camera.rotation` | `camera.pixels.rotation` (with the base rotation of the pixel shape) |
| `telescope.camera.pixel.type` (`light_guide_shape`, `light_guide_diameter`) | `camera.pixels.shape`, `size` |
| `telescope.camera.number_of_pixels` | checked against the layout rows |
| `telescope.optics.design` (`dual_mirror`) | mirrored pixel frame (`y`, `z`, `nx` negated; `rotation` sign) |
| `telescope.camera.focal_surface` (`shape`, `pixel_orientation`) | `camera.pixels.layout` `z`, `nx`, `ny` (per module, see the placement rule below) |
| `telescope.optics.focal_length` | `optics.focal_length` |
| `telescope.derived.effective_focal_length.mean` | `optics.effective_focal_length` |
| `telescope.camera.nsb.pixel_rate` (table keyed by `pixel_id`) | `camera.pixels.layout.nsb_rate` (times degradation, enabled, off-axis factor, `environment.nsb.scaling`) |
| `telescope.camera.nsb.off_axis_response` | `camera.pixels.layout.nsb_rate` (radial falloff) |
| `telescope.optics.primary.degradation`, `telescope.optics.secondary.degradation`, `telescope.camera.window.degradation` | `camera.pixels.layout.nsb_rate` (factors) |
| `environment.nsb.scaling` | `camera.pixels.layout.nsb_rate` (factor) |
| `environment.nsb.airmass_scaling` | `conditions.night_sky.airmass_scaling` (null when the NSB scaling is not 1 or the switch is off; the switch off writes airglow_fraction 0) |
| `telescope.camera.window.global_transmission` | `camera.entrance.transmission` |
| `telescope.camera.window.model` (`selected`: `filter` or `traced`) | `camera.entrance.window` |
| `telescope.camera.window.filter.transmission` (table, optional `incidence_angle`; `filter` branch) | `camera.entrance.window.filter` (`u`, `v`, `values`, `angle`) |
| `telescope.camera.photodetector.detection_efficiency` (table) | `camera.photodetector.detection_efficiency` (`x`, `y`, `relative_sigma`) |
| `telescope.camera.pixel.light_guide_efficiency` (table: `incidence_angle`, `efficiency`) | `camera.pixels.light_guide` |
| `telescope.camera.photodetector.pmt.collection_efficiency` | `camera.photodetector.collection_efficiency` (1 when absent) |
| `telescope.camera.photodetector.sipm.cell_count` | `camera.photodetector.sipm.cell_count` (type `sipm`) |
| `telescope.camera.photodetector.single_photoelectron_response` (table) | `camera.photodetector.single_pe_response` (`amplitude_pdf`, `amplitude_pdf_nsb`), `camera.trigger.pixel.current_limit.spe_norm` |
| `telescope.camera.photodetector.transit_time_variation` (`pixel_offset` as `measurement_error`, `photoelectron_jitter`, `event_jitter`) | `camera.photodetector.timing` (`photon_jitter`, `measurement_error`, `event_sigma`) |
| `telescope.camera.signal_chain.sampling_rate` | `camera.digitiser.sampling_rate` |
| `telescope.camera.readout.window` | `camera.readout.window` (`bins`, `offset`) |
| `telescope.camera.readout.simulated_samples` | `run.trace_length` (samples / sampling rate) |
| `telescope.camera.trigger.simulation_window` (`samples`, `start`) | `run.trigger_path_offset` (start; not for digital sum); `run.trigger_length` (samples / sampling rate; only if different from `simulated_samples`; not for digital sum) |
| `telescope.camera.photodetector.photon_delay` | `camera.signal_chain.photon_delay` |
| `telescope.camera.signal_chain.gain_channels` | `camera.signal_chain.gain_channels` (`name`, high gain first) |
| `telescope.camera.signal_chain.pulse_shape` (table, single-p.e. rows per gain) | `camera.signal_chain.gain_channels[].pulse_shape` (peak 1), `intensity_templates` |
| `telescope.camera.signal_chain.single_photoelectron_amplitude`, `saturation`, `noise` (per channel) | `gain_channels[].amplitude`, `saturation`, `noise` |
| `telescope.camera.signal_chain.pedestal` (`nominal` per channel) | `gain_channels[].pedestal` |
| `telescope.camera.signal_chain.ac_coupled` | `camera.signal_chain.coupling` |
| `telescope.camera.trigger.pixel.signal.ac_coupled` | `camera.trigger.pixel.signal.coupling` (null for digital sum) |
| `telescope.camera.trigger.pixel.maximum_current`, `telescope.camera.photodetector.gain` | `camera.trigger.pixel.current_limit.limit`, `camera.photodetector.gain.value` (1 for SiPM) |
| `telescope.camera.trigger.logic` (`type`), `telescope.camera.trigger.group.definition`, `telescope.camera.trigger.group.members` | `camera.trigger.algorithm`, `camera.trigger.group.definition` (`id`, `pixels`, `required`, `multiplicity`, `presum_from`) |
| `telescope.camera.trigger.pixel.signal.amplitude`, `pulse_shape` | `camera.trigger.pixel.signal.amplitude`, `pulse_shape` (analog and majority) |
| `telescope.camera.trigger.logic` (`threshold`, `clipping`, `shaping_offset`; analog sum) | `camera.trigger.analog_sum` `threshold`, `clipping`, `offset` |
| `telescope.camera.trigger.logic` (majority fields) | `camera.trigger.majority` (same field names; `gate_length` and `gate_strict` from `gate_length`) |
| `telescope.camera.trigger.logic` (digital sum fields) | `camera.trigger.digital_sum` (`shaping` taps and `shaping_centre` derived from the shaping table; `presummation_limit` null when none) |
| `telescope.camera.trigger.logic` `delay_compensation` | `camera.trigger.delay_compensation` (the value of the trigger kind) |
| `telescope.camera.trigger.logic` (`minimum_time`, `minimum_signal_sum`) | `camera.trigger.sector_output` (majority only) |
| `telescope.camera.photodetector.pmt.transit_time_voltage_response`, `pmt.gain_voltage_index` | `camera.photodetector.pmt` (`transit_time`, `transit_time_first_dynode`, `first_dynode_fraction`, `gain_index`; null without a PMT) |
| `telescope.camera.photodetector.pmt.transit_time_voltage_response` `voltage_variation` | `camera.photodetector.pmt.relative_sigma` |
| `telescope.camera.photodetector.gain.variations`, `detection_efficiency.variations` | `camera.photodetector.gain.relative_sigma`, `detection_efficiency.relative_sigma` |
| `telescope.camera.signal_chain.sensitivity` (variations, channels) | `gain_channels[].sensitivity_relative_sigma`, `camera.signal_chain.sensitivity_shared_between_gains` |
| `telescope.camera.signal_chain.pedestal` (variations) | `gain_channels[].pedestal_sigma`, `pedestal_event_sigma` |
| `telescope.camera.photodetector.flat_fielding` | `camera.photodetector.equalisation.flatfielding` |
| `telescope.camera.photodetector.transit_time_compensation` (`step`, `uncertainty`) | `camera.signal_chain.transit_time_compensation` (`step`, `error`) |
| `telescope.camera.trigger.logic` variations (majority fields) | `majority.threshold_sigma`, `gate_length_sigma`, `time_over_threshold_sigma`, `output_amplitude_sigma_percent` (percent) |

Rules of the mapping:

- Canonical values with no model counterpart are either zero (majority-only variations for the
  analog and digital sums) or the neutral value of the model (no collection efficiency for SiPMs).
  Analog-sum gate and hysteresis are zero: the analog sum does not use the pixel discriminator.
- `software.telescope_simulation.photon_threshold`, `photoelectron_threshold` and `store_photoelectrons`
  are sim_telarray settings that the camera applies too, so that it skips and stores the telescope
  events that sim_telarray skips and stores: they become `run.min_photons`,
  `run.min_photoelectrons` and `run.store_photoelectrons`. A negative or absent minimum is off (0);
  a negative or absent `store_photoelectrons` is off and not written.
- Module placement on a curved focal surface follows sim_telarray module-parallel pixels
  (`camera_setup_inclined_pixels`, `sim_imaging.c`). The height of a module is the unweighted mean,
  over its pixels, of the surface height at each pixel radius, plus the layout offset
  (`sim_imaging.c:7206`, `:7225-7226`). Heights are relative to the surface vertex, the reference of
  the photon hit z as well: sim_telarray removes p0 from the surface and keeps it as `camera_offset
  = p0 R` (`sim_config.c:4508-4510`), so pixel z is the polynomial without p0 (`sim_imaging.c:7229`,
  `:7345`) and the camera plane is z = 0 (`sim_imaging.c:5955`). The stream C frame measures z from
  the focal vertex too (`stream_trace.hpp:194-200`, vertex from `telescope.camera.focal_surface`
  `p0`). The surface is z = R sum_i p_i (r / R)^(2 i) with p0 excluded from the heights. For
  `module_focal_surface_normal` (sim_telarray pixels_parallel 2), the module normal is (-s x / r, -s
  y / r) at the module centre of gravity, with s = dz/dr (`sim_imaging.c:7262-7266`). For
  `module_optical_axis` (pixels_parallel 3: one plane per module looking along the optical axis),
  the normal is (0, 0, 1), and the layout must have no manual normals
  (`sim_imaging.c:7236`, `:7242`; `sim_config.c:4570-4575`). All focal surfaces require zero per-pixel
  `rotation_deg` because the model stores one rotation for the camera. For dual-mirror telescopes the pixel layout
  is mirrored: y, z and the x component of the normal are negated, and the pixel rotation sign is
  flipped (`_pixels_section` in `src/camera/python/obdeect/camera/bundle.py`).
- Intensity-dependent response templates (8.0.0 LST `signal_chain.pulse_shape`, rows with
  `template_kind` = `intensity_dependent`) become `gain_channels[].intensity_templates`, one per
  intensity and gain, ascending. They follow sim_telarray `apply_nonlinear_pulse` (`sim_signal.c`,
  from the `origin/feature/update-defaults`, lines 139-236 read, 237-321 reference, 352-435 apply; the
  checked-out sim_telarray branch does not contain them): the effective intensity of a pixel is the
  peak of its signal photoelectron amplitudes convolved with the single-p.e. pulse smeared by the
  transit-time jitter, in units of the nominal peak. At or below the lowest template intensity the
  linear path is used. Above it, each signal photoelectron contributes its amplitude / intensity
  times the template pair bracketing the intensity (linear weight in intensity; the last template is
  held above its range), at its arrival time before the per-pulse jitter. Night-sky photoelectrons
  and the trigger path stay linear, as in sim_telarray. Differences: the per-photoelectron sum
  replaces sim_telarray's binning of arrival times on the oversampled grid (both place the template
  at the arrival time).
- The sensitivity is shared between two gains when both channels have identical records.
- A non-zero value of a feature the model cannot represent is an error, named by its canonical
  path (`--ignore PATH` drops it on purpose, and the provenance lists it). Unsupported features:
  long window and long event threshold enabled, pixel time step, gain correlation, timing
  calibration error, uniform transit-time error (`-1`), NSB gain drop, sum saturation limits,
  degradation maps, sky maps, low-gain sensitivity differing from the high gain, pre-summed pixels
  of an analog sum, analog-sum shaping, digital-sum shaping normalisation and the digital-sum
  trigger window offset, and majority signal-integral-threshold variations.
- The zenith night-sky scaling is site data: `site_bundle_dir` is required.

(defaults)=
## Defaults

The native loader (`cpp/bindings/core.cpp`) applies these values when the key is absent; the
Python check writes nothing into the model. "Active" means the default changes the result;
"inactive" means it has no effect; "identity" means the default leaves the value unchanged.

| Key | Default | Status |
| --- | --- | --- |
| `camera.entrance.transmission` | 1 | identity |
| `camera.entrance.window` | null | no camera window (no filter) |
| `camera.photodetector.sipm.cell_count` | 0 | inactive (no cell saturation) |
| `camera.photodetector.single_pe_response.amplitude_pdf_nsb` | absent | NSB uses `amplitude_pdf` (active: NSB draws from the signal spectrum) |
| `camera.photodetector.*.relative_sigma`, `*_sigma` (any sigma) | 0 | inactive (no variation) |
| `camera.photodetector.pmt` | null | no transit time and no voltage relation (inactive) |
| `camera.photodetector.timing.measurement_error` | 0 ns | inactive |
| `camera.signal_chain.coupling` | false | inactive (NSB baseline stays in the samples) |
| `camera.signal_chain.photon_delay` | 0 ns | inactive (adds nothing to `fadc_delay`) |
| `camera.signal_chain.sensitivity_shared_between_gains` | false | inactive |
| `camera.signal_chain.transit_time_compensation.step` | 0 ns | inactive (no compensation) |
| `camera.signal_chain.gain_channels[].intensity_templates` | absent | linear response |
| `camera.trigger.pixel.current_limit` | null | inactive (no current limit) |
| `camera.trigger.pixel.signal.coupling` | false | inactive |
| `camera.trigger.majority.threshold_scaling` | 1 | identity |
| `camera.trigger.majority.time_over_threshold` | 0 ns | inactive |
| `camera.trigger.majority.gate_strict` | false | inactive (non-strict gate) |
| `camera.trigger.majority.signal_integral_threshold` | 0 mV ns | inactive |
| `camera.trigger.majority.output_amplitude` | 0 mV | inactive (no amplitude mode) |
| `camera.trigger.majority.rise_time`, `fall_time` | 0 ns, 0 ns | active: binary logic |
| `camera.trigger.majority.multiplicity_offset` | -0.5 | active in amplitude mode: the output sum is rounded to the nearest pixel |
| `camera.trigger.sector_output` | null | inactive (minimum time and integral 0) |
| `camera.trigger.analog_sum.offset` | 0 ns | inactive |
| `camera.trigger.digital_sum.pedestal_subtraction` | true | active: the gain-0 pedestal is subtracted |
| `camera.trigger.digital_sum.pre_clipping` | 0 | inactive |
| `camera.trigger.digital_sum.shaping` | [] | inactive as delta (the shape centre still applies) |
| `camera.trigger.digital_sum.shaping_centre` | 0 | inactive |
| `camera.trigger.digital_sum.offset` | 0 ns | inactive |
| `camera.trigger.digital_sum.input_threshold` | 0 | inactive |
| `camera.trigger.digital_sum.zero_clipping` | "none" | inactive |
| `camera.trigger.digital_sum.prescale` | {multiplier: 1, divisor: 1} | identity |
| `camera.trigger.digital_sum.presummation_shift` | 0 | inactive |
| `camera.trigger.digital_sum.presummation_limit` | null | inactive (no upper limit) |
| `camera.trigger.group.definition[].presum_from` | absent | inactive (no pre-summation) |
| `conditions.night_sky.airmass_scaling` | null | inactive (no zenith scaling) |
| `optics` | absent | the caller gives the focal length |
| `camera.pixels.frame` | "sim_telarray" | identity (the orientation of models without the key) |
| `camera.pixels.mirror_class` | absent | inactive (required with frame "T" only) |
| `run.trigger_path_offset` | 0 ns | inactive |
| `run.trigger_length` | absent | `run.trace_length` |
| `run.min_photons` | 0 | inactive (no telescope skip cut) |
| `run.min_photoelectrons` | 0 | inactive (no telescope skip cut) |
| `run.store_photoelectrons` | -1 | inactive (no photoelectron list in the EventIO output) |
| `provenance.ignored`, `provenance.applied_upstream` | absent | empty list (no entries) |

## Limits

This version represents one trigger kind per camera, FADC values point-sampled at the bin end with
1/40-sample phase quantisation (see docs/camera/architecture.md) and an effective
single-photoelectron spectrum. An exporter fails on any active simulation-model setting that
the schema cannot represent, instead of dropping it, unless the caller names that setting
explicitly; it is then listed in `provenance.ignored`, and a model with ignored settings cannot
claim parity for them. A wavelength-only window or filter table is written as an
angle-independent `filter` table. A 2-D camera filter is written as the
full table with `window.filter.angle: "camera_axis"`, and the QE without the cover factor (see
"Detection filter").
