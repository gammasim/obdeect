# Configuration reference

## Camera model

The camera model describes one telescope camera as JSON (schema `obdeect.camera.model`, version
`0.1.0`; readers reject any other version). [simtools](../simtools/index.md) writes it.
Every field is required unless marked optional.
`obdeect camera check camera.json` validates a model.

| Quantity | Unit |
|---|---|
| Length | m |
| Wavelength | nm |
| Time | ns |
| Sampling rate, NSB rate | GHz (NSB: photoelectrons per ns) |
| Angle | rad |
| Threshold | mV (analog), ADC counts (digital) |

- Curves have strictly increasing `x` and the corresponding `y`.
- Tables have axes `u` and `v` and a `values` grid, interpolated bilinearly.
- Trigger groups refer to pixel **indices** in model order, not to pixel IDs.

### Geometry and pixels

```text
schema            "obdeect.camera.model"
schema_version    "0.1.0"
name              string
pixel_shape       "hexagon" | "square" | "circle"
pixel_size        m
pixel_rotation    rad
pixel_frame       optional: "sim_telarray" (absent) | "T" (pixel frame table above)
mirror_class      optional: 1 | 2, required with pixel_frame "T" and not given otherwise
pixels            columns, one value per pixel:
  x y z           m, pixel centre
  nx ny nz        unit normal
  id module       integers, preserved identifiers and order
  enabled         0 | 1
  qe_scale        relative QE/PDE
  gain_scale      relative gain
  nsb_rate        GHz, NSB p.e. rate of the pixel before collection efficiency and qe_scale.
                  Effective rate: nsb_rate x detection.collection_efficiency x qe_scale
                  (`pixel_nsb_rate`). realize_run draws qe_scale and keeps nsb_rate, so the
                  relative QE is applied once.
  time_offset     ns, for example the transit time
```

| `pixel_shape` | `pixel_size` | Orientation at zero rotation |
|---|---|---|
| Hexagon | Flat-to-flat width | Two vertices on the x axis |
| Square | Side length | Sides parallel to the axes |
| Circle | Diameter | Rotation independent |

`pixel_rotation` turns the pixel aperture counterclockwise.

(pixel-frame)=
### Pixel frame and mirror class

`pixel_frame` sets the orientation of the pixel table; the input photons are always in the camera
frame.

| `pixel_frame` | `mirror_class` | Incoming light |
|---|---|---|
| Absent, null or `"sim_telarray"` | Must be absent | `cz` > 0 |
| `"T"` | 1, single mirror | `cz` > 0, pixel `nz` > 0 |
| `"T"` | 2, dual mirror | `cz` < 0, pixel `nz` < 0 |

### Photon detection

```text
detection
  quantum_efficiency    curve {x: nm, y: 1}
  filter                optional table {u: rad (incidence), v: nm, values: row-major}; the full
                        transmission (filter_angle table below)
  filter_angle          optional, default "pixel_normal": angle at which the filter is evaluated,
                        "pixel_normal" (angle to the pixel normal) or "camera_axis" (angle to the
                        camera axis, for a camera filter). Needs a filter table.
  light_guide           optional curve {x: rad (incidence), y: 1}
  collection_efficiency 0..1
  camera_transmission   optional, (0, 1], default 1: constant camera transmission. Applied when
                        the efficiency status of `camera_transmission` is pending or absent, not
                        when `applied` (by the ray tracing); never applied to the NSB rate.
                        State `envelope` is an error (efficiency status, "Camera transmission").
  pixel_cells           optional integer, default 0 = no saturation: SiPM cells per pixel. With
                        n primary p.e., all pulses of the pixel (signal and NSB) are scaled by
                        sat = exp(-(n - 1) / pixel_cells), the probability that a further p.e.
                        finds a free cell. The NSB baseline is unsaturated, so a saturated pixel
                        shows a residual (sat - 1) x baseline in AC-coupled traces and triggers.
```

| `filter_angle` | Angle used for the filter |
|---|---|
| `pixel_normal` (default) | Angle between the ray and the pixel normal |
| `camera_axis` | Angle to the optical axis, `atan2(sqrt(cx² + cy²), abs(cz))` |

QE and filter are separate: the filter must not be folded into the QE curve. Outside its table the
filter takes the edge values; QE is zero outside its tabulated range. Light guides always use the
angle to the pixel normal.

### Single-photoelectron response

```text
spe
  amplitude_pdf   single-p.e. amplitude spectrum, amplitude in units of its mean; signal p.e.
                  draw from it.
  amplitude_pdf_nsb  optional curve, same units and checks: amplitude spectrum of NSB p.e.
                  (absent: amplitude_pdf). The NSB baselines (AC coupling, digital-sum
                  pedestal) use the mean of amplitude_pdf (signal, prompt spectrum), so with AC
                  coupling the NSB leaves a residual (NSB mean - signal mean) in the signal.
                  Saturation: see pixel_cells.
  time_jitter     ns (Gaussian sigma)
```

### Electronics and background

```text
electronics
  sampling_rate   GHz
  n_samples       samples per readout, at most trace_length x sampling_rate
  readout_offset  ns, readout window start relative to the telescope trigger time
  analog_step     ns, step of the oversampled analog signal
  trace_start     ns, start of the simulated trace relative to the event time origin t0;
                  per event t0 = median p.e. time - fadc_delay ("Timing
                  conventions" in the physics model). The FADC grid starts at t0 + trace_start.
  trace_length    ns; trace_length x sampling_rate must be a whole number of FADC bins
  photon_delay    optional ns, default 0; part of fadc_delay:
                  the light arrives photon_delay later in the trace.
  saturation_grouping_window_ns  optional shared width in ns for older models
  gains           list, high gain first: {pulse_shape: curve (ns, peak 1), amplitude: counts
                  per mean photoelectron at the peak, pedestal: counts per sample, noise: counts,
                  max_signal: counts, saturation_grouping_window_ns: optional full width in ns,
                  response_templates: optional list of
                  {intensity: p.e., pulse_shape: curve}}
  fadc_ac_coupled optional boolean, default false: subtract the expected NSB baseline from the
                  FADC samples
  disc_ac_coupled optional boolean, default false: the same for the trigger input
  trigger_path_offset optional ns, default 0: start of the trigger-path window (length
                  trace_length) relative to trace_start. Negative: the discriminator window
                  starts before the readout window. Analog and majority
                  trigger times are in the discriminator frame (trace time -
                  trigger_path_offset), and the readout is anchored to them ("Timing
                  conventions" in the physics model). Not allowed for digital sums.
  nsb_autoscale_airmass optional [a, e], default [0, 0] = off: NSB scaling with zenith angle z.
                  Airmass X = (1 - 0.96 sin^2 z)^(-1/2), scale ((1 - a) + a X) exp(-e (X - 1)).
                  Applied with `--zenith-deg`; not combined with `--nsb-scale`.
  pixel_current   optional, absent = off: pixel DC-current limit
                  {limit_ua: uA, pm_gain: photomultiplier gain,
                  spe_norm: achieved / expected mean single-p.e. signal,
                  elementary_charge_c: C}. See "Pixel current limit" in the physics model.
```

### Intensity-dependent FADC response

Each gain can supply its own `response_templates`. Each entry describes the **complete**
response to a narrow flash, including transit-time jitter. The curve gives time in ns relative
to the photoelectron arrival and amplitude in units of the nominal single-photoelectron peak.
The time origin must match the linear pulse. Amplitudes retain their measured scale.

A gain needs at least two strictly increasing positive intensities. All templates of that gain
share a strictly increasing time grid with at least three samples and have a positive peak.
The first template should match the linear pulse at that intensity after transit-time smearing.
Cell saturation (`detection.pixel_cells` greater than zero) is incompatible with these templates.

The simtools exporter maps the `single_pe` and `intensity_dependent` rows of a unified
`fadc_pulse_shape` table to the reference pulse and templates of each gain.
The optional simulation model parameter `fadc_saturation_grouping_window` supplies
the full grouping window for each gain in `electronics.gains[].saturation_grouping_window_ns`.
Each width must be finite and positive. The shared `electronics.saturation_grouping_window_ns`
is supported for older models and cannot be combined with gain-specific settings.
A gain without templates stays linear. See [Electronics and readout](physics.md#electronics-and-readout)
for the intensity convention.

### Local trigger

```text
trigger
  kind            "analog_sum" | "majority" | "digital_sum"
  groups          list of {pixels: [index], required: [0|1], multiplicity, presum_from: optional
                  list per member of [index] (majority and digital sum pre-summation;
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
  min_photons     optional, default 0 = off: telescope skip cut before detection
                  (fiducial photon count or corrected weight sum, "Telescope skip cuts" in the physics model)
  min_photoelectrons  optional integer, default 0 = off: telescope skip cut on the primary
                  photoelectrons (after detection, before the electronics)
  store_photoelectrons  optional integer, default -1 = off: keep the primary photoelectron list
                  (pixel, time) of a telescope event with at least max(min_photoelectrons,
                  store_photoelectrons) photoelectrons for the EventIO output (see the output page)
```

### Optional trigger parameters

```text
trigger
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
```

### Digital sum parameters

```text
trigger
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
```

### Provenance and optics

```text
provenance
  model_version   string
  telescope       string
  parameters      {name: {instrument, version, unit, sha256}} for model parameters, or
                  {source, ref, value} for values taken from defaults or constants
  ignored         optional list of {name, value}: simulation-model settings not represented
                  in the camera model
  applied_upstream  optional list of {name, applied_by, value}: factors of camera-frame photons
                  that an upstream module applies, not the camera
optics            optional; absent = not given. The EventIO camera settings need a focal length:
                  from here, or from the caller (`--focal-length`), which must then agree.
  focal_length            m, nominal focal length
  effective_focal_length  m, effective focal length, 0 = unknown; otherwise within
                  [0.9, 1.25] x focal_length.
```

### Channel variations

```text
variations        optional; absent = no channel variation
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

### Defaults

Defaults of absent keys: active defaults affect the response, inactive defaults disable an effect,
identity defaults leave a value unchanged.

| Key | Default | Status |
| --- | --- | --- |
| `electronics.photon_delay` | 0 ns | inactive (adds nothing to `fadc_delay`) |
| `electronics.trigger_path_offset` | 0 ns | inactive |
| `electronics.saturation_grouping_window_ns` | absent | use gain-specific settings |
| `electronics.gains[].saturation_grouping_window_ns` | absent | shared width if supplied, otherwise one intensity per pixel and gain |
| `electronics.gains[].response_templates` | absent | fixed single-photoelectron pulse |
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

## Array configuration

`obdeect camera run --array-config ARRAY.json` (schema `obdeect.camera.array_trigger`, version
`0.1.0`; readers reject any other version). [simtools](../simtools/index.md) writes it.

| Key | Type | Content |
| --- | --- | --- |
| `schema`, `schema_version` | string | `obdeect.camera.array_trigger`, `0.1.0` |
| `name` | string, optional | Array layout name |
| `provenance` | object, optional | Free-form source information |
| `telescopes` | list, non-empty | Telescopes (below) |
| `groups` | list, non-empty | Coincidence groups (below) |
| `wavefront_speed` | m/ns, optional | Speed of the Cherenkov wavefront at the observation level (default c) |
| `pointing_zenith`, `pointing_azimuth` | rad, optional | Telescope pointing |

Telescope entries:

- `telescope`: unique integer ID; every telescope of the photon stream must be listed.
- `x`, `y`, `z`: position in m (x north, y west, z up).
- `delay`: ns, default 0, added to the trigger time. `name`: optional.

Group entries:

- `telescopes`: member IDs.
- `multiplicity`: 1 to the number of members.
- `window`: coincidence window in ns, > 0.
- `hard_stereo`: default false. `min_separation`: m, default 0.
