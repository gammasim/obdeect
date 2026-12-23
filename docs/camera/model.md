# Configuration reference

## Camera model

The camera model describes one telescope camera as JSON (schema `obdeect.camera.model`).
[simtools](../simtools/index.md) writes it from the resolved simulation-model parameters, or
`obdeect camera build-model` builds it from resolved bundles (below).
Every field is required unless marked optional; unknown keys are rejected.
`obdeect camera check camera.json` validates a model.

| Quantity | Unit |
|---|---|
| Length | m |
| Wavelength | nm |
| Time | ns |
| Sampling rate, NSB rate | GHz (NSB: photoelectrons per ns) |
| Angle | rad |
| Threshold | mV (analog), ADC counts (digital) |

- Curves are `{"x": [...], "y": [...]}` with strictly increasing `x`, linear between nodes.
- Tables have axes `u` and `v` and a `values` grid, interpolated bilinearly.
- Trigger groups refer to pixels by **id** (`camera.pixels.layout.id`); the core maps the ids to
  the pixel columns.

### Layout

The sections mirror the canonical simulation-model paths (`telescope.camera.pixel` is
`camera.pixels`, `telescope.camera.trigger` is `camera.trigger`, and so on), and field names are
the canonical field names. A field that varies carries its Gaussian sigma next to its value
(`threshold` and `threshold_sigma`). Absent optional keys take the [defaults](#defaults); `null`
marks an inactive optional object. Gain channels and trigger members are named or listed
explicitly; no list position carries an identity other than the order of the gain channels (high
gain first).

```text
schema                  "obdeect.camera.model"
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
                        collection efficiency (derived, see below). The effective rate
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
                        see the physics model); false: DC coupled (default false)
    photon_delay        optional ns, default 0: the light sits photon_delay later in the trace; it
                        is part of fadc_delay.
    sensitivity_shared_between_gains
                        optional true | false, default false: every gain uses the sensitivity draw
                        of gain 0 of its pixel (equal sigmas required)
    transit_time_compensation
                        {step: ns, error: ns}; step 0 = off. See the physics model.
    gain_channels       list, high gain first; one or two entries:
      name              "high_gain" | "low_gain"
      pulse_shape       curve (ns, peak 1)
      intensity_templates
                        optional list (the bundle mapping below)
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
                        a list of pixel ids (majority and digital sum pre-summation; not
                        allowed for analog sums)}
    delay_compensation  ns, delay compensation of the trigger (the core applies the sign)
    time_step           ns, step of the trigger evaluation: one discriminator sub-bin, (1 / sampling_rate) / 4
                        for analog and majority triggers, 1 / sampling_rate for digital sums
    current_limit       null | {limit: uA, spe_norm, elementary_charge_c}: DC current limit of a
                        pixel (see the physics model). The gain of the current is
                        photodetector.gain.value; spe_norm: achieved / expected mean single-p.e. signal;
                        elementary_charge_c: C, the exact SI value 1.602176634e-19. The core checks
                        only that it is finite and > 0, not its value.
    pixel_signal        null (digital sum) | {amplitude: mV per photoelectron, coupling: true |
                        false (AC-coupled discriminator input, see the physics model),
                        pulse_shape: curve (ns, peak 1)}. The discriminator pulse of the majority
                        and analog sum kinds.
    analog_sum          null | {threshold: mV, clipping: mV (after the shaping), offset: ns}
    majority            null | {threshold: mV, threshold_sigma: mV (the canonical sigma times
                        threshold_scaling, derived), threshold_scaling: 1,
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
                    value 0). t0 = median photoelectron time - fadc_delay per event ("Timing
                    conventions" in the physics model); the FADC grid starts at t0 + trace_start.
  trace_length      ns; trace_length x sampling_rate must be a whole number of FADC bins
  trigger_path_offset
                    optional ns, default 0: start of the trigger-path window relative to
                    trace_start; the window is trigger_length long. A negative value starts the
                    discriminator window before the readout window; the exporter writes
                    -disc_start / sampling_rate (disc_start in FADC bins). Analog and majority
                    trigger times are reported in the discriminator frame (trace time -
                    trigger_path_offset); the readout is anchored to them. See
                    "Timing conventions" in the physics model. Not allowed for digital sums.
  trigger_length    optional ns, default 0 = trace_length: length of the trigger-path window (the
                    exporter writes disc_bins / sampling_rate). It may be shorter or longer than
                    trace_length; discriminator signals beyond it are not simulated, and the
                    background covers the union of the trace and the trigger window. Not allowed
                    for digital sums (evaluated on the FADC trace).
  min_photons       optional, default 0 = off: telescope skip cut on the photons of the event
                    (before detection, "Telescope skip cuts" in the physics model)
  min_photoelectrons  optional integer, default 0 = off: telescope skip cut on the primary
                    photoelectrons (after detection, before the electronics)
  store_photoelectrons  optional integer, default -1 = off: keep the primary photoelectron list
                    (pixel, time) of a telescope event with at least max(min_photoelectrons,
                    store_photoelectrons) photoelectrons for the EventIO output (see the output page);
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

Derived values are computed once, by the Python builder (`obdeect.camera.bundle`): the trigger
`time_step`, the pixel
night-sky rate (`layout.nsb_rate`), the normals and heights of module-tilted pixels, the mirrored
frame of dual-mirror telescopes, the PMT voltage relation (`pmt`), the SPE normalisation
(`current_limit.spe_norm`), the digital-sum taps and centre, and the zenith scaling switch. The core
does not recompute them.

| `camera.pixels.shape` | `camera.pixels.size` | Orientation at zero rotation |
|---|---|---|
| Hexagon | Flat-to-flat width | Two vertices on the x axis |
| Square | Side length | Sides parallel to the axes |
| Circle | Diameter | Rotation independent |

`camera.pixels.rotation` turns the pixel aperture counterclockwise.

(pixel-frame)=
### Pixel frame and mirror class

`camera.pixels.frame` sets the orientation of the pixel table; the input photons are always in the
camera frame.

| `frame` | `mirror_class` | Incoming light |
|---|---|---|
| Absent, null or `"sim_telarray"` | Must be absent | `cz` > 0 |
| `"T"` | 1, single mirror | `cz` > 0, pixel `nz` > 0 |
| `"T"` | 2, dual mirror | `cz` < 0, pixel `nz` < 0 |

### Detection filter

| `window.filter.angle` | Angle used for the filter |
|---|---|
| `pixel_normal` | Angle between the ray and the pixel normal |
| `camera_axis` | Angle to the optical axis, `atan2(sqrt(cx² + cy²), abs(cz))` |

QE and filter are separate: the filter must not be folded into the detection-efficiency curve.
Outside its table the filter takes the edge values; the detection efficiency is zero outside its
tabulated range. Light guides always use the angle to the pixel normal. A `traced` window is part
of the optical model, so the camera applies no filter.

### Building the model from a resolved bundle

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
| `telescope.camera.pixel.geometry` (`light_guide_shape`, `light_guide_diameter`) | `camera.pixels.shape`, `size` |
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
| `telescope.camera.photodetector.single_photoelectron_response` (table) | `camera.photodetector.single_pe_response` (`amplitude_pdf`, `amplitude_pdf_nsb`), `camera.trigger.current_limit.spe_norm` |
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
| `telescope.camera.trigger.pixel.signal.ac_coupled` | `camera.trigger.pixel_signal.coupling` (null for digital sum) |
| `telescope.camera.trigger.pixel.maximum_current`, `telescope.camera.photodetector.gain` | `camera.trigger.current_limit.limit`, `camera.photodetector.gain.value` (1 for SiPM) |
| `telescope.camera.trigger.logic` (`type`), `telescope.camera.trigger.group.definition`, `telescope.camera.trigger.group.members` | `camera.trigger.algorithm`, `camera.trigger.groups` (`id`, `pixels`, `required`, `multiplicity`, `presum_from`) |
| `telescope.camera.trigger.pixel.signal.amplitude`, `pulse_shape` | `camera.trigger.pixel_signal.amplitude`, `pulse_shape` (analog and majority) |
| `telescope.camera.trigger.logic` (`threshold`, `clipping`, `shaping_offset`; analog sum) | `camera.trigger.analog_sum` `threshold`, `clipping`, `offset` |
| `telescope.camera.trigger.logic` (majority fields) | `camera.trigger.majority` (same field names; `gate_length` and `gate_strict` from `gate_length`) |
| `telescope.camera.trigger.logic` (digital sum fields) | `camera.trigger.digital_sum` (`shaping` taps and `shaping_centre` derived from the shaping table; `presummation_limit` null when none) |
| `telescope.camera.trigger.logic` `delay_compensation` | `camera.trigger.delay_compensation` (the value of the trigger kind) |
| `telescope.camera.trigger.logic` (`minimum_time`, `minimum_signal_sum`) | `camera.trigger.sector_output` (majority only) |
| `telescope.camera.photodetector.pmt.transit_time_voltage_response`, `pmt.gain_voltage_index` | `camera.photodetector.pmt` (`transit_time`, `transit_time_first_dynode`, `first_dynode_fraction`, `gain_index`; null without a PMT) |
| `telescope.camera.photodetector.pmt.transit_time_voltage_response` `voltage_variation` | `camera.photodetector.pmt.relative_sigma` |
| `telescope.camera.photodetector.gain.variations`, `detection_efficiency.variations` | `camera.photodetector.gain.relative_sigma`, `detection_efficiency.relative_sigma` |
| `telescope.camera.signal_chain.sensitivity` (variations; channels: equal values required) | `gain_channels[].sensitivity_relative_sigma`, `camera.signal_chain.sensitivity_shared_between_gains` |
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
- The sensitivity variation belongs to the pixel: with two gains, both use the same draw.
- A non-zero value of a feature the model cannot represent is an error, named by its canonical
  path (`--ignore PATH` drops it on purpose, and the provenance lists it). Unsupported features:
  long window and long event threshold enabled, pixel time step, gain correlation, timing
  calibration error, uniform transit-time error (`-1`), NSB gain drop, sum saturation limits,
  degradation maps, sky maps, low-gain sensitivity differing from the high gain, pre-summed pixels
  of an analog sum, analog-sum shaping, digital-sum shaping normalisation and the digital-sum
  trigger window offset, and majority signal-integral-threshold variations.
- The zenith night-sky scaling is site data: `site_bundle_dir` is required.

(defaults)=
### Defaults

The native loader (`cpp/include/obdeect/camera/model_source.hpp`) applies these values when the key is absent; the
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
| `camera.trigger.current_limit` | null | inactive (no current limit) |
| `camera.trigger.pixel_signal.coupling` | false | inactive |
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
| `camera.trigger.groups[].presum_from` | absent | inactive (no pre-summation) |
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

## Array configuration

`obdeect camera run --array-config ARRAY.json` (schema `obdeect.camera.array_trigger`).
[simtools](../simtools/index.md) writes it.

| Key | Type | Content |
| --- | --- | --- |
| `schema` | string | `obdeect.camera.array_trigger` |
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
