# Physics model

How the camera turns photons on the focal plane into photoelectrons, signals, triggers and
traces. Parameter names refer to the [camera model](model.md).

## Photon detection

Each photon bunch (size w, wavelength λ) arrives on the focal plane in the
[camera frame](../stream/format.md#camera-frame-convention).

1. **Pixel.** The ray is intersected with the plane of the nearest pixel. If the crossing lies
   outside that pixel, the search continues from the crossing (at most 16 steps). Photons that
   fall into the dead space between pixels, onto masked pixels or onto the back of a pixel are
   lost and counted separately.
2. **Detection probability.** In an active pixel, at incidence angle θ to the pixel normal:

   ```text
   p = QE(λ) × qe_scale × T_filter(θ, λ) × T_guide(θ) × ε_coll × T_cam
   ```

   with the relative QE of the pixel `qe_scale`, the camera filter (window) T_filter, the light
   guides T_guide, the collection efficiency ε_coll and the camera transmission T_cam.
3. **Efficiency status.** Factors applied upstream are not applied again: T_cam is 1 if the ray
   tracing applied it, and QE or filter already applied are rejected. For photons thinned
   upstream with an efficiency bound ε_max, QE and filter enter as ε/ε_max
   ([efficiency status](../stream/efficiency-status.md)). A stream without an efficiency status
   is rejected, since extinction and mirror reflectivity might be missing.
4. **Time.** The arrival time at the pixel is the photon time plus the flight time to the pixel
   plane plus the pixel time offset.

### Photoelectron statistics

A bunch gives on average w p signal photoelectrons (p.e.):

| Bunch | Sampling | Variance |
|---|---|---|
| One photon | Bernoulli | p (1 − p) |
| Integer size up to 2048 | Binomial, one Bernoulli trial per photon | w p (1 − p) |
| Larger integer size | Binomial, by inversion of the cumulative distribution | w p (1 − p) |
| Fractional with `--allow-weighted` | Poisson | w p |

For fixed incident light and 0 < p < 1, the Poisson variance exceeds the binomial
variance by a factor 1/(1 − p). Fractional sizes require explicit acceptance.

Random thinning can add a second source of fluctuations. Suppose each of N photons
independently survives with probability f and each survivor carries a fractional weight
1/f. For a common detection probability p, the conditional mean and variance given K
survivors are both K p/f. Averaging over the binomial survivor count gives

$$
\mathrm{E}[N_{\mathrm{pe}}] = Np, \qquad
\mathrm{Var}(N_{\mathrm{pe}}) = Np + Np^2 \frac{1-f}{f}.
$$

The second term comes from fluctuations in K. Matching the mean charge alone
therefore cannot establish agreement in trigger efficiency near threshold.

## Photoelectron signal and night-sky background

- **Amplitude.** Each signal p.e. has an amplitude drawn from the single-p.e. spectrum
  `amplitude_pdf` (in units of its mean); NSB p.e. use `amplitude_pdf_nsb` if given.
- **Timing.** Each p.e. time is smeared by the transit-time jitter `time_jitter` (Gaussian σ).
- **Night-sky background.** NSB p.e. arrive as a Poisson process with the effective pixel rate
  R = `nsb_rate` × ε_coll × `qe_scale`, over the readout and trigger windows and one pulse
  length before them. `--nsb-scale` scales R; alternatively the airmass law scales it with the
  zenith angle z: X = (1 − 0.96 sin² z)^(−1/2), scale = ((1 − a) + a X) exp(−e (X − 1)).
- **SiPM saturation.** With `pixel_cells` = N, all pulses of a pixel with n signal p.e. are
  scaled by exp(−(n − 1) / N), the probability that a further p.e. finds a free cell.

## Electronics and readout

- **Pulses.** Each p.e. adds a pulse of shape `pulse_shape` and height `amplitude` (ADC counts
  per mean p.e.) to the signal of each gain channel, on top of the pedestal and electronic noise
  (`noise`); `max_signal` is the saturation level.
- **FADC sampling.** Each sample takes the pulse value at the end of its bin, with the p.e. time
  quantized to 1/40 of a sample.
- **Readout window.** `n_samples` samples, starting at the trigger time plus `readout_offset`,
  rounded down to the FADC grid and kept inside the simulated trace. Pedestal events and
  `--readout-all` use a fixed readout time.
- **AC coupling.** `fadc_ac_coupled` and `disc_ac_coupled` subtract the mean NSB baseline
  B = `amplitude` × ⟨A⟩ × `gain_scale` × R × ∫ pulse shape from the readout and trigger
  signals, with ⟨A⟩ the mean of `amplitude_pdf`. If the mean NSB amplitude differs from ⟨A⟩, a
  residual remains; a saturated pixel (scale factor s) leaves (s − 1) × B.

### Nonlinear readout of narrow flashes

With [response templates](model.md#intensity-dependent-fadc-response), each gain uses
signal amplitudes in nominal p.e. units including pixel gain. The templates already
include transit-time jitter, so their input times precede individual jitter.

Each gain can have a different grouping window. With a window configured, the following
steps apply independently to each pixel and gain over the full event. The window uses
unbinned arrivals. Only pulse placement uses the FADC phase grid.

1. Slide a window of the configured width over the signal arrivals. Include its left
   endpoint and exclude its right endpoint. Select the earliest window with the
   largest sum of amplitudes.
2. If the sum reaches the first template intensity, place one complete template at
   the amplitude-weighted mean arrival time on the 1/40-sample grid. Interpolate
   linearly between adjacent intensities and hold the final template above its range.
   Remove the selected arrivals and repeat.
3. Keep the ordinary jittered pulses for all remaining photoelectrons. When any
   template was used, limit the combined signal at each sample to the largest
   tabulated amplitude of that gain. Otherwise the linear response is unchanged.

Without a grouping window, one intensity applies to the whole pixel trace for that
gain. It is the peak of the summed linear signal on the 1/40-sample grid, using the
reference pulse convolved with Gaussian transit-time jitter out to four standard
deviations and normalized to unit peak. At or below the first intensity the response
is linear. Above it each arrival contributes the interpolated template shifted to
its arrival time and scaled by its amplitude divided by the effective intensity.
The final template applies beyond the tabulated range.

Neither convention models electronics recovery. Night-sky background pulses are
added separately. Analog trigger pulses remain linear. A digital sum uses the
digitized high-gain samples.

### Timing conventions

FADC sampling interval I = 1 / `sampling_rate`; the discriminator runs in steps of I/4.

- The ADC time axis of a telescope event starts at t0 = median signal p.e. time − `fadc_delay`,
  with `fadc_delay` = (0.2 B + 1.5) I + phase + `photon_delay` for B samples in the simulated
  trace. The clock phase is drawn once per telescope event, uniform within ±I/2. Without signal
  p.e., t0 = 0.
- The simulated trace starts at t0 + `trace_start`; the trigger window starts
  `trigger_path_offset` later. Analog and majority trigger times are reported on the FADC time
  axis (corrected by −`trigger_path_offset`), and the readout window is placed relative to them.

## Telescope trigger

A camera has one trigger type. Pixels are combined in trigger groups (sectors or patches); the
first group to fire sets the telescope trigger time, plus `delay`. Masked pixels never contribute.
Pixels with a disabled discriminator (for example by the current limit) cannot fire but still add
to analog and digital sums.

| Type | Group signal | Condition |
|---|---|---|
| Majority | Discriminator outputs of the pixels | `multiplicity` pixels over threshold (mV) within the gate |
| Analog sum | Shaped, clipped analog pixel signals | Sum above `threshold` (mV) |
| Digital sum | Pedestal-subtracted, shaped, clipped high-gain FADC samples | Sum above `threshold` (counts) |

- **Majority.** A pixel discriminator fires when the signal exceeds `threshold` ×
  `threshold_scale` plus the pixel threshold offset (with hysteresis), optionally for a minimum
  time over threshold and integrated excess. Each firing opens an output gate of `gate_length`.
  The group fires when the number of open gates reaches `multiplicity` for `min_time`; in
  amplitude mode the discriminator output amplitudes are summed instead.
- **Analog sum.** The pixel signals are shaped with `asum_shape`, clipped at `clipping` and summed
  over the group.
- **Digital sum.** Per pixel, the high-gain samples are pedestal subtracted, clipped, filtered
  with the integer FIR kernel `dsum_shape`, zero suppressed, prescaled and clipped, then summed
  over the patch.
- **Pre-summation** (`presum_from`, majority and digital sum): the signals of source pixels are
  added to a head pixel before its discriminator or patch sum.

## Array trigger

With `--array-config`, telescope triggers of one shower at one core position are combined. The
trigger time of a telescope at position **r** is corrected for the arrival of a plane wavefront
along the pointing direction **s**:

```text
t_c = t_trigger + delay + (s · r) / v
```

with t_trigger the telescope trigger time in photon-stream time, the wavefront speed v (default
c) and the telescope delay

```text
delay = −(focal_length + focus_offset + mirror_offset) / c_air,   c_air = c / n_air.
```

- **Coincidence.** A group fires if at least `multiplicity` of its telescopes have t_c in
  [t − 0.1 ns, t + `window`), with t the corrected time of one of them.
- **Telescope separation.** In groups without hard stereo, with m = `multiplicity` > 1 and
  `min_separation` > 0, a triggered telescope qualifies if it is at least `min_separation` from
  m − 1 other triggered telescopes of the group; at least m − 1 telescopes must qualify.
- **Readout.** If any group fires, all triggered telescopes are read out. Under hard stereo, a
  telescope that belongs only to hard-stereo groups is read out only if one of its own groups
  fires. If no group fires, no telescope is read out.

## Pixel-to-pixel variations

Camera parameters vary from pixel to pixel; the values are drawn once per run and telescope
(`--nominal` switches this off). Noise and the following event-level spreads are drawn per event.

| Quantity | Distribution | Drawn per |
|---|---|---|
| Relative QE, gain, high voltage, FADC sensitivity | Gaussian, mean 1 (redrawn if ≤ 0) | Run and pixel |
| Pedestal, discriminator threshold, gate length, time over threshold | Gaussian offset, mean 0 | Run and pixel |
| Transit-time error and its compensation error | Gaussian | Run and pixel |
| Discriminator output amplitude (majority) | Gaussian, in whole percent | Run and pixel |
| Pedestal calibration error | Gaussian | Run, pixel and gain |
| Transit-time spread | Gaussian | Event and pixel |
| Pedestal offset | Gaussian, common to all pixels | Event and gain |

- **Flat-fielding** (`flatfielding`) divides the gain by the relative QE.
- **High voltage.** The relative voltage v changes the transit time by
  (`transit_time` − `transit_time_first_dynode`) × (1/√v − 1).
- **Pixel current limit.** The DC anode current I = R × `gain_scale` × `pm_gain` × e ×
  `spe_norm` is computed from the effective NSB rate R. At or above `limit_ua`, for example in a
  pixel viewing a bright star, the pixel discriminator is switched off for the run.

## Telescope skip cuts

Two optional cuts on true quantities skip parts of the simulation of a telescope event. The
telescope stays in the output, flagged as skipped.

| Cut | Quantity | Skipped |
|---|---|---|
| `min_photons` | Photons at the fiducial sphere (else the photons entering the camera, corrected for efficiency bounds) | Detection, electronics, trigger, readout |
| `min_photoelectrons` | Signal p.e. | Electronics, trigger, readout |

The cuts save computing time but bias trigger efficiencies unless they lie well below the trigger
threshold. Pedestal events are never skipped.

## Approximations

| Quantity | Model | Comparison model |
| --- | --- | --- |
| FADC sampling | Pulse value at the end of each bin, p.e. time quantized to 1/40 sample | Pulse integrated over each bin |
| Trace position | Anchored to the median signal p.e. time; for an even count n ≥ 4 the mean of sorted times n/2 and n/2 + 1 | Fixed position, standard median |
| Majority amplitude mode | Outputs in whole percent of nominal; group sum (sum − offset) / 100 | Continuous outputs and sum |
| Discriminator ramps | Rise and fall in whole discriminator steps | Continuous ramps |
| Array coincidence | Telescopes up to 0.1 ns before the first accepted | Strict window |
| SiPM saturation | All pulses scaled by exp(−(n − 1) / N) | Cell model: N (1 − exp(−n / N)) fired cells |
| NSB zenith dependence | Airmass X = (1 − 0.96 sin² z)^(−1/2) | Spherical-atmosphere geometry |

Not simulated: more than one trigger type per camera, variations of the sigsum over threshold and
of the high-/low-gain ratio, a uniform transit-time error, more than one FADC per channel, and
per-pixel trigger times. The single-p.e. response is one effective spectrum (with an optional
separate spectrum for NSB).
