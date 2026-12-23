# Camera simulation

`obdeect camera` simulates the response of an IACT camera to Cherenkov light: from photons on the
focal plane to photoelectrons, telescope triggers, the array trigger and digitized signal traces.
The camera is described by a camera model, written by [simtools](../simtools/index.md).

## Overview

```text
Cherenkov photons on the focal plane
      │  pixel geometry, camera window, quantum efficiency, light guides, collection efficiency
      ▼
signal photoelectrons per pixel
      │  + night-sky background (NSB) photoelectrons
      │  single-photoelectron amplitude spectrum, transit-time spread, pulse shape, noise
      ▼
analog signal per pixel
      ├──▶ telescope trigger: discriminator majority, analog sum or digital sum
      │         └──▶ array trigger: coincidence of telescopes (optional)
      ▼
signal traces (FADC samples per gain channel) in the readout window
```

The trigger and the readout of a telescope see the same photoelectrons and noise. Pixel
parameters such as QE, gain, thresholds and timing differ from pixel to pixel; they are drawn
once per run, the noise once per event.

## Inputs and outputs

| Data | Content |
|---|---|
| Input | Cherenkov photons on the focal plane (photon stream), camera model, random seed |
| Optional input | Array configuration: telescope positions, coincidence groups, pointing |
| Output | Per telescope and event: trigger decision and time, photoelectron counts, signal traces |
| Optional output | Events in EventIO format, with Monte Carlo truth |

## Physical scope and limitations

- Integer photon counts give binomial detection statistics. Fractional weights require
  a Poisson approximation that can change the probability of crossing a trigger threshold.
- A telescope skipped on the basis of its signal cannot trigger on a noise fluctuation.
  Trigger efficiency near threshold therefore depends on the skip cuts.
- At high light levels the SiPM model scales pulse amplitudes without tracking individual
  cells. The predicted response depends on this saturation approximation.

[Camera physics](physics.md) describes the model and its approximations.

```{toctree}
:maxdepth: 1

physics
simulation
output
model
```
