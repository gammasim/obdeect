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

## Example

```sh
obdeect camera check camera.json
obdeect camera run camera.json -i camera.pst --seed 7 --nsb --output events.npz
```

A runnable example with a synthetic seven-pixel camera is in the [repository](https://github.com/gammasim/obdeect/tree/main/src/camera/examples/hex7).

The first command checks the camera model. The second simulates every telescope in the photon
stream, including NSB, and stores the trigger results of all telescopes and the signal traces of
the triggered ones.

```{toctree}
:maxdepth: 1

simulation
physics
output
model
```
