# Ray tracing

Ray tracing follows photons from the telescope sphere through the optics to the focal surface.
The telescope is described by an [optical model](optical-models.md): mirrors, focal surface,
obscuring structure, optional camera window and the optical responses (mirror reflectivity,
telescope transmission).

## Overview

```text
photons at the telescope (frame G) or from a test source (star, flasher, illuminator)
  │
  ├─ shadowing on the way in: camera body, secondary, masts and dish structure
  ├─ primary mirror: reflection, reflectivity, mirror scattering (PSF)
  ├─ secondary mirror (dual-mirror telescopes), shadowing between the mirrors
  ├─ camera window (optional): refraction, Fresnel and bulk transmission
  └─ focal surface: position, direction and arrival time
  │
  ▼
photons on the focal surface (camera frame C), input of the camera simulation
```

Each photon is either traced to the focal surface or lost, with the place and cause of the loss.
Mirror reflectivity and telescope transmission enter the photon weights or thin the photons.

## Inputs and outputs

| Data | Content |
|---|---|
| Optical model | Compiled from the simulation-model parameters of a telescope (JSON) |
| Input | Photon stream in frame G or T, test sources (stars, point sources, flashers, illuminators), or Cherenkov photon bunches |
| Output | Photons on the focal surface in the camera frame, with the efficiency status; per-photon arrival data and loss status in Python |

## Physical scope and limitations

- A focal-surface hit gives a position, direction and time. Photoelectron production
  belongs to the [camera](../camera/physics.md#photon-detection).
- Gaussian mirror scattering describes the core of the point-spread function. A
  wide-angle scattering halo, diffraction and polarisation are omitted.
- Without a structure table, angular transmission represents obscuration. It cannot
  predict the spatial pattern of shadows from individual supports.

[Optical physics](physics.md) describes the model and its approximations.

```{toctree}
:maxdepth: 1

physics
simulation
output
optical-models
api
```
