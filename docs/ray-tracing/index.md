# Ray tracing

Ray-racing of photons through the telescope optics, from the telescope sphere to the camera entrance.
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

Each photon is either detected on the focal surface or lost, with the place and cause of the loss.
Mirror reflectivity and telescope transmission enter the photon weights or thin the photons.

## Inputs and outputs

| Data | Content |
|---|---|
| Optical model | Compiled from the simulation-model parameters of a telescope (JSON) |
| Input | Photon stream in frame G or T, test sources (stars, point sources, flashers, illuminators), or Cherenkov photon bunches |
| Output | Photons on the focal surface in the camera frame, with the efficiency status; per-photon arrival data and loss status in Python |

## Example

```sh
obdeect ray-tracing compile --simulation-models ../simulation-models --model LSTN-01 \
    --version 7.0.0 --seed 1 --output lst.json
obdeect ray-tracing trace --model lst.json --seed 2 --photons 100000 --field-deg 0.5 0
obdeect ray-tracing trace-stream --model lst.json --seed 7 -i ground.pst -o camera.pst
```

A runnable example with a synthetic optical model is in the [repository](https://github.com/gammasim/obdeect/tree/main/src/ray_tracing/examples).

```{toctree}
:maxdepth: 1

simulation
physics
output
optical-models
api
```
