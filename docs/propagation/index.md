# Atmospheric propagation

Transport of Cherenkov and light-source photons from their emission point through the atmosphere
to the telescopes. Effects are applied as an ordered list of independent factors, each recorded
in the [efficiency status](../stream/efficiency-status.md) of the photon stream.

## Overview

```text
photons in the sky frame (emission point, direction, time, bunch size)
  │
  ├─ single scattering (optional) ─────► scattered photons towards each telescope
  │
  ├─ transport to the telescope: straight line or refracted ray, air delay
  ├─ wavelength (1/λ² Cherenkov spectrum, if not given)
  ├─ extinction: slant optical depth, plane-parallel or spherical atmosphere
  └─ thinning with the efficiency bound of later stages (mirrors, QE, …)
  │
  ▼
photons at the telescope (frame G), input of the ray tracing
```

The output keeps, per photon, the arrival position, direction and time at the telescope. A photon
either survives with weight 1 (thinned output) or carries its transmission in its weight
(weighted output).

## Inputs and outputs

| Data | Content |
|---|---|
| Input | Photon stream in the sky frame (light sources, shower simulation), or in frame G (CORSIKA) |
| Atmosphere | Transmission table (optical depth versus height and wavelength); optional atmospheric profile (density, refractive index) for refraction and air delay |
| Optional input | Scattering table (molecular and aerosol optical depth, albedo, phase function); efficiency bounds of later stages |
| Output | Photon stream in frame G, with the efficiency status of all applied factors |

## Example

```sh
obdeect propagation run --transmission atm_trans_2000.dat --profile atmprof.dat \
    --site-altitude 2000 --pathlen 16 --envelope qe=qe.dat --seed 1 \
    -i shower.pst -o ground.pst
```

A runnable example with input tables is in the [repository](https://github.com/gammasim/obdeect/tree/main/src/propagation/examples/ground). The examples of the sources, propagation, ray-tracing and camera components form one chain: each result is the input of the next.

```{toctree}
:maxdepth: 1
:caption: Use

simulation
output
formats
```

```{toctree}
:maxdepth: 1
:caption: Physics

refraction
extinction
curvature
scattering
```
