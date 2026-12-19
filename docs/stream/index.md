# Photon streams

A photon stream (`.pst`) holds Cherenkov photon bunches on one surface of the light path: at
emission, at the telescope fiducial sphere after atmospheric transmission, or on the focal plane
after the optics. Each stage reads a stream from a file or pipe and writes the bunches on the next
surface. The same bunches can thus be passed to different optical models or cameras, and the
[efficiency status](efficiency-status.md) records which responses are already folded in.

## Photon locations along the light path

```text
Air showers or light sources
             │  Sky frame · emission
             ▼
 Atmospheric propagation  ◀── CORSIKA 7 or 8 · ground coordinates
             │  Ground frame (G) · telescope plane or sphere
             ▼
       Ray tracing        ◀── Telescope frame (T) · local light source
             │  Camera frame (C) · focal surface
             ▼
    Camera simulation     ◀── Direct illumination of the camera
             │
             ▼
 Photoelectrons, triggers and readout
```

- A source can enter the chain at any of the four [coordinate frames](frames.md).
- CORSIKA ground coordinates describe where a ray crosses a reference surface.
  The efficiency status identifies atmospheric effects already applied.
- The [camera](../camera/index.md) consumes photons and produces detector results.
  A saved camera input allows repeated detection simulations.

## Run summary

```sh
obdeect stream cat --summary run.pst
```

Bunches are grouped by **run, shower (event) and telescope**. With shower reuse (CORSIKA CSCAT),
each shower is placed at several core positions; `array_index` numbers them.

| Quantity | Meaning |
|---|---|
| Rows | Photon bunches stored |
| Sum of weights | Photons represented (sum of bunch sizes, can be non-integer) |
| Photoelectrons | Detected signal; needs a camera model |

Examples include a [worked summary](command-line.md#stream-summary) and an
[air-shower simulation through camera readout](../user-guide/pipelines.md#air-showers-through-the-full-chain).

## Using photon streams

```{toctree}
:maxdepth: 1

command-line
frames
efficiency-status
python
```

## Interfaces to other simulations

```{toctree}
:maxdepth: 1

corsika7
corsika8
simtelarray
grisu
```

## Technical reference

```{toctree}
:maxdepth: 1

format
random-numbers
```
