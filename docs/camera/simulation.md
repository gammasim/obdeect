# Running simulations

## Inputs

| Input | Requirement |
|---|---|
| Photons | One run of photons on the focal plane, in the [camera frame](../stream/format.md#camera-frame-convention), with `x y cx cy cz t w wavelength` and, for a curved focal surface, `z` |
| Camera model | A [camera model](model.md) per telescope; `obdeect camera check camera.json` validates it |
| Seed | `--seed N` |
| Run number | In the run record of the photon stream, if the model has pixel-to-pixel variations |

If the photons carry an [efficiency status](../stream/efficiency-status.md#camera-input-validation),
it must show the atmosphere and the other upstream factors applied, and QE and camera filter not
applied (pending, or thinned with an efficiency bound): the camera applies them. A stream
without an efficiency status is rejected: the camera cannot tell whether extinction and mirror
reflectivity were applied. The camera-frame presets of the sources component (`flasher --type dish`,
`led`) write the status of a source inside the telescope (atmosphere and telescope factors
applied), so their streams run as they are.

## Trigger efficiency

```sh
obdeect camera run camera.json -i camera.pst --seed 7 --telescope 1 \
    --nsb --trigger-only --output triggers.npz
```

The trigger efficiency in an energy and direction bin is the fraction of all simulated
trials in that bin that trigger, including trials with no signal in the denominator.
For shower cores sampled uniformly over an area A perpendicular to the shower axis,
the effective area is A times this fraction. A horizontal sampling area requires a
projection factor cos θ at zenith angle θ. Nonuniform core sampling requires weights
that account for the sampling density. Array efficiency uses the array decision once
per trial.

| Option | Effect |
|---|---|
| `--telescope ID` | Simulate only this telescope (repeat for several) |
| `--nsb` | Add NSB with the pixel rates of the camera model |
| `--nsb-scale X` | Scale the NSB rates by X (not with `--zenith-deg`) |
| `--zenith-deg Z` | Scale the NSB with the airmass law of the camera model for zenith angle Z |
| `--nominal` | No pixel-to-pixel variations |
| `--allow-weighted` | Accept fractional bunch sizes ([statistics](physics.md#photoelectron-statistics)) |

## Readout

| Mode | Telescopes with signal traces |
|---|---|
| Default | Triggered telescopes |
| `--array-config array.json` | Telescopes read out by the [array trigger](physics.md#array-trigger) |
| `--readout-all` | All telescopes; non-triggered ones read out at a fixed time |
| `--trigger-only` | None |

## Array trigger

```sh
obdeect camera run camera.json -i camera.pst --seed 7 \
    --array-config array.json --output events.npz
```

The [array configuration](model.md#array-configuration) gives the telescope positions and the
coincidence groups. One pointing applies to all telescopes, zenith from the vertical, azimuth from
north through east. It is given in the array configuration or with `--pointing-zenith-deg` and
`--pointing-azimuth-deg` (not both), else taken from the run record of the photon stream.

## Pedestal events

```sh
obdeect camera run camera.json -i camera.pst --seed 7 --telescope 1 \
    --nsb --pedestal-events 100 --output pedestals.npz
```

Adds 100 events without Cherenkov light (NSB and electronic noise only) for telescope 1 (needs
`--telescope`), read out at a fixed time (`--forced-readout-time`, default: start of the trace).
The `.npz` output marks them with `pedestal`; the
[EventIO output](output.md#pedestal-events) holds them as calibration events.

A run without `-i` and `INPUT` simulates pedestal events only:

```sh
obdeect camera run camera.json --seed 7 --telescope 1 --nsb --pedestal-events 100 \
    --pointing-zenith-deg 20 --pointing-azimuth-deg 0 --eventio pedestals.simtel
```

| Setting | Pedestal-only run |
|---|---|
| Photon stream | Not read; `-i -` reads it from standard input |
| Run number (key of the run-level variations) | `--run-number`, default 1 |
| Pointing | `--pointing-zenith-deg` and `--pointing-azimuth-deg` or the array configuration. Without them, no pointing enters the simulation and the EventIO file records zenith 0, azimuth 0 |
| Telescope positions (EventIO) | `--array-config`; without it (0, 0, 0) |

With `--telescope-model ID=FILE`, a single positional is the photon stream; `--no-input` selects
the pedestal-only run, and the positional is the default model.

A camera model with an NSB zenith auto-scale needs the pointing, `--zenith-deg` or `--nsb-scale`.

## Several camera types

`--telescope-model ID=MODEL.json` assigns a camera model to a telescope; several camera types
need [EventIO output](output.md#eventio-output).

## Reproducibility and parallel processing

- Seed, run number and telescope ID fix the pixel-to-pixel variations of a run; the noise is
  drawn per event. The results do not depend on the chunk size of the photon stream or on
  `--workers N` (telescope events simulated in parallel).
- With `--array-config`, the telescope blocks of a shower must be consecutive in the photon stream
  (or use `--buffered`).
