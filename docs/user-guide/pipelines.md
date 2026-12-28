# Pipelines

The [input frame](../stream/frames.md) and [efficiency status](../stream/efficiency-status.md)
determine the first simulation stage. A `.pst` file preserves the photons at any stage
for inspection or reuse.

| Starting point | Next steps |
|---|---|
| Sky · shower or distant light source | Propagate through the atmosphere, trace the optics, simulate the camera |
| Ground (G) · CORSIKA | Apply outstanding atmospheric effects, trace the optics, simulate the camera |
| Telescope (T) · flasher aimed at a secondary mirror | Trace the optics, then [check the atmospheric status](#flasher-at-the-camera-corners-dual-mirror-telescopes) |
| Telescope (T) · dish flasher inside the telescope | [Trace from the flasher to the camera](#dish-flasher-traced-through-the-telescope-structure), simulate the camera |
| Camera (C) · focal surface or direct illumination | Simulate the camera |

## Air showers through the full chain

This example starts with [CORSIKA 7](../stream/corsika7.md) IACT output for one run.
It assumes a common telescope pointing and identical telescope models.

- Use the transmission table `atm.dat` for the site and a matching observation
  altitude (2,156 m in this example).
- Supply a compiled [optical model](../ray-tracing/optical-models.md) and a compatible
  [camera model](../camera/model.md).
- Set the actual telescope pointing. Here the telescopes point north at 20° zenith.
  Do not substitute the CORSIKA shower azimuth.

```sh
obdeect camera check camera.json
obdeect stream from-corsika run.iact > ground.pst
obdeect stream cat --summary ground.pst
```

Propagate and trace the photons. Save the focal-surface hits for the camera.

```sh
obdeect propagation run --transmission atm.dat --site-altitude 2156 --seed 1 \
    --pathlen "$(obdeect propagation pathlen telescope.json)" < ground.pst |
  obdeect ray-tracing trace-stream --model telescope.json --seed 7 \
    --pointing-zenith-deg 20 --pointing-azimuth-deg 0 -o camera.pst
```

## Camera simulation

```sh
obdeect stream cat --summary camera.pst
obdeect camera run camera.json -i camera.pst --seed 7 --output readout.npz
```

- Compare the two stream summaries to see how much light reaches the camera.
  Check the [weight sums](../stream/command-line.md#stream-summary) for the same telescopes.
- The [camera output](../camera/index.md) includes trigger decisions and readout
  samples. Add `--nsb` for night-sky background from the model or `--array-config array.json`
  for an [array trigger](../camera/physics.md#array-trigger).
- Use `--eventio events.simtel` for additional [EventIO readout](../camera/output.md#eventio-output)
  when the model and run meet its requirements.

### Comparison of camera configurations

To study a trigger threshold, prepare two compatible camera models that differ only
in that threshold. Use the same input and seed.

```sh
obdeect camera run low.json -i camera.pst --seed 7 --output low.npz
obdeect camera run high.json -i camera.pst --seed 7 --output high.npz
```

- Compare trigger decisions for matching events, telescope IDs and array reuses.
- Keep the geometry and all efficiencies already applied by ray tracing fixed.
  To change the optics, repeat ray tracing with the same incident light.

## Other starting points

- **CORSIKA 8**. Replace the first conversion with
  `obdeect stream from-corsika8 out/ -o ground.pst` ([input requirements](../stream/corsika8.md)).
- **Parametrized gamma-ray showers**. Start with [obdeect shower](../shower/index.md)
  and its propagation example. The photons start in the sky frame.
- **Scattering**. For effects requiring emission coordinates, see
  [Ground to sky](../propagation/simulation.md#corsika-photons-in-the-sky-frame).
- **Point sources, beams, lasers, lidar, night sky and muons**. Use the appropriate
  [source preset](../sources/presets.md) and propagate from the sky frame.
- **External simulators**. See [sim_telarray input](../simtools/sim-telarray.md) and [example pipelines ending in sim_telarray](../simtools/pipelines.md)
  or [GrOptics and GrISU](../stream/grisu.md).

## Dish flasher in front of the camera

For a single-mirror telescope the light starts on the optical side of the camera
(z < 0) and travels towards the focal plane. Match the dimensions and telescope
ID to the camera model. The example uses a 400 nm pulse.

```sh
obdeect sources run flasher --type dish --position 0,0,-1.6 --camera-radius 0.9 \
    --observation-level 2150 --spectrum fixed:wavelength_nm=400 --photons 1e6 |
  obdeect camera run camera.json -i - --seed 7 --output flasher.npz
```

The same flasher through sim_telarray: [](../simtools/pipelines.md#dish-flasher-in-front-of-the-camera).

## Dish flasher traced through the telescope structure

With `--frame telescope` the dish flasher writes its photons at the flasher, in the telescope
frame, with the run key `source_inside_telescope`. The ray tracing traces them from there past the
obscurers and through the camera window (if in the optical model) to the camera; the mirrors and
the telescope transmission do not act. `--camera-z` is the height of the camera plane in the
telescope frame of the optical model.

```sh
obdeect sources run flasher --type dish --frame telescope --position 0,0,1 --camera-z 16 \
    --camera-radius 1.2 --observation-level 2150 --spectrum fixed:wavelength_nm=400 \
    --photons 1e9 |
  obdeect ray-tracing trace-stream --model telescope.json --seed 7 |
  obdeect camera run camera.json -i - --seed 7 --output flasher.npz
```

- The efficiency status of the traced stream has the atmosphere, the mirrors and the telescope
  transmission applied (not on the light path), and the camera window and camera transmission
  applied when the optical model has them; the camera then skips its filter and the camera
  transmission.
- For a single-mirror telescope the traced stream also converts with
  `obdeect stream to-simtel --bypass-optics 1` ([](../simtools/sim-telarray.md)).

## Flasher at the camera corners (dual-mirror telescopes)

Flashers aimed at a secondary mirror emit in the telescope frame. Use a matching
dual-mirror optical model to trace the rays to the camera.

```sh
obdeect sources run flasher --type secondary --flasher-offset 0.5 --flasher-depth 0.3 \
    --flasher-inclination 2 --angular cone:angle_deg=20 --mirror-camera-distance 16 \
    --fiducial-radius 12.5 \
    --observation-level 2150 --spectrum fixed:wavelength_nm=400 --photons 1e6 \
    --delays 0 0 0 0 --fire all |
  obdeect ray-tracing trace-stream --model telescope.json --seed 7 -o camera.pst
```

- This example ends at the focal surface. The flasher starts inside the telescope,
  so it skips atmospheric propagation.
- Ray tracing records optical efficiencies. If that status lacks applied
  `atmosphere`, the [camera](../camera/index.md) rejects the stream.
- For a direct camera test, use the [dish flasher](#dish-flasher-in-front-of-the-camera)
  or LED example with a compatible model.
- The same flashers through sim_telarray: [](../simtools/pipelines.md#flasher-at-the-camera-corners-dual-mirror-telescopes).

## LED in front of camera pixels

The LED preset reads pixel positions and trigger groups from a camera definition
(`cam.dat`). The detector uses the corresponding camera model (`camera.json`).

```sh
obdeect sources run led --camera-file cam.dat --use-trg-all --photons 500 \
    --camera-radius 0.9 --observation-level 2150 --spectrum fixed:wavelength_nm=400 |
  obdeect camera run camera.json -i - --seed 7 --output led.npz
```
