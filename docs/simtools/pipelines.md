# Example pipelines with sim_telarray

Each pipeline ends in sim_telarray: [`obdeect stream to-simtel`](sim-telarray.md) converts the
photons and sim_telarray simulates the telescope. The same sources through the native obdeect
camera simulation are in the [user guide pipelines](../user-guide/pipelines.md).

- `<config>` denotes the sim_telarray configuration file.
- The single-mirror examples use `Bypass_Optics` mode 1 ([](sim-telarray.md#bypass_optics-mode)).
- `cam.txt` is the [camera map](sim-telarray.md#camera-map-and-telescope-frames) of the
  telescopes with camera- or telescope-frame photons.

## Dish flasher in front of the camera

The dish flasher writes camera-frame photons (`--position` in the camera frame, z < 0, pointing at
the telescope and towards the camera plane, cz > 0; for a single-mirror telescope, see
[](../stream/format.md#camera-frame-convention)):

```console
$ obdeect sources run flasher --type dish --position 0,0,-1.6 --camera-radius 0.9 \
    --observation-level 2150 --spectrum fixed:wavelength_nm=400 --photons 1e6 \
    | obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 \
    | sim_telarray -c <config> -C Bypass_Optics=1 -
```

Native chain: [dish flasher through obdeect camera](../user-guide/pipelines.md#dish-flasher-in-front-of-the-camera).

## Flasher at the camera corners (dual-mirror telescopes)

The four flashers fire onto the secondary mirror. The photons are in the telescope frame, and
`obdeect stream to-simtel` needs a camera map that marks the telescope as dual-mirror
([details](sim-telarray.md#telescope-frame-photons-dual-mirror-telescopes)).
`cam.txt` then contains the line `1 2 0.0`:

```console
$ obdeect sources run flasher --type secondary --flasher-offset 0.5 --flasher-depth 0.3 \
    --flasher-inclination 2 --angular cone:angle_deg=20 --mirror-camera-distance 16 \
    --fiducial-radius 12.5 \
    --observation-level 2150 --spectrum fixed:wavelength_nm=400 --photons 1e6 \
    --delays 0 0 0 0 --fire all \
    | obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 \
    | sim_telarray -c <config> -C Bypass_Optics=1 -
```

Native chain: [flasher traced with obdeect ray-tracing](../user-guide/pipelines.md#flasher-at-the-camera-corners-dual-mirror-telescopes).

## LED in front of camera pixels

The LED source needs the pixel positions and trigger groups, so it reads the sim_telarray
**camera definition** (`--camera-file cam.dat`). `obdeect stream to-simtel` does not read that
file. It needs only the **camera map** (`--camera-map cam.txt`), a list of the telescopes with
camera-frame photons:

```console
$ obdeect sources run led --camera-file cam.dat --use-trg-all --photons 500 \
    --camera-radius 0.9 --observation-level 2150 --spectrum fixed:wavelength_nm=400 \
    | obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 \
    | sim_telarray -c <config> -C Bypass_Optics=1 -
```

Native chain: [LED through obdeect camera](../user-guide/pipelines.md#led-in-front-of-camera-pixels).

## Point source, beam, laser, lidar, night sky, muon and shower

These sources write photons in the sky frame. If sim_telarray applies the extinction itself, run
the atmosphere step with `--no-extinction`, which moves the photons to the telescope and nothing
more:

```console
$ obdeect sources run point-source --observation-level 2150 --spectrum fixed:wavelength_nm=400 \
    --position 0,0,10000 --photons 1e8 --telescope-radius 12.5 \
    | obdeect propagation run --no-extinction --site-altitude 2150 --seed 1 \
    | obdeect stream to-simtel \
    | sim_telarray -c <config> -
```

The same pipeline works for the other presets in the sky frame (`beam-scan`, `laser-beam`,
`lidar`, `night-sky`, `muon`, `shower`). Their options are in [presets](../sources/presets.md).
