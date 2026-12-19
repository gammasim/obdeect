# Export to sim_telarray

Use `obdeect stream to-simtel` to feed photons into an external sim_telarray run.
For native detector simulation, pass camera-frame photons directly to
[obdeect camera](../camera/index.md). To write simulated camera events, see
[camera EventIO output](../camera/output.md#eventio-output).

| Input | What sim_telarray receives |
|---|---|
| Ground (G) | Photons for optical ray tracing. Omit `--bypass-optics`. |
| Telescope (T) | Emission points projected to the reference plane for a dual-mirror telescope. Use mode 1. |
| Camera (C) | Rays at the camera entrance. Match the bypass mode to the telescope and receiving run. |

```sh
obdeect stream to-simtel ground.pst > input.iact
```

Check the [efficiency settings](#efficiency-checks) before running sim_telarray.
If atmospheric extinction has already been applied, avoid applying it a second time.

## Camera map and telescope frames

The camera map lists the camera-frame telescopes, one per line:

```text
# telescope_id mirror_class(1 single | 2 dual) camera_rotation_deg
2 1 0.0
```

Telescopes not listed are ground-frame (sim_telarray `Bypass_Optics=0`). Listed telescopes with
camera-frame photons are converted to the bypass convention; the mode of the run is set with
`--bypass-optics` (see below). `obdeect stream to-simtel` reports the mode for each telescope. Camera-frame
photons without a `zem` column (e.g. from `obdeect sources run led`) get `zem` = observation level
plus `z`. Photons that carry a `zem` column (e.g. a dish flasher with `--emission-altitude`) keep it,
in the camera and the telescope frame.

## Bypass_Optics mode

`--bypass-optics 1|2|3` sets the sim_telarray `Bypass_Optics` mode of the receiving run. It is
required when the stream has camera-frame or telescope-frame photons, and an error when it has
none (ground-frame streams need no option). The mode must match the telescopes:

| Mode | Use | Camera map | Telescope frame |
|---|---|---|---|
| 1 | single mirror, camera entrance | mirror class 1 | allowed (class 2 telescopes) |
| 2 | dual mirror, camera entrance | mirror class 2 | not allowed |
| 3 | camera only (mode-3 sim_telarray) | mirror class 1 or 2 | not allowed |

Mode 2 applies the camera rotation only. Modes 1 and 3 negate y and cy for a single mirror; for a
dual mirror in mode 3 the photons are written without a sign change. Each converted
telescope is reported with its mode, for example
`obdeect stream to-simtel: telescope 1: camera frame, mirror class 1, Bypass_Optics=1, camera rotation 0 deg`.
Use the same value as `Bypass_Optics` in the sim_telarray run.

TELPOS heights of the listed telescopes: modes 1 and 2 set them to 0, because sim_telarray adds
the altitude delay itself and a non-zero height would shift the pulses out of the readout window.
Mode 3 keeps the heights, which the array trigger needs for the plane-wavefront delay. Ground-frame
telescopes keep their heights in every mode.

`--keep-telpos-height` is a deprecated alias of `--bypass-optics 3`: it prints a warning and cannot
be combined with `--bypass-optics 1` or `2`.

```console
$ obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 run.pst > sim.simtel
$ obdeect stream to-simtel --camera-map cam.txt --bypass-optics 3 run.pst > sim.simtel
```

## ATMPROF and synthesised headers

`--atmprof FILE` reads a CORSIKA/sim_telarray atmospheric table (altitude [km], density, thickness,
n-1 per line, `#` comments). It is written as ATMPROF (1216) before the first event, with the
profile number that EVTH names (99 for synthesised headers). A stream with its own ATMPROF block
rejects the option.

Photons for sim_telarray need the wavelength column: sim_telarray samples a Cherenkov spectrum for
wavelength 0, so a stream without that column is rejected (a column of zeros is written as it is).
A CORSIKA run must end with its RUNE block before the next RUNH; a file that ends inside a run, or
is empty, is rejected.

A stream without CORSIKA blocks gets synthesised headers. The run end (RUNE) carries the number of
events written, so sim_telarray reports the run as complete. The input block (INPUTCFG, one line
`NSHOW 0`) is written at the start of the run, when the event count is not yet known:

```text
Run(s) completed as expected after 3 events (3 showers).
```

## Telescope-frame photons (dual-mirror telescopes)

A telescope listed with `mirror_class` 2 may carry telescope-frame (T) photons instead of
camera-frame photons, for example four flashers at the camera firing onto the secondary mirror
([T frame](format.md#frame-definitions)). Each photon is an emission point (`x`, `y`, `z`) with direction (`cx`, `cy`, `cz`) and emission
time `t`. `obdeect stream to-simtel` writes one bunch per photon at the plane z = 0 of that frame,
and needs `--bypass-optics 1`:

```text
photon:  x, y, z = 0.1, 0.2, 0.5 m   c = (0.6, 0, -0.8)   t = 3 ns   observation level 2200 m
bunch:   x, y = 47.5, 20.0 cm   cx, cy = 0.6, 0   time = 5.085 ns   zem = 220050 cm
```

The bunch position is where the photon's line crosses z = 0 (path 0.625 m here). The time is `t`
plus that path over the speed of light; `zem` is the observation level plus `z`. Without a `cz`
column the photon moves downwards. The camera rotation is not used. The TELPOS heights of the telescope
follow the mode rule above (mode 1 sets z to 0).

- Ground- and telescope-frame photons must move downwards (`cz` < 0, or no `cz` column): the
  sim_telarray bunch format has no sign for `cz`. An upward or horizontal photon in these frames is
  an error, never written as a downward one.
- Camera-frame photons are already at the camera entrance. Blocks with
  `camera_focal_surface_group_index` (traced curved focal surface, `z` relative to the focal
  vertex) are moved back to the vertex plane (x, y and time); they need a dual-mirror camera map
  entry (mirror class 2) and `cz` < 0.
- Camera-frame photons of a dual-mirror telescope in mode 2 are converted with the camera rotation
  only; the camera frame is not first rotated by 180° about x.

```console
$ cat cam.txt
1 2 0.0
$ obdeect sources run flasher --type secondary --flasher-offset 0.5 --flasher-depth 0.3 \
    --flasher-inclination 2 --mirror-camera-distance 16 --fiducial-radius 12.5 \
    --observation-level 2150 --spectrum fixed:wavelength_nm=400 --photons 1e6 \
    | obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 | sim_telarray -c <config> -C Bypass_Optics=1 -
obdeect stream to-simtel: telescope 1: telescope frame, mirror class 2, Bypass_Optics=1
```

Errors: T photons for a telescope without map entry or with `mirror_class` 1; a photon with
`cz` >= 0 (upward or horizontal) or a non-finite `cz` in the ground or telescope frame; camera-frame
and T photons for the same telescope in one run. A camera-frame chunk with a `cz` column must have
cz > 0 for mirror class 1 and cz < 0 for mirror class 2; another sign is an error that names the
mirror class. The efficiency status of such a telescope is
checked as for camera frame.

## Sphere runs (ground frame)

A run with `ground_representation` `sphere` (format 1.2, [](format.md)) has ground-frame rows on
or inside the telescope sphere instead of at the plane z = 0. `obdeect stream to-simtel` converts
them to sim_telarray's plane rows, which need a downward `cz`:

- A downward photon that starts on the sphere (emitted outside it) is moved along its line to the
  plane z = 0: `x`, `y` at the crossing, `t` plus the path over the speed of light (the path can be
  negative when the entry point is below the plane), `zem` and `cz` unchanged. The `z` and `path`
  columns are dropped.
- A photon that starts inside the sphere (emitted inside it) cannot be represented and is rejected:
  `ground-frame photon emitted inside the telescope sphere: not representable for sim_telarray`.
- Upward and horizontal photons are rejected as in plane runs.

The sim_telarray output is that of a plane run with the converted rows; the run key is not passed
on. A sphere run with rows of the plane form (no `z` column) is rejected. `telescope_r_m` must list
the telescope's sphere radius.

## Efficiency checks

- Without an efficiency status, the converter cannot check for double counting.
- With a status, camera and telescope frames require applied atmosphere by default.
- For factors applied by sim_telarray, an efficiency bound requires a matching
  `--scaled-factor` and a scaled response table.
- For direct camera illumination, leave `camera_transmission` absent or pending.
  The converter rejects `--unity-factor camera_transmission` in that case.
  If ray tracing applied it, use the unity setting described below.

| Factor | Camera frame (C) | Ground frame (G) |
|---|---|---|
| `qe`, `camera_filter` | sim_telarray applies: pending ok; applied is an error | sim_telarray applies: pending ok; applied is an error |
| `camera_transmission` | sim_telarray applies: pending ok; applied with `--unity-factor` | sim_telarray applies: pending ok; applied with `--unity-factor` |
| `mirror_reflectivity`, `telescope_transmission` | applied upstream: ok; pending is an error | sim_telarray applies: pending ok; applied is an error |
| `atmosphere` | must be applied upstream (absent or pending: error) | any state; with `applied` sim_telarray needs an all-zero optical-depth table |
| `wavelength`, `scattering` | must be applied upstream | must be applied upstream |
| `telescope_transmission_constant`, `camera_window` | applied upstream: ok; pending is an error | applied upstream: ok; pending is an error |
| any other name | error | error |

Each factor has a place on the light path (atmosphere, telescope, camera), and a photon frame
sees the factors downstream of it. The table in `efficiency_policy.hpp`
(`src/stream/cpp/include/obdeect/stream/`) gives these places; `simtel.hpp` in the same directory
holds the list of factors that sim_telarray models itself.

`camera_window` is the transmission of a camera window traced by the ray tracing (Fresnel loss at
both surfaces and bulk absorption). sim_telarray has no traced window: it applies the flat-window
approximation `camera_filter` instead. The optical model that traces the window is compiled only
when `camera_filter` is `none` (see [](../ray-tracing/optical-elements.md#refracting-elements)),
so the sim_telarray configuration written from the same model does not apply the window again.

To accept a pending factor outside the table, name it explicitly with
`obdeect stream to-simtel --allow-pending FACTOR` or `allow_pending=` in Python. Where sim_telarray
is meant to apply the atmosphere in the camera or telescope frame, use
`obdeect stream to-simtel --allow-pending-atmosphere` or `allow_pending_atmosphere=True` in Python.

`envelope` for a factor that sim_telarray applies is valid only with
`obdeect stream to-simtel --scaled-factor FACTOR` (`scaled_factors=` in Python): the sim_telarray
table of the factor then holds f/f_env, e.g. the QE table divided by the QE efficiency bound
applied upstream. Every `--scaled-factor` needs a matching efficiency status in state `envelope`; a
missing status or any other state is an error.

### Diagnosing conversion errors

`obdeect stream to-simtel` checks each telescope's [efficiency status](efficiency-status.md)
against the frame of its photons. A violation names the factor and exits
with status 1:

```text
obdeect stream to-simtel: efficiency status of telescope 2 (camera frame): factor
'telescope_transmission_constant' is pending, but sim_telarray does not apply it in this frame;
apply it upstream (state applied); pass --allow-pending telescope_transmission_constant to accept it as it is
```

Camera- and telescope-frame photons need the atmosphere applied upstream, for example by
`obdeect propagation run`. A stream whose status lacks `atmosphere` is refused:

```text
obdeect stream to-simtel: efficiency status of telescope 1 (camera frame): factor 'atmosphere' is
missing, but sim_telarray does not apply it in this frame; apply it upstream (state applied), or
pass --allow-pending-atmosphere if sim_telarray is meant to apply it
```

Use `--unity-factor camera_transmission` for photons that
`obdeect ray-tracing` traced with a camera transmission. The trace applied it (state `applied`), so
sim_telarray must not apply it again: the command prints `-C camera_transmission=1`, which the
sim_telarray run needs. The simtools chain sets it. Without the option such a stream is refused.

Use `--allow-pending-atmosphere` only when sim_telarray is meant to apply the atmosphere in that
frame; it accepts an atmosphere that is missing or pending. Use `--allow-pending FACTOR` (repeatable)
only when the factor is applied elsewhere in the chain,
for example by the camera module. If a QE efficiency bound was applied upstream (state `envelope`)
and the sim_telarray QE table is divided by that bound, declare it with `--scaled-factor`:

```console
$ obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 --allow-pending telescope_transmission_constant run.pst > sim.simtel
$ obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 --allow-pending-atmosphere run.pst > sim.simtel
$ obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 --scaled-factor qe run.pst > sim.simtel
```

In Python: `allow_pending=[...]`, `allow_pending_atmosphere=True`, `scaled_factors=[...]` and `unity_factors=[...]` of
`obdeect.stream.stream_to_simtel`.


## Example pipelines

`<config>` denotes the sim_telarray configuration file. The single-mirror examples use mode 1.

### Dish flasher in front of the camera

The dish flasher writes camera-frame photons (`--position` in the camera frame, z < 0, pointing at
the telescope and towards the camera plane, cz > 0; for a single-mirror telescope, see
[](format.md#camera-frame-convention)):

```console
$ obdeect sources run flasher --type dish --position 0,0,-1.6 --camera-radius 0.9 \
    --observation-level 2150 --spectrum fixed:wavelength_nm=400 --photons 1e6 \
    | obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 \
    | sim_telarray -c <config> -C Bypass_Optics=1 -
```

### Flasher at the camera corners (dual-mirror telescopes)

The four flashers fire onto the secondary mirror. The photons are in the telescope frame, and
`obdeect stream to-simtel` needs a camera map that marks the telescope as dual-mirror
([details](#telescope-frame-photons-dual-mirror-telescopes)).
`cam.txt` then contains the line `1 2 0.0`:

```console
$ obdeect sources run flasher --type secondary --flasher-offset 0.5 --flasher-depth 0.3 \
    --flasher-inclination 2 --mirror-camera-distance 16 --fiducial-radius 12.5 \
    --observation-level 2150 --spectrum fixed:wavelength_nm=400 --photons 1e6 \
    --delays 0 0 0 0 --fire all \
    | obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 \
    | sim_telarray -c <config> -C Bypass_Optics=1 -
```

### LED in front of camera pixels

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

### Point source, beam, laser, lidar, night sky, muon and shower

These sources write sky-frame photons. If sim_telarray applies the extinction itself, run the
atmosphere step with `--no-extinction`, which moves the photons to the telescope and nothing
more:

```console
$ obdeect sources run point-source --observation-level 2150 --spectrum fixed:wavelength_nm=400 \
    --position 0,0,10000 --photons 1e8 --telescope-radius 12.5 \
    | obdeect propagation run --no-extinction --site-altitude 2150 --seed 1 \
    | obdeect stream to-simtel \
    | sim_telarray -c <config> -
```

The same pipeline works for the other sky-frame presets (`beam-scan`, `laser-beam`, `lidar`,
`night-sky`, `muon`, `shower`). Their options are in [presets](../sources/presets.md).
