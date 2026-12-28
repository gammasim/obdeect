# Presets

A preset builds a run description from command-line options, without a run file. Use
`obdeect sources run <preset> ...`. Every preset needs
`--observation-level` (m above sea level). `obdeect sources run <preset> --help` lists all
options.

The examples write to `/dev/null`; replace it with `-o out.pst` to keep the photons. Numbers
are small for a quick test. Profile options take `KIND:NAME=VALUE,...`, for example
`--spectrum fixed:wavelength_nm=400`.

Options shared by all presets (the preset builds a [run file](spec/run-file.md) from them):

- `-o`, `--output`: photon-stream file (default and `-`: standard output).
- `--observation-level` (required), `--run-number`, `--seed`, `--atmosphere-id` (-1: none),
  `--events` (events written).
- `--bunch-size` (photons per bunch, at least 1), `--max-rows` (refuses runs that would write more
  rows; default 1e8), `--set KEY=VALUE` (overrides one value of the run description, for example
  `events[0].repeat=5`; repeatable).
- `--spectrum`, `--pulse` and, where listed, `--angular`: profile options. Pulse shapes are centred
  on their delay or mean: a `tophat` of width `w` has photons from `delay - w/2` to `delay + w/2`
  and an `exponential` starts at `mean - tau`, so a pulse with photons before t = 0 loses them in
  a readout window that starts at 0 (see [distributions](spec/distributions.md)).

Options that are not in the sections below, per preset (all in `--help`): `flasher` takes
`--flasher-offset`, `--flasher-depth`, `--flasher-inclination` (the flasher points at altitude
-90 deg + inclination; a nonzero inclination needs a non-isotropic `--angular`, the default is
isotropic and ignores the pointing; the depth is a z offset added to `--mirror-camera-distance`), `--mirror-camera-distance`, `--fiducial-radius`, `--delays NS NS NS NS` and
`--fire`; `led` takes `--require N` (pixels per event of each list; 0: all), `--random` (pick them
at random), `--slaves` (also fire the pre-summed slave pixels); `muon` takes `--primary`, `--mass`,
`--charge`, `--momentum` or `--beta`, `--impact-x`, `--impact-y`, `--telescope-position`, and the
core scatter `--core-scatter-radius` with `--core-scatter-count`; `night-sky` takes
`--telescope-position`.

## Directions (zenith and azimuth)

One rule for every preset with a zenith and an azimuth (`--zenith`, `--azimuth`, `--beam-zenith`,
`--beam-azimuth`, `--telescope-zenith`, `--telescope-azimuth`). Both are measured clockwise from
north towards east (astronomical azimuth), and the zenith from up. In the sky frame (x north, y
west, z up) the unit vector of zenith `z` and azimuth `a` is `(sin z cos a, -sin z sin a, cos z)`.

- Sky sources (`muon`, `shower`, `night-sky`): the zenith and azimuth give the direction the
  light comes FROM, as seen by the observer. The light travels along the reverse. A muon with
  `--azimuth 90` comes from the east and runs west.
- Beam devices (`laser-beam`, `lidar`, `beam-scan`): the zenith and azimuth give the direction the
  beam POINTS TO. The zenith of a beam counts from up: 180 points down, 90 is horizontal.

`point-source` takes a Cartesian `--direction` and `flasher` a position in the camera or the
telescope frame; neither takes a compass azimuth.

## flasher

Each value of `--photons` defines an event with the specified `--spectrum`, written
`--events` times: give one count for all `--photons` values or one count per value
(for example `--photons 1e6 2e6 --events 1000 10`).
The flasher geometry determines the next simulation stage.

| Options | Photon positions | Next stage |
| --- | --- | --- |
| `--type dish --frame camera` (default) | Camera plane, z = 0 | Camera simulation |
| `--type dish --frame telescope` | Flasher position in the telescope frame | [Direct tracing to the camera](../user-guide/pipelines.md#dish-flasher-traced-through-the-telescope-structure) |
| `--type secondary` | Camera corners in the telescope frame | [Tracing via the secondary mirror](../user-guide/pipelines.md#flasher-at-the-camera-corners-dual-mirror-telescopes) |

### Dish flasher

Both frames require `--position X,Y,Z` and `--camera-radius R` in metres.

- **Camera frame**. The flasher lies at z < 0 and emits towards +z. The automatic target
  is a sphere of radius R. This [direction convention](../stream/format.md#camera-frame-convention)
  is valid for single-mirror telescopes. `to-simtel` rejects it for dual-mirror telescopes.
- **Telescope frame**. The additional option `--camera-z ZC` is required only in this frame.
  The target is a disc of radius R centred at (0, 0, ZC), perpendicular to the z axis.
  The emission axis points up for Z < ZC and down for Z > ZC. Z = ZC is invalid.
  The preset sets `source_inside_telescope = 1` for [direct tracing](../ray-tracing/simulation.md#sources-inside-the-telescope).

`--emission-altitude` records the absolute emission altitude in `zem` (m above sea level).
For example, a flasher 16 m above a telescope at 2150 m has `--emission-altitude 2166`.
Without `zem`, `to-simtel` uses the observation level plus the photon z coordinate.

```sh
obdeect sources run flasher --type dish --position 0,0,-1.6 --camera-radius 0.9 \
    --observation-level 2150 --spectrum fixed:wavelength_nm=400 --photons 1e4 -o /dev/null
```

### Secondary mirror illumination

Four flashers at `(±offset, ±offset, mirror-camera-distance + depth)` point at altitude
`-90 deg + inclination`. The required `--flasher-*` and `--mirror-camera-distance` options
set the geometry. `--fiducial-radius` sets the automatic target radius.
`--fire` selects the flashers for each event and `--delays` sets their time offsets.

### Flasher efficiency status

All flashers mark `atmosphere` as `applied` in the run [efficiency status](../stream/efficiency-status.md).
Camera-frame output also marks `mirror_reflectivity`, `telescope_transmission` and
`telescope_transmission_constant` as `applied` with unit efficiency. For telescope-frame
output, [ray tracing](../ray-tracing/output.md#efficiency-status) sets the optical factors.

### Flasher Monte Carlo truth

Every flasher event carries the light-source record of the sim_telarray LightEmission programs
(`IactLightEmission.cc`), so the camera writes [Monte Carlo truth](../camera/output.md#mc-truth)
and telescope (data) events, as sim_telarray does:

| Event key | Value |
|---|---|
| `primary_id` | 1 (gamma ray) |
| `energy_gev` | 1e-9 (dummy energy of 1 eV) |
| `zenith_rad`, `azimuth_rad` | 0 and pi (vertical, CORSIKA azimuth) |
| `first_interaction_m` | observation level |
| `core_x_m`, `core_y_m` | `[0]` |

These values are a fixed convention of the flasher preset, not options.

## led

LEDs in front of selected camera pixels. Frame `camera`. Each lit pixel is one point emission
at the pixel position, with target `auto` (sphere of `--camera-radius`); the direction and the
side of the LED depend on the mirror class (below). `--distance-to-camera M` (default 0) puts the
LEDs M metres in front of the camera plane, for LEDs on the shutter: the light then crosses the air
gap to the pixel, as for the `dish` flasher. With 0 the emission is at the pixel itself, without
that path; see [](../stream/format.md#camera-frame-convention).
The pixels come from `--camera-file`, a sim_telarray camera definition with `Pixel` and
`Trigger` lines. Choose the pixels with one of `--use LIST`, `--use-trg-rand N` or
`--use-trg-all`.

`--mirror-class 1|2` is the mirror class of the telescope (required). The camera frame is the
camera-file frame translated along z, so a pixel is at its camera-file position (x, y) in both
classes ([](../stream/format.md#camera-frame-convention)). Class 1 (single mirror): the LED is at
z = -M and the light goes along +z (cz = 1). Class 2 (dual mirror): the LED is at z = +M and the
light goes along -z (cz = -1), the natural direction of a dual-mirror photon. `obdeect stream
to-simtel` rejects photons with cz > 0 for a dual-mirror telescope ([](../simtools/sim-telarray.md)).

The stream has the same run-level efficiency status as the `dish` flasher (`atmosphere`,
`mirror_reflectivity`, `telescope_transmission`, `telescope_transmission_constant` applied, source
`not on the light path (source inside the telescope)`), so `obdeect camera run` accepts it.

```sh
obdeect sources run led --camera-file cam.dat --use-trg-all --photons 500 \
    --camera-radius 0.9 --mirror-class 1 --observation-level 2150 \
    --spectrum fixed:wavelength_nm=400 -o /dev/null
```

## point-source

A point light source at `--position` (sky frame, z is the height above the observation level),
emitting into 4 pi along `--direction` (default down). One event per `--photons` value. Frame
`sky`, target `auto`, so only photons that reach the telescope are written.

```sh
obdeect sources run point-source --observation-level 2150 --spectrum fixed:wavelength_nm=400 \
    --position 0,0,10000 --photons 1e8 --events 50 --telescope-radius 12.5 -o /dev/null
```

## beam-scan

A parallel beam (cone of 0 deg) at each position of a scan over the camera area. The scan starts
at `--scan-start`, runs along x for `--scan-extent-x`, then along y for `--scan-extent-y`, in steps
of `--scan-step` (each line has `floor(extent / step + 1e-9) + 1` positions: the end point is
included when the extent is a multiple of the step; an extent of 0 gives the start only), with the
beam at height `--height`. Each position is one point emission of one
event. The beam points down by default: `--beam-zenith` (> 90 down, < 90 up; default 180) and
`--beam-azimuth` (default 0) set another direction. A horizontal beam (`--beam-zenith 90`) is
allowed: its photons move at the scan height, reach the telescope sphere only if that height lies
within it, and are cz = 0 rows (the sphere representation is needed for G consumers). Frame `sky`,
target `none`: all photons are written.

```sh
obdeect sources run beam-scan --observation-level 2150 --spectrum fixed:wavelength_nm=400 \
    --photons-per-position 1e4 --camera-radius 1.5 --scan-start -1 -1 \
    --scan-extent-x 2 --scan-extent-y 2 --scan-step 0.5 --height 1000 -o /dev/null
```

## laser-beam

A pulsed laser pointing down, up or horizontally, at `--laser-position` (sky frame, z above the
observation level; z = 0 is allowed for an upward beam, for example a laser on the ground).
One point emission per event: the pulse is `E lambda / (h c)` primary photons, with pulse energy
`--pulse-energy` (J) and `--wavelength-nm` (exact SI constants; the spectrum is fixed at that
wavelength). `--divergence` is the full beam angle. Frame `sky`, target `none`. Scattering is not
generated here; propagation computes it (see the chain below).

```sh
obdeect sources run laser-beam --observation-level 2150 --laser-position 200,0,3000 \
    --beam-zenith 170 --beam-azimuth 180 --divergence 0.05 --pulse-energy 1e-3 \
    --wavelength-nm 355 --telescope-radius 12.5 --rows 1000 -o /dev/null
```

## lidar

A pulsed satellite lidar pointing down, up or horizontally. Same model as `laser-beam`, with the emission at the
satellite: `--satellite-altitude M` above the observation level at `--satellite-offset X,Y`
(default 0,0), or `--satellite-position X,Y,Z`. Each pulse is one event (`--events`).

Required: `--satellite-altitude` or `--satellite-position`, `--beam-zenith`,
`--beam-azimuth`, `--divergence`, `--pulse-energy`, `--wavelength-nm`, one of `--telescope-radius`
or `--telescope X,Y,Z,R`. `--start-height M` moves the emission along a non-horizontal beam to
that height (for example 100000 for a satellite; for an upward beam, above the satellite);
`--start-distance M` moves the start of a horizontal beam M metres along it from the laser. `--rows`
sets the sampled rows per pulse.

### Satellite lidar example

From the repository root, simulate one 1 mJ, 355 nm pulse from 400 km above a site at
2000 m a.s.l. The nadir beam passes 1 km from a telescope of radius 12.5 m. The emission
starts at 100 km above the site; its time includes the 300 km path from the satellite.
Check the 128 sampled primary rows first, then write and propagate them:

```sh
obdeect sources check lidar --observation-level 2000 --satellite-altitude 400000 \
    --satellite-offset 1000,0 --beam-zenith 180 --beam-azimuth 0 --divergence 0.01 \
    --pulse-energy 1e-3 --wavelength-nm 355 --telescope-radius 12.5 \
    --start-height 100000 --rows 128

obdeect sources run lidar --observation-level 2000 --satellite-altitude 400000 \
    --satellite-offset 1000,0 --beam-zenith 180 --beam-azimuth 0 --divergence 0.01 \
    --pulse-energy 1e-3 --wavelength-nm 355 --telescope-radius 12.5 \
    --start-height 100000 --rows 128 --max-rows 10000 -o lidar-primaries.pst

obdeect propagation run --site-altitude 2000 --seed 7 --mode weighted --pathlen 0 \
    --transmission src/propagation/cpp/tests/data/atm_trans_2000_1_10_0_0_2000.dat \
    --scattering src/propagation/cpp/tests/data/scattering_exponential.dat \
    --scattering-points 64 -i lidar-primaries.pst -o lidar-scattered.pst
```

The check reports 128 candidates and about 1.787e15 physical photons per pulse. The output
contains the propagated primaries and telescope-directed scattered photons; their `w` values are
physical photon weights. Weighted mode accommodates the large primary weights. With more than one
telescope, every telescope block holds the same pulse: add `--scattering-primaries 1` to
`obdeect propagation run`, otherwise it refuses the run. Increase `--rows`
and `--scattering-points` to study sampling and discretisation convergence.

The two files under `src/propagation/cpp/tests/data/` are illustrative test tables, not a measured
atmosphere. Use suitable transmission and scattering tables for a scientific simulation, including
the laser wavelength and a high enough top node that the optical depth above it is negligible.
The shortened start assumes negligible extinction and scattering along the 300 km above it;
`--start-height` shifts time but does not apply attenuation there. See
[single scattering](../propagation/scattering.md) for the table format and model assumptions.

Model and limits, shared by both presets:

- t = 0 is the laser firing. A later start (`--start-height` or `--start-distance`) gives
  `time_offset_ns` = the path from the laser to the start divided by c (vacuum), so the times stay
  relative to the firing.
- Tilt rule: a non-horizontal beam's tilt from the vertical must be at most `--max-tilt` (default
  60 deg, range [0, 90)): measured from nadir for a downward beam (`--beam-zenith` > 90), from the
  zenith for an upward one (`--beam-zenith` < 90). A horizontal beam (`--beam-zenith` 90) has no
  tilt limit. The scattering model is plane-parallel, so the scattering chain is valid only for
  beams within `--max-tilt`; for horizontal beams only the primary photons are valid.
- Height rule: the laser may be at the observation level (z = 0) only with an upward beam
  (`--beam-zenith` < 90): a downward or horizontal beam from the ground is an error. Below the
  observation level (z < 0) is an error. Propagation scatters an upward primary from z = 0 on its
  whole path.
- Start rule: a non-horizontal beam starts at `--start-height`, which must lie on the beam between
  the observation level and the laser (below the laser for a downward beam, above it for an upward
  one); `--start-distance` is an error. A horizontal beam stays at the laser height and starts at
  `--start-distance` (metres along the beam from the laser, default 0); `--start-height` is an error.
- Only single scattering. A beam that passes a telescope sphere (closest approach within the
  sphere plus the beam radius at that point, below the start) is an error, unless
  `--allow-direct-beam` is given.
- `--beam-azimuth` is the azimuth the beam points to, clockwise from north (see
  [directions](#directions-zenith-and-azimuth)).

## night-sky

Night-sky background: one `sky_background` emission per event on the sphere of one telescope,
with the axis pointing down (the telescope looks up). Photons arrive from within
`--viewcone-deg` of the axis. `--photons` is per event. Frame `sky`, target `none`.
`--telescope-zenith` and `--telescope-azimuth` set the pointing, the sky direction the photons
come from (default: straight up; see [directions](#directions-zenith-and-azimuth)).

```sh
obdeect sources run night-sky --observation-level 2150 \
    --spectrum uniform:low_nm=300,high_nm=600 --photons 1e5 --viewcone-deg 60 \
    --telescope-position 0,0,0 --telescope-radius 12.5 -o /dev/null
```

## muon

Cherenkov light of a muon-like track on the telescope sphere. The track runs from
`--start-height` down to the impact point (`--impact-x`, `--impact-y`). The light comes from
`--zenith` and `--azimuth` (the track runs along the reverse; see
[directions](#directions-zenith-and-azimuth)). Its light is one line emission, with the cone at the Cherenkov
angle from the refractive index, and target `auto` (the telescope sphere). Frame `sky`. The
time is zero at the impact point. Each core position of `--core-scatter-count` is one event
entry; `--events` repeats each one.

The index is required: one of `--n-minus-one ETA`, `--index-exponential ETA0 SCALE_HEIGHT_M` or
`--index-profile FILE`. The Cherenkov band is `--wavelength-min` to `--wavelength-max` (nm).
`--primary` (default muon) sets mass and charge; `--momentum`, `--energy` (total, GeV) or `--beta`
sets the speed; the event holds `energy_gev` only when one of these gives it. The index table and
the exponential use the height above the observation level (not the altitude a.s.l.).

```sh
obdeect sources run muon --observation-level 2150 --wavelength-min 300 --wavelength-max 600 \
    --n-minus-one 2.9e-4 --telescope-radius 12.5 --start-height 10000 --zenith 20 \
    --azimuth 0 --events 10 -o /dev/null
```

## shower

A simple model of a straight air shower: Cherenkov and fluorescence light. The axis runs from
`--start-height` to the core (`--core-x`, `--core-y`) in the direction of `--zenith` and
`--azimuth`. It is split into steps of `--step` metres. Per step, one Cherenkov line (cone at the
Cherenkov angle, target `auto`) and one isotropic fluorescence line (target `auto`). The number
of particles follows a Gaisser-Hillas profile (`--nmax`, `--xmax`, `--x0`, `--gh-lambda`) in
slant depth; the atmosphere is `--atmosphere-depth0` with `--scale-height`.

`--primary` and `--energy` (given together) add `primary_id` and `energy_gev` to the event; the
event also holds the direction, the height of the first interaction (the height where the slant
depth is `--x0`) and one-entry core lists, so the camera can write the Monte Carlo truth.

The numbers are inputs, not calibrated values. The model has no lateral distribution, no
electron spread and no multiple scattering. Rows grow with `--nmax` times `--step`, so keep
both small for a test.

```sh
obdeect sources run shower --observation-level 2150 --wavelength-min 300 --wavelength-max 600 \
    --n-minus-one 2.9e-4 --telescope-radius 12.5 --start-height 10000 --zenith 20 --azimuth 0 \
    --step 100 --nmax 100 --xmax 600 --x0 -50 --gh-lambda 70 --atmosphere-depth0 800 \
    --scale-height 8000 --fluorescence-yield 4 --fluorescence-spectrum fixed:wavelength_nm=337 \
    -o /dev/null
```
