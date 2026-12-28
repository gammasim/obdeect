# Running simulations

## Optical model

```sh
obdeect ray-tracing compile --simulation-models ../simulation-models --model LSTN-01 \
    --version 7.0.0 --zenith-deg 20 --seed 1 --output lst.json
```

Compiles the optical model of one telescope from a simulation-models checkout.

| Option | Effect |
|---|---|
| `--seed` | Realisation of the mirror alignment and focal-length errors |
| `--zenith-deg` | Zenith angle for zenith-dependent alignment, focus offset and axes offset |
| `--camera-window flat\|sphere` | [Camera window](physics.md#camera-window); default `sphere` |
| `--propagation-group-index` | Group index of air for the flight time, for a telescope without a site |

In Python, `optical_model_from_simulation_models` reads a checkout and `optical_model_from_records`
compiles validated parameter records; `OpticalModel.load` reads a compiled model.

## Point-spread function and effective area

```sh
obdeect ray-tracing trace --model lst.json --seed 2 --photons 100000 \
    --field-deg 0.5 0 --output arrivals.npz
obdeect ray-tracing plot --model lst.json --arrivals arrivals.npz --output lst.png
```

Traces a star 0.5° off axis and prints the photon fates, the effective area and the PSF
(centroid and 80 % containment radius on the focal surface). `--distance-m` places a point
source at finite distance, `--wavelength-nm` sets the wavelength, `--geometry-only` switches the
optical responses off. `plot` draws the dish seen from the sky and the image on the focal surface.

```python
from obdeect.ray_tracing import DETECTED, OpticalModel, psf

model = OpticalModel.load("lst.json")
photons = model.star_photons(100_000, seed=2, towards_source=(0.0087, 0.0, 0.99996))
arrivals = model.trace(photons, seed=2)
image = arrivals["position_m"][arrivals["status"] == DETECTED]
print(psf.summary(arrivals, model.sampling_area_m2))
```

Star photons are sampled uniformly on a disk of 1.2 times the dish radius perpendicular to the
optical axis. `psf.summary` reports two effective areas, each the disk area times the mean
detected weight per sampled photon: `effective_area_axis_plane_m2`, projected on the plane
perpendicular to the optical axis, and `effective_area_source_plane_m2`, perpendicular to the
incoming direction (the usual definition for flux calibration). They differ by cos α for a source
at field angle α (0.985 at 10°); pass `field_angle_deg` to `summary` (the command line does it from
`--field-deg`), otherwise the field angle is 0 and the two are equal. A source at finite distance
gives every photon weight 1 and omits the 1/r² fluence variation across the disk, a relative effect
of order (R/d)² for a disk of radius R at distance d (about 1 % at 150 m for R = 15 m); it is
negligible for stars.

## Shadowing

```sh
obdeect ray-tracing obscurers --model mst.json --seed 11 --photons 1000000 --field-deg 0 0
```

Gives, per obscuring element, the light it shades (`OpticalModel.obscurer_hits` in Python):

| Quantity | Light |
|---|---|
| `crossed` | Whose path meets the element |
| `first` | Absorbed first by the element |
| `sole` | Stopped only by the element (recovered if it were removed) |

```{figure} ../_static/figures/mst_shadowing.png
:alt: MST structure coloured by the fraction of light each element alone blocks.

MST structure (MSTS-01, simulation models 7.0.0), on-axis star, zenith angle 20°: fraction of
the unobscured light that each element alone blocks (blue); dotted elements are never crossed.
([provenance](../_static/figures/telescopes-provenance.json))
```

An element that blocks nothing for one source position may matter for another; check the whole
field of view before removing elements.

## Calibration light

`emitter_photons` samples a point emitter with position, angular intensity profile (axisymmetric
or a two-dimensional table), spectrum (fixed, Gaussian or tabulated) and pulse shape. The photons
are aimed at a target disk and weighted by the intensity.

- **Flasher**: illuminates the camera directly from inside the telescope; target disk at the
  camera, traced with `trace(direct=True)` (obscurers apply, mirrors are bypassed).
- **Illuminator**: shines onto the telescope from outside; target disk at the dish, normal trace.

```python
camera = model.focal_surface_z_m
photons = model.emitter_photons(
    1e6,  # photons emitted into 4π
    seed=3,
    position_m=(0.2, 0.2, camera - 16.5),
    intensity=([0.0, 11.0, 11.0001], [1.0, 1.0, 0.0]),  # 11° filled cone
    pulse=([-1.25, 1.25], [1.0, 1.0]),  # 2.5 ns flat pulse
    wavelength_nm=385.0,
    disk=((0.0, 0.0, camera), (0.0, 0.0, 1.0), 1.2),
)
arrivals = model.trace(photons, seed=3, direct=True)
```

`trace_emitter_blocks` generates and traces bright pulses in blocks, optionally in the camera
frame (`frame="camera"`): a photon stays at its hit on the focal surface with its time, and its z is
the hit height relative to `focal_surface_z_m` (0 for a flat focal surface).

## Photon streams

```sh
obdeect ray-tracing trace-stream --model lst.json --seed 7 -i ground.pst -o camera.pst
obdeect ray-tracing trace-stream --model 1=lst.json --model 5=mst.json --seed 7 \
    -i array.pst -o camera.pst
```

Traces the photons of each telescope of a photon stream to the camera frame. `--model ID=PATH`
gives each telescope its own optical model; telescopes without a model, or not listed in
`--telescopes`, are dropped.

| Input frame | Requirement |
|---|---|
| G (ground) | Telescope pointing from `--pointing-zenith-deg` and `--pointing-azimuth-deg` (azimuth from north through east), or from the run record |
| T (telescope) | Column `z` |
| T, source inside the telescope | Column `z`; run key `source_inside_telescope` = 1 |

- Photons in frame G are moved along their direction to a plane above the optics (below the optics
  for upward photons). In the sphere representation each photon is traced from its entry point on
  the telescope sphere.
- Photons in frame T are moved in the same way, unless the run is a source inside the telescope
  (see below).
- Photons without a wavelength get one from the 1/λ² spectrum between the run keys
  `wavelength_min_nm` and `wavelength_max_nm`.
- `--telescope-transmission angular` applies only the angular part T(θ)/t₀ of the telescope
  transmission, for a camera that applies the on-axis value t₀ itself (default `full`).
- The pointing is the telescope pointing, not the CORSIKA shower azimuth.

### Sources inside the telescope

A source whose photons start inside the telescope, such as a camera flasher at the dish, writes
the run key `source_inside_telescope` = 1 and telescope-frame photons at their emission points
(`obdeect sources run flasher --type dish --frame telescope`, see
[presets](../sources/presets.md#flasher)). No command-line option is needed:

```sh
obdeect sources run flasher --type dish --frame telescope --position 0,0,1 --camera-z 16 \
    --camera-radius 1.2 --observation-level 2150 --spectrum fixed:wavelength_nm=400 \
    --photons 1e9 | obdeect ray-tracing trace-stream --model lst.json --seed 7 -o camera.pst
```

- Each photon is traced from its own position with the direct path of `trace(direct=True)`: it
  starts on the leg to the focal surface, so the obscurers of that leg, the camera window (if in
  the optical model) and the camera transmission (if in the optical model) act; the mirrors and
  the telescope transmission do not. The response bound of the thinning is that of the direct
  path.
- Upward and downward photons are both valid (a flasher below a single-mirror camera, or above
  a dual-mirror camera); a photon that misses the focal surface is lost.
- The output is in the camera frame, as for other inputs; the run key passes through. The
  efficiency status is in [output](output.md#efficiency-status).
- Rejected: ground-frame or camera-frame photons in such a run (camera-frame photons are already
  at the camera and go to the camera directly), a key value other than 0 or 1, and an input
  efficiency status in which `mirror_reflectivity`, `telescope_transmission` or
  `telescope_transmission_constant` is `applied` or `envelope`.
- `--telescope-transmission angular` has no effect on such a run.

## Cherenkov photon bunches in Python

`OpticalModel.trace_bunches` traces photon bunches of an external air-shower simulation: bunches
of `size` photons with position on an input plane, direction, time, emission height and
wavelength. The photons are thinned before tracing with an upper bound of the optical responses
and kept after tracing with the remaining fraction ([thinning](physics.md#thinning-of-photon-bunches)).
An optional acceptance table over wavelength and emission height (atmosphere, QE) enters the
thinning. The input plane must lie above all optics; frame rotation and offset map the input
frame to the telescope frame. With the column `z` each bunch starts at its own point instead;
`direct=True` then traces sources inside the telescope with the direct path.

For batched tracing, [`trace_many`](api.md) accepts a reusable `ThreadPool`.

## Reproducibility

The random numbers of a photon depend only on the seed and its identity (event, telescope,
photon index, or `photon_id`). The results do not depend on thread count, chunk size or photon
order.
