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

By default, `trace-stream` moves photons along their direction to a plane above the optics
or, for upward photons, below the optics. Ground-frame sphere rows start at the sphere
entry point. [Sources inside the telescope](#sources-inside-the-telescope) start at emission.

- Photons without a wavelength get one from the 1/λ² spectrum between the run keys
  `wavelength_min_nm` and `wavelength_max_nm`.
- `--telescope-transmission angular` applies only the angular part T(θ)/t₀ of the telescope
  transmission, for a camera that applies the on-axis value t₀ itself (default `full`).
- The pointing is the telescope pointing, not the CORSIKA shower azimuth.

### Sources inside the telescope

The [dish flasher](../sources/presets.md#flasher) with `--frame telescope` sets the run key
`source_inside_telescope = 1`. This selects direct tracing in `trace-stream` without an
extra command-line option ([pipeline example](../user-guide/pipelines.md#dish-flasher-traced-through-the-telescope-structure)).

- Input photons must be in frame T at their emission points. Both upward and downward
  directions are valid. Camera-frame photons go directly to the camera simulation.
- Each ray starts at (x, y, z) and travels towards the focal surface. Obscurers along
  this path can block the ray. A ray that misses the surface is lost.
- Only the camera window and camera transmission contribute to the response bound.
  The path bypasses the mirrors and telescope transmission, so `--telescope-transmission
  angular` has no effect on the trace.
- Output photons are in frame C. The run key is preserved and the
  [efficiency status](output.md#efficiency-status) records the bypassed factors.

## Cherenkov photon bunches in Python

`OpticalModel.trace_bunches` traces photon bunches of an external air-shower simulation: bunches
of `size` photons with position on an input plane, direction, time, emission height and
wavelength. The photons are thinned before tracing with an upper bound of the optical responses
and kept after tracing with the remaining fraction ([thinning](physics.md#thinning-of-photon-bunches)).
An optional acceptance table over wavelength and emission height (atmosphere, QE) enters the
thinning. The input plane must lie above all optics; frame rotation and offset map the input
frame to the telescope frame.

With columns `z` and `cz`, each bunch starts at its recorded position. For sources inside
the telescope, `direct=True` selects the same path as `trace(direct=True)` and requires
`normalise_transmission=False`.

For batched tracing, [`trace_many`](api.md) accepts a reusable `ThreadPool`.

## Reproducibility

The random numbers of a photon depend only on the seed and its identity (event, telescope,
photon index, or `photon_id`). The results do not depend on thread count, chunk size or photon
order.
