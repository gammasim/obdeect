# Optical models

An optical model describes the optics of a telescope: one JSON
document with `"schema": "obdeect.optical-model"`.

## Units and frames

- Lengths in m, angles in degrees unless named `_rad`.
- Telescope frame: +z along the optical axis towards the sky, dish vertex at z = −`mirror_offset`,
  x and y as in the mirror list (x points down for a telescope pointing above the horizon).
- Star light is sampled on a disk centred on the dish vertex, perpendicular to the optical axis,
  of 1.2 times the dish radius; photons start 1 m above the highest optical element.

## Document

| Key | Content |
|---|---|
| `schema` | Optical-model identifier (`obdeect.optical-model`) |
| `sha256` | Hash of the document excluding the `sha256` field |
| `provenance`, `notes` | Parameter versions, file hashes, seed, zenith angle; compiler notes |
| `sampling` | Star-light disk: `disk_radius_m`, `disk_z_m`, `start_z_m` |
| `optics.primary`, `optics.secondary` | `facets` or an `asphere` with `segments`; `reflectivity` table, `scatter`, optional `degradation` map; facets and segments may override reflectivity and scatter |
| `optics.focal_surface` | Plane or asphere |
| `optics.obscurers` | Cylinders, polyhedra, plates, frusta, each on the legs `incoming`, `after_primary` or `after_secondary` |
| `optics.telescope_transmission` | t₀ (`on_axis`), a (`amplitude`), s (`angular_scale_rad`), p (`power`), q (`outer_power`) of T(θ) ([physics](physics.md#optical-responses)) |
| `optics.propagation_group_index` | Group index of air for the flight time |
| `optics.camera_transmission` | Constant in (0, 1], only if different from 1 |
| `optics.axes_offset_m` | Optical origin relative to the rotation axes (below) |

- **Alignments.** Mirrors, asphere segments and the focal surface may have
  `alignment = {"translation_m": [dx, dy, dz], "rotation_xyz_deg": [rx, ry, rz]}`: an active rotation
  (x, then y, then z) about the telescope origin (mirror), the nominal vertex (focal surface) or
  the segment centre, then a translation in the telescope frame.
- **Surface errors.** Facets and segments may have `zernike_noll_4_11_m` (RMS-normalised Zernike
  coefficients Z4–Z11 in m, local tangent frame; polygonal segments need `diameter_m`) and a
  `residual_map` (height map on a regular x–y grid, bicubic).
- **In-telescope path.** Segmented primaries store the dish vertex `vertex_z_m`, used for the
  [atmospheric path inside the telescope](../propagation/extinction.md#in-telescope-path).

## Compiling from simulation models

`obdeect ray-tracing compile` and `optical_model_from_simulation_models` read the
[simulation-model](https://gitlab.cta-observatory.org/cta-science/simulations/simulation-model/simulation-models)
parameters of a telescope; this importer is the only code that knows their names.

| Input | Content |
|---|---|
| `--simulation-models` | Checkout of the [simulation-models repository](https://gitlab.cta-observatory.org/cta-science/simulations/simulation-model/simulation-models) |
| `--model` | Telescope model name |
| `--version` | Production version of the parameters |
| `--seed` | Realisation of the random mirror alignment and focal-length errors |
| `--zenith-deg` | Zenith angle for zenith-dependent parameters (optional) |

The same inputs always give the same document and `sha256`.

```sh
obdeect ray-tracing compile --simulation-models ../simulation-models --model LSTN-01 \
    --version 7.0.0 --zenith-deg 20 --seed 1 --output lst.json
obdeect ray-tracing trace --model lst.json --seed 2 --photons 100000 --field-deg 0.5 0
```

```python
from obdeect.ray_tracing import optical_model_from_simulation_models

model = optical_model_from_simulation_models(
    "../simulation-models", "LSTN-01", "7.0.0", configuration_seed=1, zenith_deg=20.0
)
model.save("lst.json")
print(model.sha256)
```

A model without a site needs `--propagation-group-index`. The treatment of a camera window is
set with `--camera-window` (rules below):

```sh
obdeect ray-tracing compile --simulation-models ../simulation-models --model TELESCOPE \
    --version 7.0.0 --seed 1 --propagation-group-index 1.0002 --camera-window flat \
    --output telescope.json
```

Rules of the importer:

- The group index of air comes from the site atmosphere at the observation level; a telescope
  without a site needs `--propagation-group-index`.
- Parameters without a neutral default (`mirror_class`, `camera_body_shape`,
  `dish_shape_length`) are required.
- A camera window (`camera_window_parameters`, `camera_window_refractive_index`,
  `camera_window_transmittance`) and `camera_filter` describe the same element. With
  `camera_window_parameters`, the window is traced by default and `camera_filter` does not apply.
  `--camera-window flat` leaves the window out of the trace; the camera then applies
  `camera_filter`. Without window parameters, `camera_filter` applies.

### Telescope structure

`telescope_structure` is an ECSV table in metres, in the frame of the mirror list (z = 0 at the
dish vertex), one row per element:

| `shape` | Columns |
|---|---|
| `cylinder` | Axis end points `x1 y1 z1`, `x2 y2 z2`, `diameter` |
| `convex_polyhedron` | At least four corners `x1 y1 z1`, … (solid convex hull) |

Text columns `id`, `group` (optional) and `shape`; unused columns are `nan`. With a structure
table, the telescope transmission is not applied.

### Axes offset

The `axes_offsets` record gives the horizontal offset O between the azimuth and altitude axes and
the offset T between the altitude axis and the optical axis. At zenith angle θ the compiler
stores `axes_offset_m = (O cos θ − T, 0, O sin θ)`. Only `trace_bunches` applies it.

## Tracing rules

| Surface | Reflecting side | Hit from the other side |
| --- | --- | --- |
| Primary (facets, asphere) | Facing the sky | Blocked (back face) |
| Secondary (asphere) | Facing the primary | Blocked (back face) |
| Focal surface | Receiving side: towards the primary (single mirror), towards the secondary (dual mirror) | Passed |

- Legs: `incoming` until the first reflection, then `after_primary` or `after_secondary`. The
  first obscurer of the current leg nearer than the surface hit blocks the photon; light from
  below meets the obscurers of every leg before its first reflection.
- After the last mirror, a focal-surface hit from either side is detected. Before it, an asphere
  focal surface detects light from its receiving side within `outer_radius_m`; a plane focal
  surface gives `direct_focal`.
- At most 16 reflections, each with the reflectivity at its incidence angle, degradation and
  scattering. The first reflection on each mirror is recorded in the `primary_*` and
  `secondary_*` outputs.
