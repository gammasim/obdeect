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

## Compiling from resolved model bundles

`obdeect ray-tracing compile` and `optical_model_from_bundle` read a resolved model bundle
(`simulation-model.resolved`, format version 1.x: `model.json` and the ECSV assets it names, written
by simtools) with `obdeect.stream.model_bundle`, the reader shared with the camera component.
`obdeect.ray_tracing.importers.bundle` is the only code that knows the canonical parameter paths.

| Input | Content |
|---|---|
| `--bundle` | Resolved bundle of the telescope (`telescope.*`) |
| `--site-bundle` | Resolved bundle of its site: the air group index at the observation level, from the atmospheric profile |
| `--propagation-group-index` | Air group index, required without a site bundle |
| `--seed` | Realisation of the random mirror alignment and focal-length errors |
| `--zenith-deg` | Zenith angle for zenith-dependent parameters (optional) |

The same inputs always give the same document and `sha256`.

```sh
obdeect ray-tracing compile --bundle bundles/8.0.0/LSTN-01 --site-bundle bundles/8.0.0/OBS-North \
    --zenith-deg 20 --seed 1 --output lst.json
obdeect ray-tracing trace --model lst.json --seed 2 --photons 100000 --field-deg 0.5 0
```

```python
from obdeect.ray_tracing import optical_model_from_bundle

model = optical_model_from_bundle(
    "bundles/8.0.0/LSTN-01", "bundles/8.0.0/OBS-North", configuration_seed=1, zenith_deg=20.0
)
model.save("lst.json")
print(model.sha256)
```

Rules of the importer:

- Quantities are read with their units (lengths in m, cm, mm or km; angles in deg or rad).
  Tables are read by their ECSV column names and declared units; a table or quantity without a
  declared unit is rejected.
- The camera window is read from the bundle. `telescope.camera.window.model` selects the branch
  that applies; records of the other branch are ignored. With `traced`, the window is compiled
  into `camera_window` from `telescope.camera.window.traced.geometry` (`shape` `flat` or
  `sphere`; `thickness`, `aperture_diameter`, `outer_diameter` and `flange_offset`;
  `radius_of_curvature` for a sphere only) and the tables `traced.refractive_index` (n >= 1) and
  `traced.internal_transmittance` (normal incidence). It is placed at its flange offset in front
  of the focal surface. With `filter`, no window is traced: the camera applies
  `telescope.camera.window.filter.transmission` (see [Camera](../camera/model.md)).
- Rigid-body pose offsets must be zero: the canonical pivot is the element vertex, the optical
  model pivots about the telescope origin, and the conversion is not implemented. A degradation
  map is rejected until bundles carry one. Facet ids are row numbers of the mirror list.
- The provenance lists the canonical paths of the telescope and site parameters with their
  versions, and the sha256 of every asset the compiler read.

### Telescope structure

`telescope.optics.shadowing.structure_geometry` is an ECSV table in metres, in the frame of the
mirror list (z = 0 at the dish vertex), one row per element:

| `shape` | Columns |
|---|---|
| `cylinder` | Axis end points `x1 y1 z1`, `x2 y2 z2`, `diameter` |
| `convex_polyhedron` | At least four corners `x1 y1 z1`, … (solid convex hull) |

Text columns `id`, `group` (optional) and `shape`; unused columns are `nan`. With a structure
table, the telescope transmission is not applied.

### Axes offset

The `telescope.positioner.axes_offsets` record gives the horizontal offset O between the azimuth
and altitude axes (`azimuth_to_elevation`) and the offset T between the altitude axis and the
optical axis (`elevation_to_optical`). At zenith angle θ the compiler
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
