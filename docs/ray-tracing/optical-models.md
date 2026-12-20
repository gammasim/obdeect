# Optical models

An optical model is the compiled, immutable description of one telescope's optics: one JSON
document with `"schema": "obdeect.optical-model"` and `"schema_version": "0.1.0"`; readers reject
other major versions.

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
| `schema_version` | Schema version written by the compiler (`0.1.0`) |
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

## Migration from optical-model v2

The reader rejects older JSON documents with `"format": "obdeect.optical-model.v2"`.
To reproduce the telescope configuration, rerun [the compile command](simulation.md)
with the original simulation-model revision, telescope, configuration seed, zenith angle
and other compiler options. The compiler writes the new schema fields, serializes optical
element placements under `alignment` and recomputes `sha256`. Editing the header alone
leaves the old structure and an invalid hash.

## Compiling from simulation models

`obdeect ray-tracing compile` and `optical_model_from_simulation_models` read the simulation-model
parameters of a telescope; this importer is the only code that knows their names.

- The group index of air comes from the site atmosphere at the observation level; a telescope
  without a site needs `--propagation-group-index`.
- Parameters without a neutral default (`mirror_class`, `camera_body_shape`,
  `dish_shape_length`) are required.
- The camera window parameters (`camera_window_parameters`, `camera_window_refractive_index`,
  `camera_window_transmittance`) require the choice `--camera-window flat` or `sphere`; `sphere`
  requires `camera_filter = none`, so that the window transmission is not counted twice.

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
