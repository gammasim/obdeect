# Optical models

## Frames and units

Lengths are metres; angles are degrees unless named `_rad`. In the telescope frame,
+z points along the optical axis towards the sky, and the dish vertex is at
z = -`mirror_offset`. The x and y axes follow the mirror-list coordinates; when the
telescope points above the horizon, x points down.

`star_photons` samples a disk centred on the dish vertex, perpendicular to the optical
axis, with radius 1.2 times the dish radius. `sampling_area_m2` is its area. The distance
of a point source is measured from the disk centre. Star photons start on a plane `start_z_m`,
1 m above the highest optical element: the larger of the vertex and facet heights used before,
and the bound of the optics (asphere rims and obscurer walls included, as `trace_bunches` checks
its input planes). Light is unchanged by the start height; the photon times are referenced to
the start plane.

## File format

An optical model (`obdeect.optical-model.v2`) is one JSON document:

- `format`, `sha256` (of the document without it), `provenance` (parameter versions,
  file hashes, seed, zenith angle, structure flag; its keys `configuration_seed`, `zenith_deg`,
  `structure`, `parameters` and `files_sha256` belong to the compiler, with `instrument`, `model_version`,
  `design`, `site`, `site_parameters` and `site_files_sha256`), `notes`;
- `sampling`: the star-light disk (`disk_radius_m` > 0, `disk_z_m`, `start_z_m`);
- `optics`: `primary`, optional `secondary` (each `facets` or an `asphere` with
  `segments`, a `reflectivity` table, `scatter`, optional `degradation` map; a facet or segment may
  include `reflectivity` and `scatter` objects using the same formats as the mirror. Each omitted
  field inherits the mirror value; facets may store the
  dish vertex `vertex_z_m` = -`mirror_offset` in metres, written by the compiler for segmented
  primaries and used for the in-telescope path, see [](../propagation/propagation.md)),
  `focal_surface` (plane or asphere), `obscurers` (cylinder, polyhedron, plate, frustum;
  acting on the legs `incoming`, `after_primary`, `after_secondary`),
  `telescope_transmission`, `propagation_group_index`, and optional `camera_transmission` (a
  constant in (0, 1], present only when it differs from 1) and `axes_offset_m`.

An optical mirror or focal surface may include the same `pose` object. A mirror pose moves all its
facets, or its asphere and segments, together. A focal pose moves its plane or asphere. An asphere
segment may include `pose`: `{"translation_m": [dx, dy, dz],
"rotation_xyz_deg": [rx, ry, rz]}`. The rotation is active XYZ (applied x, then y, then z)
in the telescope frame. It is about the telescope origin for a mirror, the nominal plane centre or
asphere vertex for a focal surface, and the nominal segment centre for a segment. Translation is in
telescope-frame metres. Both fields are required when `pose` is present. A segment pose moves the
segment surface and its aperture together.

The C++ loader accepts either a structured JSON-compatible Python object or JSON text. It accepts
only known keys, checks every value and reports the path of the first error. Surface and obscurer
ids are unique. The `sampling`, `provenance` and `notes` blocks are validated too.

Facets and segments may include `zernike_noll_4_11_m`: eight RMS-normalized surface-height
coefficients in metres, ordered Noll Z4 through Z11 in the element's local tangent frame.
Polygon and annular-sector segments require `diameter_m` for Zernike normalization.
Facets and segments may also include `residual_map` with uniformly spaced increasing `x_m` and `y_m` axes and a
`values_m` table (rows by y, columns by x); the clamped bicubic height and its analytic gradient
perturb the nominal surface.
Intersections and normals use the same perturbed sag; omitted terms are zero. An intersection
that cannot be resolved safely reports numerical failure, including some near segment boundaries.

Text is checked against `sha256`: `load_model(text)` compares the entry with the canonical hash
(see `obdeect/ray_tracing/model_hash.hpp`), and so does the Python loader (`OpticalModel`, through
`obdeect.ray_tracing.hashing`). A structured object has no canonical text in C++, so the Python
caller checks it. The text parser and the canonical hash accept the same documents: the four JSON
white-space characters, `\uXXXX` escapes (surrogate pairs decoded, lone surrogates rejected) and a
nesting depth of 64.

## Compiling from resolved model bundles

`obdeect.ray_tracing.importers.bundle` is the only code that knows the canonical parameter paths
and how they map to the optical model. It reads a resolved bundle (`ctao.simulation-model.resolved`,
format version 1.x: `model.json` and the ECSV assets it names) with `obdeect.stream.model_bundle`,
the reader shared with the camera component. A telescope compile takes:

- the telescope bundle (`telescope.*`);
- its site bundle (`OBS-North` or `OBS-South`), which gives the air group index at the observation
  level from the atmospheric profile, unless `propagation_group_index` is given explicitly;
- `configuration_seed` and, for the zenith-dependent terms, `zenith_deg`.

Without a site bundle, `propagation_group_index` is required.

The camera window is read from the bundle. `telescope.camera.entrance.window.type` selects one
branch and the other must be absent. With `traced`, the window is compiled into `camera_window`
from `telescope.camera.entrance.window.traced.geometry` (`shape` `flat` or `sphere`; `thickness`,
`aperture_diameter`, `outer_diameter` and `flange_offset` in m; `radius_of_curvature` for a sphere
only) and the tables `traced.refractive_index` (1-D, n >= 1) and `traced.internal_transmittance`
(1-D, normal incidence). The window is placed at its flange offset in front of the focal surface;
its id follows the focal surface and the mirror surfaces. With `filter`, no window is traced: the
camera applies `telescope.camera.entrance.window.filter.transmission` (see [Camera](../camera/model.md)).

Quantities are read with their units (lengths in m, cm, mm or km; angles in deg or rad). Tables are read by
their ECSV column names and declared units; a table or quantity without a declared unit is rejected.
Rigid-body pose offsets must be zero: the canonical pivot is the element vertex, the optical model
pivots about the telescope origin, and the conversion is not implemented. A degradation map is
rejected until bundles carry one. Facet ids are row numbers of the mirror list.

The provenance lists the canonical paths of the telescope and site parameters with their versions,
and the sha256 of every asset the compiler read.

### Simulator conventions

The Bypass_Optics route of the simtools shower chain takes the telescope transmission with
`normalise_transmission=False`. In that route, sim_telarray evaluates the atmospheric airmass of
each bunch from its camera-frame direction, not from its sky direction. The route therefore
multiplies each weight by the ratio of the native transmission to the transmission sim_telarray
applies, computed with sim_telarray's formula at the ground airmass and at the bypass airmass.
sim_telarray then applies the rest (bypass transmission and quantum efficiency), and the total
equals the native chain. Cross-tool comparisons are in
[obdeect-validation](https://github.com/gammasim/obdeect-validation).

## Axes offset

Some telescopes have the optical origin displaced from the rotation axes. The canonical
`telescope.positioner.axes_offsets` record gives the horizontal offset between the azimuth and
altitude axes (`azimuth_to_elevation`), then the altitude-to-optical-axis offset
(`elevation_to_optical`), each with its length unit.

The compiler stores the offset in the telescope frame, in metres, as
`optics.axes_offset_m` = [x, y, z]. The key is written only when the offset is non-zero,
and needs the compilation zenith angle. For components `(O, T)` and zenith `theta`, the
offset is `(O cos(theta) - T, 0, O sin(theta))`. The loader requires three numbers.

Only `trace_bunches` applies the offset (see [Air-shower photons](air-shower-photons.md#input-plane)).
`trace`, `star_photons` and the emitter paths do not use it.

For mirrors, obscurers and the telescope-structure table, see
[Optical elements](optical-elements.md).

## Telescope transmission

The direction-dependent telescope transmission is

$$T(\theta) = \frac{t_0}{\left(1 + a\,(\sin\theta / s)^{p}\right)^{q}}$$

- $t_0$ (`on_axis`, in (0, 1]): transmission on the optical axis.
- $a$ (`amplitude`, >= 0): strength of the angular term. With $a = 0$, T is the constant $t_0$.
- $s$ (`angular_scale_rad`, > 0): scale of the angular term; the term equals $a$ at $\sin\theta = s$.
- $p$ (`power`, > 0; default 2): exponent of the angular term.
- $q$ (`outer_power`, >= 0; default 1): exponent of the whole denominator. Dual-mirror models use 1.

$\theta$ is the angle between the optical axis (telescope +z) and the direction of the photon
at detection, in the telescope frame, so $\sin\theta$ is the length of its transverse part.
The trace multiplies each detected photon that did not start inside the telescope by $T(\theta)$.
Photons that start inside the telescope (see [Light sources](light-sources.md)) do not receive it.
The camera transmission is a separate constant factor (see [Photon streams](photon-stream.md#efficiency-status)).

## Reflecting sides and photons from below

The tracer follows every photon through one loop: after each reflection it
searches the surfaces again until the photon is detected, absorbed or escapes. Photons from
above (downward, the usual case) meet the primary on its reflecting face first; photons from
below (upward, `cz > 0` in the input frame) meet the back of the primary and, if the light passes
the primary's hole, the reflecting face of the secondary. The side of a hit follows from the
surface normal the tracer returns:

| Surface | Normal returned by the tracer | Reflecting side | Hit from the other side |
| --- | --- | --- | --- |
| Primary facets | towards the reflecting side | the normal side: `n . d < 0` | blocked (back face) |
| Primary asphere | `+z` | above (`n . d < 0`) | blocked (back face) |
| Secondary asphere | `+z` (a graph surface) | below, facing the primary (`n . d > 0`) | blocked (back face) |
| Focal surface | `+z` | the receiving side (below for a single mirror, above for a dual mirror; see below) | passed (see below) |

The secondary is an asphere whose sag is reversed: its reflecting face looks down, against the
normal. The reflected direction does not depend on the side.

### Focal surface

The focal surface detects light on its receiving side: the side that the light of the sequence
arrives from. For a single mirror the light leaves the primary upwards, so the receiving side is
the lower one; for a dual mirror the light leaves the secondary downwards, and the focal surface
lies below the secondary, so the receiving side is the upper one. The output is written in the
camera frame, the telescope frame translated along z without rotation, so a dual mirror's photons
have cz < 0 (they travel towards the camera plane).

- On the leg after the last mirror (the final leg), a hit from either side is detected: the
  sequential path, unchanged.
- On any other leg (before the last mirror, including light from below before any reflection),
  an asphere focal surface is detected inside its extent (`outer_radius_m`) from its receiving
  side. A plane focal surface has no extent: a hit from its receiving side is `direct_focal`, a
  counted loss. A hit from the other side is passed: it is not a surface the light meets, and the
  camera body shadows it (obscurers on the legs; for a dual mirror the camera back plate on the
  after-primary leg).

The model has no fiducial radius. A plane focal surface is unbounded; the camera body obscurers
(`telescope.camera.body` diameter and depth) give it a lateral extent only as shadows, not as a
detection area. The asphere's outer radius is the only lateral extent of a focal surface.

### Loop rules

- Obscurers: those of the current leg, the first one nearer than the surface hit blocks the photon
  (ties go to the surfaces: primary, secondary, focal surface, then obscurers). Light from below
  meets the obscurers of every leg before its first reflection, as it crosses them all on its way
  up. Direct photons start on the final leg and meet its obscurers. The secondary is tested on
  the incoming leg only where it blocks the sky (`secondary_blocks_incoming`) or the photon comes
  from below.
- Legs: `incoming` until the first reflection, then `after_primary` or `after_secondary` after the
  last reflection on that mirror.
- A photon with no reflection yet that meets nothing is `missed_primary`; after a reflection on the
  primary of a dual mirror, `missed_secondary`; otherwise `missed_focal_surface`.
- Reflections are limited to 16 (`kMaxReflections`); a photon that would reflect again ends as
  `bounce_limit` on that mirror.
- A reflection keeps the mirror's reflectivity (at the incidence angle), degradation and scatter.
  The first reflection on each mirror draws its random numbers from `primary_scatter` and
  `secondary_scatter`; later reflections use `reflection_stream(k)`, k their reflection number.
  The output `primary_*` and `secondary_*` columns record the first hit on each mirror;
  `reflections` counts all reflections.

Status values (`STATUS_NAMES`, in this order): `detected`, `missed_primary`, `missed_secondary`,
`missed_focal_surface`, `blocked`, `invalid_input`, `numerical_failure`, `non_sequential`,
`direct_focal`, `bounce_limit`. `non_sequential` is not produced: the reflecting face of the
secondary is traced on. The value is reserved to keep the numbering stable. `direct_focal` is
produced only for a plane focal surface (no extent) hit from its receiving side before the last
mirror. Every status but `detected` has weight zero.
