# Optical elements

The model describes the surfaces a photon can meet, their responses, and the focal
surface where tracing ends.

## Reflecting elements

Mirrors redirect photons by specular reflection. Reflectivity and degradation change
their weights; scattering perturbs the reflected direction.

**Segmented dishes** (`mirror_class` 0): mirror centres from `mirror_list`, on the dish
shape (`parabolic_dish`, `dish_shape_length`) unless a z is given. Each mirror is a
sphere. Its focal length is the catalogue value or, if zero, the automatic prescription
(distance to the focus or `mirror_focal_length`), with `random_focal_length` errors
(clipped Gaussian or uniform). `mirror_f_scale` multiplies the nominal focal length of every
mirror, whatever its source (the scale is applied before the random error). This deliberately
differs from sim_telarray, which ignores `mirror_f_scale` for mirrors from a mirror list.
Alignment follows `mirror_align_random_distance`,
`_horizontal` and `_vertical`, with zenith-dependent widths
`sqrt(r0² + d0²(cos θ - cos θ0)² + e0²(sin θ - sin θ0)²)` at the telescope zenith θ.
Mirror apertures: circle, hexagon (both orientations), square.

**Dual-mirror telescopes** (`mirror_class` 2): even polynomial surfaces for primary,
secondary and focal surface (`*_parameters`, optional `*_ref_radius`). The secondary's
input frame is rotated by π about y. Apertures come from diameters and holes, and
segmentation (`*_segmentation`) gives gaps between segments. Segments are traced at their
design positions.

## Refracting elements

An optional camera window can be traced as a flat plate or spherical shell. The tracer
refracts rays at both surfaces with Snell's law, applies Fresnel transmission at each
surface, and counts reflected photons as lost. Bulk transmittance is
`tau(lambda)^(L/t)`, where `L` is the path through the window and `t` its thickness
(`thickness`); `tau` is `camera_window_transmittance`, the transmittance
at normal incidence of the full window thickness `t` (no Fresnel loss, not per unit length);
flight time through the window uses its dispersive group index. Both window tables are
wavelength-only: a table with an incidence-angle column is rejected rather than ignored.
With `opaque_rim` true (the default), rays between the aperture and outer radius are
absorbed and recorded as `blocked_camera_window`. With it false, the flat or spherical
surface extends to the outer radius; this approximates any differently shaped transition
or flange. With `flat_rim` true (sphere only), the ring between the aperture and outer radius is instead a
transparent flat plate perpendicular to the axis. Its faces meet the faces of the spherical cap
at the aperture radius, so the window is closed without a step; the ring is therefore
thicker than `thickness` by the difference of the sags of the two spheres (5.31 mm for the
5 mm LST window). It refracts and absorbs like the cap. The fillet between cap and flange is
not modelled (the surface turns from the cap slope to flat at the aperture radius), and
`opaque_rim` must not be set. A photon that enters the ring and leaves through the glass edge at
the outer radius is lost as `blocked_camera_window`; light outside the outer radius is
unaffected. Total internal reflection has the `camera_window_total_reflection` status.

An optional constant `camera_transmission` is applied separately to every photon.

A traced window cannot be combined with a nonidentity mirror, segment or focal-surface pose.

Configure the window with `camera_window_parameters`,
`camera_window_refractive_index` and `camera_window_transmittance`. A model with
these records must state how the window is treated; there is no default. Each length in
`camera_window_parameters` is a `{"value": ..., "unit": ...}` object with unit `mm`, `cm` or `m`.
The refractive-index table may have a single row, which means a constant index at all
wavelengths; the transmittance table needs at least two. Choose with
`obdeect ray-tracing compile --camera-window` (`camera_window` in `optical_model_from_records`
and `optical_model_from_simulation_models`):

- `flat`: the flat-window approximation. The window is not traced; `camera_filter` holds its
  transmission downstream, applied by the camera as a function of wavelength and incidence
  angle (on the pixel normal or the camera axis). Refraction, the focus and lateral shifts and
  the extra flight time are not modelled, and for a curved window the angle to the camera axis
  is not the incidence angle on the glass. The compiler records the choice in the provenance
  and a note.
- `sphere`: the window is traced from its records. `camera_filter` must then be `none`,
  otherwise compiling fails, because the window transmission would be counted twice. Traced
  windows support single- and dual-mirror telescopes.

Refraction in air is omitted. The model's `propagation_group_index` sets photon flight times
outside the window; it does not bend rays. See [Scope and limitations](limitations.md).

## Obscuring elements

Obscurers block light on the legs `incoming`, `after_primary` and `after_secondary`. They
include camera bodies, secondary shadows, baffles and telescope structure. A blocked photon
records the obscurer's id as its `terminal_surface`.

- Camera body (`camera_body_diameter`, `_shape`, `camera_depth`): incoming photons are
  tested on the camera front and back planes (single mirror). Rays between primary and
  secondary are tested on the camera back plate and an open side wall (dual mirror).
- `secondary_mirror_shadow_diameter`/`_offset`: a plate tested by incoming light, or the
  secondary itself if no diameter is given.
- `secondary_mirror_baffle` (z1, z2, R1, wall thickness, R2): open cylinder or cone wall
  with annular end faces on the incoming and after-primary legs. A thickness not below R1
  is read as the outer radius.

### Telescope structure

If a telescope model has the parameter `telescope_structure`, the shadows of its structure
(masts, quadrupods, dish frame) are traced on all legs. Then `telescope_transmission` is not
applied: the geometry replaces the parameterised shadowing. The camera body shadow stays.

The table is ECSV in metres, in the `primary_mirror_frame` (the frame of `mirror_list`,
z = 0 at the dish vertex), one row per element:

- `cylinder`: axis end points `x1 y1 z1`, `x2 y2 z2` and `diameter`;
- `convex_polyhedron`: corner points `x1 y1 z1`, `x2 y2 z2`, ... (at least four); the
  element is the solid convex hull of its corners.

Columns `id`, `group` (optional) and `shape` are text. A row leaves unused columns as `nan`;
unused points come last.

Which elements shade the light is shown by `OpticalModel.obscurer_hits` and
`obdeect ray-tracing obscurers` (see [Shadowing](shadowing.md)).

## Focal surface

The focal surface records arriving photons and ends the optical trace.

- Single-mirror telescopes: focal plane at `focal_length + focus_offset - mirror_offset`.
  The zenith terms of `focus_offset` apply only if both are non-zero.
- Dual-mirror telescopes: the focal surface polynomial, with `outer_radius_m` as its extent.

A focal surface detects light on its receiving side (see
[Optical models](optical-models.md#focal-surface)); a plane has no extent, an asphere has its
outer radius.

## Optical responses

`mirror_reflectivity` (wavelength and optionally incidence angle, resampled on a 1 nm grid),
`mirror_degraded_reflection`, the secondary's own tables, `telescope_transmission` (angular
parametrisation, method and outer power), and spatial degradation maps.
