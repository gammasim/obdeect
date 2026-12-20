# Light sources

Choose a source by the light path you study. The package samples stars and point
sources, calibration emitters, and external air-shower photons.

| Source | Typical use | Interface |
| --- | --- | --- |
| Star at infinity | Point-spread function, effective area, off-axis response | `star_photons` |
| Point source at finite distance | Focus and distance-dependent imaging | `star_photons(distance_m=...)` |
| Flasher | Direct illumination of the camera | `emitter_photons`, then `trace(direct=True)` |
| Illuminator | External calibration light passing through the mirrors | `emitter_photons`, then `trace` |
| Air-shower photon bunches | Cherenkov light from an external shower simulation | `trace_bunches` |

## Stars and finite-distance point sources

`star_photons` samples the entrance disk. At infinity, rays are parallel; at a finite
distance, their directions follow the point source. `towards_source` points to the source
in the telescope frame. `distance_m` is measured from the dish vertex.

```python
# On-axis star at infinity (the default).
photons = model.star_photons(100_000, seed=2, wavelength_nm=400.0)

# On-axis point source 10 km from the dish vertex.
photons = model.star_photons(100_000, seed=2, distance_m=10_000.0)
arrivals = model.trace(photons, seed=2)
```

The photons are sampled on a disk perpendicular to the optical axis. `summary` reports two
effective areas: `effective_area_axis_plane_m2`, the area projected on that plane, and
`effective_area_source_plane_m2`, the area perpendicular to the incoming direction (the usual
definition for flux calibration). They differ by $\cos\alpha$ for a source at field angle
$\alpha$ (0.985 at 10 degrees); pass `field_angle_deg` to `summary` (the command line does it
from `--field-deg`), otherwise the field angle is 0 and the two are equal.
A finite-distance source gives every photon weight 1 and does not include the
$1/r^2$ fluence variation across the disk, a relative effect of order $(R/d)^2$ for a disk of
radius $R$ at distance $d$ (about 1 % at 150 m for $R$ = 15 m); it is negligible for stars.

Use `towards_source` for an off-axis source. On the command line, use
`obdeect ray-tracing trace --field-deg X Y` and optionally `--distance-m`.
This sampler fixes the number of incident photons; it does not model an emitter's
luminosity or pulse shape.

## Flashers and illuminators

Both use a point emitter with a position, wavelength, angular intensity profile and
optional pulse shape. `emitted` is the mean number of photons emitted into all directions.
Sampling targets a disk and uses photon weights for the illumination; it does not generate
every emitted photon.

For a Gaussian spectrum, set `wavelength_fwhm_nm` with `wavelength_nm` as its peak.
The sampler linearly interpolates 241 nodes spanning six standard deviations on each
side. Zero width uses the fixed wavelength. Alternatively, supply a tabulated
`spectrum`; it cannot be combined with a nonzero Gaussian width.

A **flasher** illuminates the camera directly from inside the telescope. Set the target
disk at the camera and trace with `direct=True`: obscurers are tested, but mirrors and
telescope transmission are bypassed.

An **illuminator** shines onto the telescope from outside. Target the entrance disk (the
default) and use the normal mirror path. For bright pulses, `trace_emitter` or
`trace_emitter_blocks` generates and traces photons in blocks.

Example: a flasher with an 11-degree cone and a 2.5 ns flat pulse:

```python
camera = model.focal_surface_z_m
photons = model.emitter_photons(
    1e6,  # photons emitted into 4 pi
    seed=3,
    position_m=(0.2, 0.2, camera - 16.5),  # telescope frame
    intensity=([0.0, 11.0, 11.0001], [1.0, 1.0, 0.0]),  # 11 deg filled cone
    pulse=([-1.25, 1.25], [1.0, 1.0]),  # 2.5 ns flat pulse
    wavelength_nm=385.0,
    disk=((0.0, 0.0, camera), (0.0, 0.0, 1.0), 1.2),  # the camera
)
arrivals = model.trace(photons, seed=3, direct=True)
```

`intensity` is a pair `(angles_deg, values)` for an axisymmetric profile, or a triple
`(theta_x_deg, theta_y_deg, value)` for a two-dimensional table. In the table, the emission
direction is `normalise(axis + tan(theta_x) e_x + tan(theta_y) e_y)` in the beam frame of `axis`:
`e_x = normalise(h x axis)` with `h = y` (`h = x` when `|axis_y| >= 0.9`) and `e_y = axis x e_x`;
for the z axis, `e_x = x` and `e_y = y`. The offsets are strictly increasing within (-80, 80) deg,
`value[j, i]` is the non-negative intensity per solid angle at `(theta_x_deg[i], theta_y_deg[j])`,
bilinear between the nodes and zero outside the grid. The mean number of emitted photons uses the
solid-angle integral of the table, evaluated with a Gauss-Legendre rule on subcells of at most one
degree (relative accuracy 1e-9 for a constant table up to 79 deg). The intensity is relative: it is
scaled to a peak of one, so every positive scale gives the same photons. Directions at 90 deg or
more from the axis have zero intensity.

The candidate count is Poisson distributed and weights lie in [0, 1]. Keeping each
candidate with the probability of its weight gives the photons crossing the target disk;
the sum of weights estimates their mean number.

`trace_emitter_blocks` (and `trace_emitter`) return the telescope frame by default. With
`frame="camera"` they return the camera frame of [](../stream/format.md#camera-frame-convention),
as trace-stream writes it: the photon stays at its hit on the focal surface (it is not moved
to the vertex plane, and its time is kept). The camera frame is the telescope frame translated
along z, so the direction is not rotated for either mirror class. The position z is the hit
height relative to `focal_surface_z_m` (0 for a flat focal surface, the sag for a curved one).
The translation is `camera_frame` (`_core`), the function trace-stream uses, so both give the same
camera-frame photons.

## Photons from below

Photons may move up as well as down. `towards_source` may have any nonzero z component: a
source below the telescope (`towards_source` with negative z) gives upward photons, which
start on the input plane below the optics.

`star_photons` starts such photons on a plane a margin below the lowest optic. Bunches from
`trace_bunches` with cz > 0 start on the lower input plane, which lies a margin of 1 m below
every obscurer (any leg) and every mirror (primary and secondary) along the telescope axis.

Every photon goes through the same loop, whatever its direction (see
[Optical models](optical-models.md#reflecting-sides-and-photons-from-below)). The branch that
an input takes follows the direction in the telescope frame: a photon whose traced direction
has z >= 0 starts from below, whatever the sign of cz in the input frame. For a telescope at a
large zenith angle, a ground-frame photon with cz < 0 can move up in the telescope frame; it
arrives from behind the dish and is blocked by its back.

`trace` and `trace_bunches` report the outcome of each photon after its last interaction:

- an obscurer, or the back face of a mirror: `blocked`, with the surface recorded;
- the reflecting face of a mirror: reflected and traced on (the photon may be detected after
  several reflections, up to 16: `bounce_limit`);
- the focal surface on its receiving side: `detected` for an asphere within its extent;
  a plane focal surface gives `direct_focal` (a counted loss: it has no extent);
- nothing: `missed_primary`, `missed_secondary` or `missed_focal_surface`.

A photon that moves horizontally (zero component along the axis of its input plane) has no plane
to start on and is rejected with an error.

## Sphere rows

In a sphere run (see [Photon stream](photon-stream.md#input-frames)) each ground-frame row is a
start point inside or on the telescope sphere, and it is traced from that point: its position is
transformed into the telescope frame as a point (rotation, then the axes offset), with its own z.
Its time is the row's time at that point. Nothing is moved to an input plane, so the plane checks
do not apply to these rows.

Every row is traced by the same loop as the photons of a plane run; the start point is the row point.
A horizontal ground row (cz = 0) on a tilted telescope has traced z = R d_z.

The tracer looks ahead from the start point only. A photon that starts between the primary and the
focal surface and moves towards the primary is reflected by it and traced on; one that moves
towards a plane focal surface reaches it from its receiving side (`direct_focal`), and one that
moves towards an asphere focal surface is detected inside its extent. Obscurers behind the start
point are not met, which is correct for a start point inside the telescope.

For the same photons, the sphere row of each downward photon is the entry point of its line into
the sphere, and the tracer gives the same detected photons as the plane run (checked in
[ray-tracing tests](VALIDATION.md)).

Times differ slightly between the two representations. A plane row is moved from the ground
plane to the input plane at the vacuum speed of light ($t + s\,|d|/c$, $s$ signed) and is then
traced with the model's `propagation_group_index` $n_g$; a sphere row is traced with $n_g$ from
its entry point. For the same photon the detected times therefore differ by
$(n_g - 1)\,\Delta s / c$, with $\Delta s$ the signed distance along the ray between the sphere
entry point and the plane row's start point on the input plane (about $3 \times 10^{-4}$ of that
distance at a 2 km site, so at most a few hundredths of a nanosecond).

## Air-shower photons and custom inputs

`trace_bunches` traces photon bunches from an external air-shower simulation; it does not
generate the shower. See [Shower photon bunches](batch-tracing.md#shower-photon-bunches).

For other sources, pass photon arrays to `trace`. The required fields and output arrays
are in [Python usage](python-guide.md).
