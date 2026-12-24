# Physics model

How a photon passes the telescope optics. Parameter names refer to the simulation-model
parameters from which the [optical model](optical-models.md) is compiled.

## Telescope frame

+z points along the optical axis towards the sky; the dish vertex is at z = −`mirror_offset`. The
camera frame C is the telescope frame shifted along z to the focal surface, without rotation
([camera frame](../stream/format.md#camera-frame-convention)).

::::{tab-set}

:::{tab-item} LST

```{figure} ../_static/figures/telescope_lst.png
:alt: LST mirror facets and camera housing, viewed from the sky and the side.

LSTN-01: segmented primary mirror, camera at its focus.
```

:::

:::{tab-item} MST (NectarCam)

```{figure} ../_static/figures/telescope_mst_nectarcam.png
:alt: MST with NectarCam, viewed from the sky and the side.

MSTN-01: segmented primary mirror and NectarCam housing.
```

:::

:::{tab-item} MST (FlashCam)

```{figure} ../_static/figures/telescope_mst_flashcam.png
:alt: MST with FlashCam and its support structure, viewed from the sky and the side.

MSTS-01: segmented primary mirror, FlashCam housing and telescope structure.
```

:::

:::{tab-item} SST

```{figure} ../_static/figures/telescope_sst.png
:alt: SST primary and secondary mirrors, baffle and camera, viewed from the sky and the side.

SSTS-01: dual-mirror optics with a curved focal surface.
```

:::

:::{tab-item} SCT

```{figure} ../_static/figures/telescope_sct.png
:alt: SCT primary and secondary mirrors, baffle and camera, viewed from the sky and the side.

SCTS-design: dual-mirror Schwarzschild–Couder design.
```

:::

::::

Optical layouts compiled from the simulation models, seen from the sky and from the side
(metres; [provenance](../_static/figures/telescopes-provenance.json)).

## Photon path

A photon is followed from surface to surface until it is detected, absorbed or escapes:

1. **Incoming.** The nearest of primary mirror, obscurers (camera body, secondary shadow, baffle,
   structure) and, where it shades the sky, the back of the secondary.
2. **Primary mirror.** Specular reflection, perturbed by the mirror scattering; the weight is
   multiplied by the reflectivity at the incidence angle.
3. **Secondary mirror** (dual-mirror telescopes): the same, with the obscurers between the
   mirrors.
4. **Camera window** (optional): refraction and transmission.
5. **Focal surface.** Position, direction, time and incidence angle are recorded; the trace ends
   at the camera entrance. Pixels, light guides and photodetectors belong to the
   [camera simulation](../camera/index.md).

Photons may come from below (upward light, for example scattered near the ground): they meet the
back of the primary, or the secondary through the hole of the primary. Multiple reflections are
followed, up to 16. Each lost photon records the surface and cause of its loss
([photon fates](output.md#photon-fates)).

## Mirrors

**Segmented dishes** (`mirror_class` 0). Spherical facets at the positions of `mirror_list`, on
the dish shape (parabolic or Davies–Cotton, `parabolic_dish`, `dish_shape_length`). Each facet
has its catalogue focal length (if zero, the distance to the focus or `mirror_focal_length`),
with random errors (`random_focal_length`). `mirror_f_scale` multiplies the nominal focal length of
every facet, whatever its source, before the random error; sim_telarray ignores it for facets from
a mirror list. Alignment errors (`mirror_align_random_*`) depend on the zenith angle θ
of the telescope:

$$
\sigma(\theta) = \sqrt{r_0^2 + d_0^2\,(\cos\theta - \cos\theta_0)^2
  + e_0^2\,(\sin\theta - \sin\theta_0)^2} .
$$

Facet apertures: circle, hexagon, square.

**Dual-mirror telescopes** (`mirror_class` 2). Primary, secondary and focal surface are even
polynomial surfaces (aspheres), segmented with gaps between the segments. Segments are at their
design positions; misalignment is given as explicit alignments (translation and rotation) of
mirrors and segments in the optical model.

**Surface errors** of facets and segments can be given as Zernike coefficients (Noll Z4–Z11) or
as a residual height map.

## Mirror scattering

`mirror_reflection_random_angle` gives the width σ of the random deviation per reflection, as the
sum of two Gaussian components (core and wider component with its fraction):

- **Facets**: the reflected ray is rotated by two independent Gaussian angles about the two
  tangent axes of the facet; the mean squared deviation is σ²(1 + cos² i) at incidence angle i.
- **Aspheres**: the surface slopes are perturbed by half the angles, so the reflected ray
  deviates by about σ where the surface is flat, and less on strongly tilted parts of the
  secondary.

The scattering is uncorrelated between photons, uniform over the mirror and independent of
wavelength. It describes the core of the point-spread function; a wide halo is not modelled.

## Optical responses

| Response | Dependence |
|---|---|
| Mirror reflectivity | Wavelength and incidence angle, per mirror (and per facet or segment) |
| Mirror degradation | Constant or spatial map |
| Telescope transmission | Off-axis angle θ of the detected photon (below) |
| Camera transmission | Constant |

The telescope transmission describes shadowing by the telescope structure not traced
explicitly:

$$
T(\theta) = \frac{t_0}{\bigl(1 + a\,(\sin\theta / s)^{p}\bigr)^{q}} ,
$$

with the on-axis value t₀, amplitude a, angular scale s and exponents p (default 2) and q
(default 1). It is replaced by the traced shadows when the model has a telescope-structure table.

## Obscuration

- **Camera body** (diameter, shape, depth): front and back planes for single-mirror telescopes,
  back plate and side wall between the mirrors for dual-mirror telescopes.
- **Secondary shadow**: a plate or the secondary itself.
- **Baffle** around the secondary: cylinder or cone.
- **Telescope structure** (`telescope_structure`): masts, quadrupods and dish frame as cylinders
  and convex polyhedra, traced on all legs.

## Focal surface

- Single mirror: plane at z = `focal_length + focus_offset − mirror_offset`; `focus_offset` may
  depend on the zenith angle.
- Dual mirror: polynomial surface with its outer radius.

The focal surface detects light after the last mirror. Before it, an aspheric focal surface
detects light on its receiving side within its outer radius; a plane focal surface hit on its
receiving side (light from below, for example) is a loss (`direct_focal`). Light crossing the
focal surface from the other side is shadowed by the camera body.

## Camera window

`camera_window_parameters` and `camera_filter` are two descriptions of one window. With window
parameters the window (flat plate or spherical shell) is traced by default: refraction
at both surfaces (Snell's law), Fresnel transmission at each surface, bulk transmittance
τ(λ)^(L/t) for the path L through a window of thickness t, and the flight time with the group
index of the glass. Total internal reflection and light on the opaque rim are losses. The stream
records `camera_window` as applied, and the camera then does not apply `camera_filter`. With
`--camera-window flat` the window is not traced; the camera applies `camera_filter`, the
transmission versus wavelength and incidence angle.

Size of the window effects for a flat plate of refractive index 1.49:

| Thickness t | Lateral shift at 10° / 16° / 25° | Focus shift t (1 − 1/n) | Extra delay |
| --- | --- | --- | --- |
| 3 mm | 0.17 / 0.28 / 0.46 mm | 1.0 mm | 5 ps |
| 5 mm | 0.29 / 0.47 / 0.77 mm | 1.6 mm | 8 ps |
| 10 mm | 0.58 / 0.95 / 1.5 mm | 3.3 mm | 17 ps |

Only the focus shift is relevant against a PSF (D80) of a few centimetres. `focus_offset` is
tuned to the measured PSF without a traced window; a traced window adds its focus shift to it.

## Timing

The arrival time is the start time plus the geometric path through the optics times the group
index of air (`propagation_group_index`) over c, plus the delay in a traced window.

## Thinning of photon bunches

Cherenkov photon bunches (`trace_bunches`) are thinned in two steps, so that only photons with a
chance of detection are traced:

1. Before tracing, each photon is kept with probability f × A(λ, z_em) × B(λ): f is the
   fractional part of the last photon of a bunch, A an optional acceptance (atmosphere, QE) and B
   an upper bound of the optical responses (maximum reflectivity, degradation, on-axis
   transmission).
2. After tracing, unweighting: a detected photon of weight w is kept with probability
   min(1, w/B) and gets weight 1. Photons with w > B (for example direct hits) keep a weight w/B,
   rounded stochastically to an integer.

For photons already thinned upstream with efficiency bounds E(λ) of factors the trace applies
(state `envelope` in the [efficiency status](../stream/efficiency-status.md)), step 1 uses
min(1, B/ΠE) instead of B and step 2 divides by ΠE × min(1, B/ΠE), so that no factor is thinned
twice. The same rounding rule applies when the corrected weight exceeds one.

Thinning preserves the expected sum of weights. The retained count is binomial for
independent photons with a common retention probability. In a broad spectrum the
probability can vary with wavelength, so a single binomial distribution generally
does not describe the count.

## Approximations

| Effect | Treatment |
|---|---|
| Refraction in air | Not applied; air enters only through the group index of the flight time |
| Diffraction, polarisation | Neglected. Transmission and reflection are independent of polarisation. |
| Mirror scattering | Gaussian core; no wide-angle halo |
| Multiple reflections | Same reflectivity, degradation and scattering as the first, at the incidence angle of each |
| Dual-mirror misalignment | Only through explicit alignments; not drawn from the simulation-model parameters |
| Structure shadowing | Traced only where a structure table exists, otherwise the telescope transmission T(θ) |
| Camera window | Not combined with mirror or focal-surface alignments |
