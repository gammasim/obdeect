# Atmospheric propagation

This component propagates photons through the atmosphere to the telescope. It calculates arrival
positions and times, atmospheric extinction and, optionally, light scattered towards the telescope.
The output is a ground-frame photon stream for ray tracing.

Effects are applied in a fixed order and recorded in the stream's
[efficiency status](../stream/efficiency-status.md). The [atmosphere stage](propagation.md)
describes the interface; the other pages describe the physics.

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {fas}`play;pst-color-primary` Atmosphere stage
:link: propagation
:link-type: doc
:class-card: sd-shadow-sm

The command `obdeect propagation run`: steps, options, output and Python interface.
:::

:::{grid-item-card} {fas}`arrows-rotate;pst-color-primary` Ground frame to sky frame
:link: ground-to-sky
:link-type: doc
:class-card: sd-shadow-sm

Convert CORSIKA photons in frame G to the sky frame, the inverse of the atmosphere stage.
:::

:::{grid-item-card} {fas}`cloud;pst-color-primary` Extinction
:link: extinction
:link-type: doc
:class-card: sd-shadow-sm

Transmission, wavelength assignment and thinning.
:::

:::{grid-item-card} {fas}`globe;pst-color-primary` Earth curvature
:link: curvature
:link-type: doc
:class-card: sd-shadow-sm

Spherical atmosphere: curvature modes and the slant depth.
:::

:::{grid-item-card} {fas}`wave-square;pst-color-primary` Refraction and timing
:link: refraction
:link-type: doc
:class-card: sd-shadow-sm

Ray bending and air delay from an atmospheric profile.
:::

:::{grid-item-card} {fas}`burst;pst-color-primary` Scattering
:link: scattering
:link-type: doc
:class-card: sd-shadow-sm

Single scattering of light-source photons towards the telescope.
:::

:::{grid-item-card} {fas}`table;pst-color-primary` Legacy tables
:link: legacy-tables
:link-type: doc
:class-card: sd-shadow-sm

Convert older extinction tables to the current format.
:::

::::

```{toctree}
:hidden:
:maxdepth: 1

propagation
ground-to-sky
extinction
curvature
refraction
scattering
legacy-tables
```
