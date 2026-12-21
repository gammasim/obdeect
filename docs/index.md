# obdeect

```{image} _static/images/obdeect_21ratio_small.jpg
:alt: obdeect, a simulation chain for imaging atmospheric Cherenkov telescopes
:align: center
:class: homepage-logo
```

obdeect simulates the response of imaging atmospheric Cherenkov telescopes, from light emission through atmospheric propagation and telescope optics to camera readout.

The stages exchange photon streams, allowing them to be combined in pipelines or used
independently.

:::{container} homepage-actions

```{button-ref} user-guide/index
:ref-type: doc
:color: primary
:shadow:

{fas}`bolt` User guide
```

```{button-link} https://github.com/gammasim/obdeect
:color: secondary
:outline:

{fab}`github` GitHub repository
```

```{button-link} https://github.com/gammasim/obdeect/blob/main/LICENSE
:color: secondary
:outline:

{fas}`scale-balanced` License BSD-3
```

:::

```{raw} html
<svg class="chain-figure" viewBox="0 0 760 150" role="img"
     aria-label="Air showers and light sources feed atmospheric propagation, ray tracing and camera simulation."
     font-family="inherit" font-size="14" fill="currentColor">
  <g fill="none" stroke="var(--pst-color-primary)" stroke-width="2">
    <rect x="4" y="12" width="150" height="40" rx="8"/>
    <rect x="4" y="82" width="150" height="40" rx="8"/>
    <rect x="224" y="47" width="140" height="56" rx="8"/>
    <rect x="434" y="47" width="140" height="56" rx="8"/>
    <rect x="644" y="47" width="112" height="56" rx="8"/>
  </g>
  <g fill="none" stroke="currentColor" stroke-width="1.5" opacity="0.7">
    <path d="M154 32 C190 32 190 75 224 75"/>
    <path d="M154 102 C190 102 190 75 224 75"/>
    <path d="M364 75 H434"/>
    <path d="M574 75 H644"/>
  </g>
  <g text-anchor="middle">
    <text x="79" y="37">Air showers</text>
    <text x="79" y="107">Light sources</text>
    <text x="294" y="72" font-weight="600">Atmosphere</text>
    <text x="294" y="92" font-size="12" opacity="0.8">propagation</text>
    <text x="504" y="72" font-weight="600">Telescope</text>
    <text x="504" y="92" font-size="12" opacity="0.8">ray tracing</text>
    <text x="700" y="72" font-weight="600">Camera</text>
    <text x="700" y="92" font-size="12" opacity="0.8">response</text>
    <text x="394" y="143" font-size="12" opacity="0.8">photon streams connect the stages</text>
  </g>
</svg>
```

## Physical interpretation

The point at which light enters the simulation determines which effects can be studied.
For example, illumination at the focal surface tests the camera response but bypasses
atmospheric losses and mirror aberrations.

| Observable | Model and limits |
|---|---|
| Light yield at the telescope | [Emission weights](sources/sources.md#photon-count-and-weights) and [atmospheric extinction](propagation/extinction.md) determine the direct flux. [Single scattering](propagation/scattering.md) adds indirect light. |
| Image width | The [optical point-spread function](ray-tracing/physics.md#mirror-scattering) broadens the source image. The [gamma-ray shower prototype](shower/index.md#limitations) has an uncalibrated lateral distribution. |
| Arrival-time spread | [Atmospheric delay](propagation/refraction.md), [optical path lengths](ray-tracing/physics.md#timing) and [camera timing](camera/physics.md#timing-conventions) contribute at different stages. The shower prototype omits particle delays. |
| Trigger probability | Equal mean light yields can give different [photoelectron fluctuations](camera/physics.md#photoelectron-statistics). [Telescope skip cuts](camera/physics.md#telescope-skip-cuts) can suppress triggers near threshold. |

## Documentation overview

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {fas}`bolt;pst-color-primary` User guide
:link: user-guide/index
:link-type: doc
:class-card: sd-shadow-sm

Install obdeect and assemble a simulation pipeline.
:::

:::{grid-item-card} {fas}`stream;pst-color-primary` Photon stream
:link: stream/index
:link-type: doc
:class-card: sd-shadow-sm

Streams of photons between simulation stages, with converters from CORSIKA7/8 and to sim_telarray and GrOptics.
:::

:::{grid-item-card} {fas}`cloud;pst-color-primary` Atmospheric propagation
:link: propagation/index
:link-type: doc
:class-card: sd-shadow-sm

Extinction, refraction, timing and scattering between the emission point and the telescope.
:::

:::{grid-item-card} {fas}`lightbulb;pst-color-primary` Light sources
:link: sources/index
:link-type: doc
:class-card: sd-shadow-sm

Flashers, point sources, laser beams, satellite lidar, night-sky background,
muon tracks and simple air showers.
:::

:::{grid-item-card} {fas}`cloud-bolt;pst-color-primary` Gamma-ray showers
:link: shower/index
:link-type: doc
:class-card: sd-shadow-sm

Uncalibrated Cherenkov emission model for testing the simulation chain.
:::

:::{grid-item-card} {fas}`eye;pst-color-primary` Ray tracing
:link: ray-tracing/index
:link-type: doc
:class-card: sd-shadow-sm

Ray tracing including reflections, refractions and shadowing.
:::

:::{grid-item-card} {fas}`camera;pst-color-primary` Camera
:link: camera/index
:link-type: doc
:class-card: sd-shadow-sm

Simulation of photon detection, electronics, triggers and readout.
:::

:::{grid-item-card} {fas}`right-left;pst-color-primary` simtools and sim_telarray
:link: simtools/index
:link-type: doc
:class-card: sd-shadow-sm

Configuration written by simtools, export to sim_telarray and example pipelines.
:::

:::{grid-item-card} {fas}`clock-rotate-left;pst-color-primary` Changelog
:link: changelog
:link-type: doc
:class-card: sd-shadow-sm

What changed in each release.
:::

::::

```{toctree}
:hidden:
:maxdepth: 2
:caption: User guide

user-guide/index
```

```{toctree}
:hidden:
:maxdepth: 2
:caption: Components

stream/index
propagation/index
sources/index
shower/index
ray-tracing/index
camera/index
```

```{toctree}
:hidden:
:maxdepth: 2
:caption: simtools and sim_telarray

simtools/index
```

```{toctree}
:hidden:
:caption: Project

changelog
```
