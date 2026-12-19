# Ray tracing

This component traces photons through a compiled **optical model** of the mirrors, obscuring
structures, focal surface and optical responses such as mirror reflectivity. It records photons
arriving at the camera entrance and where photons are lost.

The compiler accepts structured simulation-model records or a simulation-models checkout.
The resulting optical model supports stars, point sources, calibration light and photon streams. The native C++ loader accepts
validated structured input from Python or JSON text without depending on the source database.
Camera-frame streams can feed the obdeect camera component or be converted for sim_telarray.

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {fas}`bolt;pst-color-primary` Command line
:link: usage
:link-type: doc
:class-card: sd-shadow-sm

Compile an optical model, trace a star and plot the result.
:::

:::{grid-item-card} {fas}`code;pst-color-primary` Python
:link: python-guide
:link-type: doc
:class-card: sd-shadow-sm

Trace photon arrays and analyse the arrivals.
:::

:::{grid-item-card} {fas}`lightbulb;pst-color-primary` Light sources
:link: light-sources
:link-type: doc
:class-card: sd-shadow-sm

Stars, point sources, flashers and air-shower photons as input.
:::

:::{grid-item-card} {fas}`stream;pst-color-primary` Photon streams
:link: photon-stream
:link-type: doc
:class-card: sd-shadow-sm

Trace a photon stream from the atmosphere to the camera.
:::

:::{grid-item-card} {fas}`eye;pst-color-primary` Optics
:link: optics
:link-type: doc
:class-card: sd-shadow-sm

Mirrors, photon paths, optical responses and shadowing.
:::

:::{grid-item-card} {fas}`check-circle;pst-color-primary` Validation
:link: VALIDATION
:link-type: doc
:class-card: sd-shadow-sm

Analytic and regression tests, and cross-tool validation.
:::

:::{grid-item-card} {fas}`book;pst-color-primary` Python API
:link: api
:link-type: doc
:class-card: sd-shadow-sm

Optical-model methods and analysis helpers.
:::

::::

```{toctree}
:hidden:
:maxdepth: 2
:caption: User guide

usage
python-guide
light-sources
photon-stream
batch-tracing
air-shower-photons
optical-models
```

```{toctree}
:hidden:
:maxdepth: 2
:caption: Reference

optics
VALIDATION
api
```
