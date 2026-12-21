# Light sources

This component simulates calibration and background light, including dish flashers, camera LEDs,
lasers, stars, point sources and night-sky background. It writes photon streams (`.pst`) for
atmospheric propagation, ray tracing or camera simulation. Streams can also be converted for
use with sim_telarray.

A source combines a geometry (point, line, plane wave or sky background) with angular, spectral
and pulse profiles. A run file lists the sources of each event. Sources can generate only photons
aimed at a target, avoiding simulation of photons that cannot reach the telescope.

```sh
obdeect sources run flasher --help
obdeect sources check run.toml
obdeect sources run run.toml -o out.pst
```

A runnable example is in the [repository](https://github.com/gammasim/obdeect/tree/main/src/sources/examples/point-source).

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {fas}`lightbulb;pst-color-primary` Source model
:link: sources
:link-type: doc
:class-card: sd-shadow-sm

Geometries, profiles, targets, frames and units, with examples.
:::

:::{grid-item-card} {fas}`terminal;pst-color-primary` Command line
:link: cli
:link-type: doc
:class-card: sd-shadow-sm

`obdeect sources run` and `check`.
:::

:::{grid-item-card} {fas}`sliders;pst-color-primary` Presets
:link: presets
:link-type: doc
:class-card: sd-shadow-sm

Ready-made setups: flashers, LEDs, point sources, laser beams, lidar, night sky,
muons and simple air showers.
:::

:::{grid-item-card} {fas}`diagram-project;pst-color-primary` Use with sim_telarray
:link: ../simtools/pipelines
:link-type: doc
:class-card: sd-shadow-sm

Pipelines from each source to sim_telarray.
:::

:::{grid-item-card} {fas}`book;pst-color-primary` Specification
:link: spec/index
:link-type: doc
:class-card: sd-shadow-sm

Exact definitions, for implementers: run file, run records, sampling.
:::

::::

```{toctree}
:hidden:
:maxdepth: 1

sources
satellite
cli
presets
```

```{toctree}
:hidden:
:maxdepth: 1
:caption: Reference

spec/index
```
