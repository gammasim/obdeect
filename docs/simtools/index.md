# simtools and sim_telarray

## Overview

[simtools](https://github.com/gammasim/simtools) writes the configuration of obdeect from the
simulation-model parameters of an observatory, and sim_telarray can take obdeect photons for its
own telescope simulation. obdeect depends on neither: the configuration files are obdeect formats,
documented with the components, and sim_telarray input is written by `obdeect stream to-simtel`.

## Configuration from simtools

| Input | Source of the values | Format reference |
|---|---|---|
| Camera model | Simulation-model parameters of the camera (or `obdeect camera build-model` from resolved bundles) | [Camera model](../camera/model.md#camera-model) |
| Array-trigger configuration | Array-trigger model parameters | [Array configuration](../camera/model.md#array-configuration) |
| Optical model | Resolved model bundle of a telescope and its site (`obdeect ray-tracing compile --bundle`) | [Compiling from resolved model bundles](../ray-tracing/optical-models.md#compiling-from-resolved-model-bundles) |
| Atmosphere tables | Site atmosphere: transmission table and atmospheric profile | [Propagation input formats](../propagation/formats.md) |

## Stages of a simtools chain

| Stage | Command | Photons after the stage |
|---|---|---|
| CORSIKA conversion | `obdeect stream from-corsika` | Ground frame (G) |
| Atmospheric propagation | `obdeect propagation run` | Ground frame, atmosphere applied |
| Ray tracing | `obdeect ray-tracing trace-stream` | Camera frame (C) |
| Native camera simulation | `obdeect camera run` | Photoelectrons, triggers and readout |
| Hand-over to sim_telarray | `obdeect stream to-simtel` | sim_telarray input |

## Hand-over to sim_telarray

- **Ground frame**: sim_telarray traces the optics and simulates the camera.
- **Camera frame**: obdeect traces the optics; sim_telarray simulates the camera with
  `Bypass_Optics` ([modes](sim-telarray.md#bypass_optics-mode)).
- **Telescope frame**: emission points inside a dual-mirror telescope, for example flashers at the
  camera corners ([telescope-frame photons](sim-telarray.md#telescope-frame-photons-dual-mirror-telescopes)).
- The [efficiency status](../stream/efficiency-status.md) of each telescope decides which factors
  sim_telarray still applies ([efficiency checks](sim-telarray.md#efficiency-checks)).

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {fas}`right-left;pst-color-primary` Export to sim_telarray
:link: sim-telarray
:link-type: doc
:class-card: sd-shadow-sm

`obdeect stream to-simtel`: camera map, Bypass_Optics modes, headers and efficiency checks.
:::

:::{grid-item-card} {fas}`diagram-project;pst-color-primary` Example pipelines
:link: pipelines
:link-type: doc
:class-card: sd-shadow-sm

Chains from each light source to sim_telarray.
:::

::::

```{toctree}
:hidden:
:maxdepth: 1

sim-telarray
pipelines
```
