# Photon stream

A photon stream connects the obdeect components. Its binary records describe runs, events,
telescopes and photon chunks with columnar position, direction, time, weight and wavelength.
Efficiency status records track which factors have been applied. Sequential reading and writing
allow components to run together in a pipe.

The component provides readers and writers in C++, Python and C. `obdeect stream from-corsika`
reads CORSIKA IACT output; `obdeect stream to-simtel` writes sim_telarray input; and
`obdeect stream to-grisu` writes photon text for GrOptics and GrISUDet. The `cat` and `tee`
commands join and copy streams.

All components share the frames, units, random-number rules and efficiency records defined here.

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {fas}`terminal;pst-color-primary` Command line
:link: command-line
:link-type: doc
:class-card: sd-shadow-sm

Join, copy and convert streams; connect to sim_telarray.
:::

:::{grid-item-card} {fas}`table-list;pst-color-primary` Format
:link: format
:link-type: doc
:class-card: sd-shadow-sm

Records, metadata, photon columns and frames.
:::

:::{grid-item-card} {fas}`scale-balanced;pst-color-primary` Efficiency status
:link: efficiency-status
:link-type: doc
:class-card: sd-shadow-sm

How modules record which efficiencies they have applied.
:::

:::{grid-item-card} {fas}`dice;pst-color-primary` Random numbers
:link: random-numbers
:link-type: doc
:class-card: sd-shadow-sm

One generator, reproducible results, independent modules.
:::

:::{grid-item-card} {fas}`code;pst-color-primary` Programming interfaces
:link: programming
:link-type: doc
:class-card: sd-shadow-sm

Read and write streams from C++, Python and C.
:::

:::{grid-item-card} {fas}`file-export;pst-color-primary` GrOptics and GrISU
:link: grisu
:link-type: doc
:class-card: sd-shadow-sm

Export photons as GrISU photon text.
:::

::::

```{toctree}
:hidden:
:maxdepth: 1

command-line
corsika8
format
efficiency-status
random-numbers
programming
grisu
frames
```
