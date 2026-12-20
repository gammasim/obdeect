# Quick start

This example covers photon emission, stream inspection and atmospheric propagation.
It requires an [obdeect installation](installation.md).

## 1. Photon emission

A point light source 10 km above the telescope, 50 events:

```console
$ obdeect sources run point-source --observation-level 2150 --spectrum fixed:wavelength_nm=400 \
    --position 0,0,10000 --photons 1e8 --events 50 --telescope-radius 12.5 -o point-source.pst
events 50, rows 1952, sum of weights 1952, expected 1953.13
```

`--photons` is the mean number of photons into 4 pi per event. Only the photons that reach the
telescope are written (about 39 per event here), each with its weight. The last line is the
summary on standard error.

The result is a [photon stream](../stream/format.md): a binary file of runs, events,
telescopes and photons. The extension `.pst` is only a convention. Stream-processing commands
can use standard input and output, so they can be combined with pipes.

## 2. Stream inspection

```console
$ obdeect stream cat --summary point-source.pst
```

The summary lists the records per type and the row count and weight sum per telescope.

## 3. Atmospheric propagation

`obdeect propagation run` moves the photons to the telescope and applies timing and extinction.
It needs an atmospheric transmission table for the observation level (2150 m, the observation
level of the example above):

```console
$ obdeect propagation run --transmission atm_trans.dat --site-altitude 2150 --pathlen 0 \
    --seed 1 \
    -i point-source.pst -o ground.pst
```

## Related topics

- [Pipelines](pipelines.md): simulation stages from emission to camera readout.
- [Light sources](../sources/index.md): source geometries and emission profiles.
- [Ray tracing](../ray-tracing/index.md): trace the photons through a telescope.
- [Gamma-ray showers](../shower/index.md): generate parametrized shower emission.
- [Camera](../camera/index.md): simulate detection, triggering and readout.
