# Example: point source above the telescope

A point source 10 km above the telescope, 5 events, written as a photon stream. No input files
are needed. The telescope radius matches the synthetic telescope of the
[ray-tracing example](../../../ray_tracing/examples/README.md).

```sh
obdeect sources run point-source --observation-level 2000 --spectrum fixed:wavelength_nm=400 \
    --position 0,0,10000 --photons 1e12 --events 5 --telescope-radius 2 -o point-source.pst
obdeect stream cat --summary point-source.pst
```

The first command prints `events 5, rows 50000, sum of weights 50000`. The stream feeds the
[propagation example](../../../propagation/examples/ground/README.md).
