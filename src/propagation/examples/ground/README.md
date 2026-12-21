# Example: propagation to the telescope

Moves the photons of the [point-source example](../../../sources/examples/point-source/README.md)
to the telescope and applies timing and extinction. Run from the repository root:

```sh
obdeect propagation run --transmission src/propagation/examples/ground/atm_trans_2000.dat \
    --profile src/propagation/examples/ground/atmprof.dat --site-altitude 2000 --pathlen 0 \
    --seed 1 -i point-source.pst -o ground.pst
```

About 36 000 of the 50 000 photons remain. The stream feeds the
[ray-tracing example](../../../ray_tracing/examples/README.md).

## Provenance

- `atm_trans_2000.dat`: MODTRAN transmission table for a tropical atmosphere with desert haze,
  observation level 2000 m (see its header). Format: [input formats](../../../../docs/propagation/formats.md).
- `atmprof.dat`: ECMWF north-winter atmospheric profile in the CORSIKA atmprof format.
