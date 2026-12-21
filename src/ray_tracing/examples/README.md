# Example: ray tracing

`telescope.json` is a compiled [optical model](../../../docs/ray-tracing/optical-models.md) of a
small synthetic telescope (segmented primary mirror, camera plate). It is not a CTAO model.
Run from the repository root:

```sh
obdeect ray-tracing trace-stream --model src/ray_tracing/examples/telescope.json \
    --seed 7 --pointing-zenith-deg 0 --pointing-azimuth-deg 0 -i ground.pst -o camera.pst
```

About 13 000 of the 36 000 photons of the [propagation example](../../propagation/examples/ground/README.md)
reach the focal surface. A single star can be traced without an input stream:

```sh
obdeect ray-tracing trace --model src/ray_tracing/examples/telescope.json \
    --seed 2 --photons 100000 --field-deg 0.5 0
```

The stream feeds the [camera example](../../camera/examples/hex7/README.md).

## Provenance

`telescope.json` is the compiled model of the synthetic test records in
`src/ray_tracing/python/tests/telescopes.py`; its `sha256` identifies it.
