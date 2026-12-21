# Example: seven-pixel camera

`camera.json` is a [camera model](../../../../docs/camera/model.md) of seven hexagonal pixels. It is
synthetic and does not describe a real camera. Run from the repository root:

```sh
obdeect camera check src/camera/examples/hex7/camera.json
obdeect camera run src/camera/examples/hex7/camera.json -i camera.pst --seed 7 --nsb \
    --output events.npz
```

The input is the stream of the [ray-tracing example](../../../ray_tracing/examples/README.md).
The second command prints `5 telescope events, 5 triggered, 0 skipped, 5 read out` and writes the
trigger results and signal traces to `events.npz`
([output](../../../../docs/camera/output.md)).
