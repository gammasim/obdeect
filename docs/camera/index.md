# Camera

The camera component takes photons at the focal surface (C frame) through detection,
electronics, the local trigger, the array trigger and readout. Its configuration is a versioned
native [camera model](model.md) that simtools writes from the resolved simulation-model
parameters. Status: development. Scientific parity with the reference simulation is not yet established.

```sh
obdeect camera check model.json
```

## Commands

`obdeect camera check MODEL.json [--json]` validates a native camera model and prints a summary.

`obdeect camera run MODEL.json INPUT.pst --seed N [--telescope ID ...] [--nsb] [--workers N] --output OUT.npz`
simulates each telescope event of a photon stream: detection, electronics, local trigger and the
readout of a telescope that triggers on its own. The input is a photon stream in the camera frame
(C, frame 3; [](../stream/format.md#camera-frame-convention)) with the columns `x y cx cy cz t w
wavelength`; other frames are rejected. Each
telescope block of the stream is one event; `array_index` is the reuse index. `--telescope`
selects telescope ids (repeatable), `--nsb` adds night-sky background from the model's
`nsb_rate`. `--array-config ARRAY.json` applies the array trigger (see [array trigger](array-trigger.md)).
`--workers N` runs up to N telescope simulations concurrently and retains stream order.

Run-level channel variations (the `variations` section of the model and the pixel current limit)
are realized for each telescope with `realize_run`. The key is `--seed`, the `run_number` of the
stream's run record and the telescope id, so one telescope keeps its camera for all events of a
run, and other runs or telescopes get other cameras. A model with active variations needs a run
record with `run_number`; otherwise the command fails. `--nominal` skips the realization for
debugging and records `realized = False`. The same rules apply to the Python API:
`simulate.compile_camera(model, seed=, run=, telescope=)` realizes the model, and
`compile_camera(model)` raises ValueError for a model with active variations.

The output is a compressed `.npz`, with N telescope events, G trigger groups and M events read
out (pixel order as in the model):

| Array | Type and shape | Content |
| --- | --- | --- |
| `seed`, `camera_name`, `pixel_id` | scalar, string, (pixels) | seed, model name, pixel identifiers |
| `realized`, `run` | bool, int64 (scalar) | cameras realized (`--nominal`: False); run number, -1 if the stream has none |
| `event`, `telescope`, `reuse` | int64 (N) | event number, telescope id, array index |
| `triggered`, `trigger_time`, `first_group` | bool, float64 ns, int64 (N) | local trigger; NaN time if not triggered |
| `group_fired`, `group_time` | bool, float64 ns (N, G) | per trigger group; NaN time where not fired |
| `rows`, `weight_in`, `weight_gap`, `weight_masked`, `weight_back` | int64, float64 (N) | photon rows and weight by loss reason |
| `photoelectrons_primary`, `photoelectrons_nsb` | int64 (N) | photoelectron counts |
| `pe_pixel`, `pe_nsb_pixel` | uint32 (N, pixels) | primary and NSB photoelectrons per pixel; row sums equal the counts above |
| `pe_first_time` | float32 ns (N, pixels) | earliest primary photoelectron per pixel after jitter; NaN where none |
| `readout_start`, `readout_index` | float64 ns, int64 (N) | window start (NaN if not read out); row in `samples`, or -1 |
| `samples` | uint16 (M, gains, pixels, samples) | readout samples, high gain first |

```{toctree}
:hidden:
:maxdepth: 1

model
architecture
array-trigger
random-numbers
eventio
```
