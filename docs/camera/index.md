# Camera

The camera component takes photons at the focal surface (C frame) through detection,
electronics, the local trigger, the array trigger and readout. Its configuration is a versioned
[camera model](model.md) that simtools writes from the resolved simulation-model
parameters. Use sim_telarray as the reference for parity tests only; the camera response must be validated
for each intended application.

```sh
obdeect camera check model.json
```

## Commands

`obdeect camera check MODEL.json [--json]` validates a camera model and prints a summary.

`obdeect camera run MODEL.json INPUT.pst --seed N [--telescope ID ...] [--nsb] [--workers N] --output OUT.npz`
simulates each telescope event of a photon stream: detection, electronics, local trigger and the
readout of a telescope that triggers on its own. The input is a photon stream in the camera frame
(C, frame 3; [](../stream/format.md#camera-frame-convention)) with the columns `x y cx cy cz t w
wavelength`; other frames are rejected. Each
telescope block of the stream is one event; `array_index` is the reuse index. `--telescope`
selects telescope ids (repeatable), `--nsb` adds night-sky background from the model's
`nsb_rate`. `--array-config ARRAY.json` applies the array trigger (see [array trigger](array-trigger.md)).
`--workers N` runs up to N telescope simulations concurrently and retains stream order.

The input may contain at most one run record. Pass `-` as the input to read from standard
input. The camera checks the stream's [efficiency status](../stream/efficiency-status.md):
it applies quantum efficiency and camera filter transmission itself, including any recorded
efficiency bounds, and rejects these factors if already applied. It applies the constant camera
transmission when absent or pending, and skips it when already applied upstream. Named upstream
factors must be applied, and the status must include applied atmosphere. A stream without any
efficiency status is rejected: the camera cannot tell whether extinction and mirror reflectivity
were applied, and they would be silently missing from the result.
The camera-frame source presets (`flasher --type dish`, `led`) write the status of a source inside
the telescope (atmosphere and the telescope factors applied), so their streams run as they are.
Unknown factors and unsupported bounds are rejected.

`--readout-all` also reads out untriggered telescope events; `--pedestal-events N` adds
calibration-like events for the selected telescopes. `--eventio OUT.simtel` additionally writes
the read-out stream events in EventIO format, subject to the pointing, geometry and other
constraints described in [EventIO](eventio.md). Run `obdeect camera run --help` for all options.

`--trigger-only` keeps only the trigger results. The samples and the per-pixel photoelectron arrays
of each event are dropped as soon as the event is simulated, so memory does not grow with the number
of triggered events (about gains x pixels x samples x 2 bytes per read-out event otherwise, 1 to 2 MB
for the large cameras). The trigger decisions are the same as without the option. The npz file has no
`pe_pixel`, `pe_nsb_pixel` or `pe_first_time`; `samples` is empty and no event is read out
(`readout_index` is -1). The option is for trigger rates and bias curves from many events; it
conflicts with `--readout-all`, `--pedestal-events`, `--array-config` and `--eventio`, which need the
samples.

Memory of the native run. With `--array-config` the native program decides and writes each shower
as soon as it is complete (the array decision, the readout mask, the EventIO events and the npz
rows of the shower), then frees it, so the memory of the telescope events (the large part) does not
depend on the number of showers: it is the camera models and buffers plus the telescope events in
flight (`--workers`) and those of one shower. Small bookkeeping still grows with the run: the
metadata of each shower, the keys of the telescope events and the shower numbers, measured as a few
MB over 250 showers (13 telescopes: 70.3 MB at 25 showers, 70.9 MB at 250; LSTN-01: 38.7 to 41.5 MB). The files are those of the buffered path, byte for byte. The streaming output is written
in two steps: the events (EventIO) and the columns (npz) go to temporary files, and the output file
is written at the end, because its head (the MC run header with the number of showers and the
energy range, the CORSIKA input cards, which may follow the first event) and the number of npz rows
are known only then. The output is therefore written sequentially, once (a named pipe works), and
the temporary files need disk space of the size of the output. They are in `--tmpdir DIR`, else
`$TMPDIR`, else the directory of the output file, in a directory of their own that is removed at
the end and after an error.

Every shower and every reuse of it has an MC shower and an MC event in the EventIO file, also
without a telescope event. `--output OUT.npz` and `--keep-all-events` keep every measurement of
every telescope event, also of events that are not triggered; they do not hold them in memory with `--array-config`. Without them the native program also drops, while a
shower is simulated, what the EventIO file does not read: the per-pixel truth and the per-group
trigger arrays, the samples of events that are not triggered; it conflicts with `--trigger-only`.

Without `--array-config` the array of the stream (all its telescopes and positions) is known only
at the end, and with `--buffered` the native program holds all telescope events and writes after the
run. Use `--buffered` also for a stream whose telescope events of one
shower do not follow each other (the streaming output stops with an error that says so). The
memory of the buffered run grows with the number of telescope events (about gains x pixels x samples
x 2 bytes per read-out event).

`obdeect camera run` starts the native program `obdeect-camera-run` (installed in the package's `bin`
folder), which reads the camera model JSON itself and needs no Python. It can be called directly
(`obdeect-camera-run MODEL.json -i INPUT.pst ...`) with the same options. Its npz file is written
uncompressed.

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
| `pedestal`, `skipped` | bool (N) | calibration-like event; event skipped by the model's photon or photoelectron cut |
| `nsb_scale`, `time_origin` | float64 (N) | NSB scale and event time origin in ns |
| `triggered`, `trigger_time`, `first_group` | bool, float64 ns, int64 (N) | local trigger; NaN time if not triggered |
| `group_fired`, `group_time` | bool, float64 ns (N, G) | per trigger group; NaN time where not fired |
| `rows`, `weight_in`, `weight_gap`, `weight_masked`, `weight_back` | int64, float64 (N) | photon rows and weight by loss reason |
| `photons_fiducial` | float64 (N), only if the stream gives it | `telescope_end` `photons_fiducial` (skip-cut count); NaN where absent |
| `photoelectrons_primary`, `photoelectrons_nsb` | int64 (N) | photoelectron counts |
| `pe_pixel`, `pe_nsb_pixel` | uint32 (N, pixels) | primary and NSB photoelectrons per pixel; row sums equal the counts above |
| `pe_first_time` | float32 ns (N, pixels) | earliest primary photoelectron per pixel after jitter; NaN where none |
| `readout_start`, `readout_index` | float64 ns, int64 (N) | window start (NaN if not read out); row in `samples`, or -1 |
| `readout_forced` | bool (N) | read out at the forced time |
| `samples` | uint16 (M, gains, pixels, samples) | readout samples, high gain first |

Trigger and group times are relative to `time_origin`; `pe_first_time` and `readout_start`
are in the photon time frame. With `--array-config`, the output also contains
`array_accepted`, `array_in_coincidence`, `array_readout` and `array_central_time` for each
telescope event; see [array trigger](array-trigger.md).

```{toctree}
:hidden:
:maxdepth: 1

model
architecture
array-trigger
random-numbers
eventio
```
