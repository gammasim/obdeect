# Photon streams

`obdeect ray-tracing trace-stream` traces a photon stream through an optical model and
writes the camera-frame photons. Frames and records are defined in the [photon-stream format](../stream/format.md).

```bash
obdeect ray-tracing trace-stream --model telescope.json --seed 7 -i ground.pst -o camera.pst
obdeect ray-tracing trace-stream --model telescope.json --seed 7 --telescopes 1,2 < in.pst > out.pst
obdeect ray-tracing trace-stream --model 1=lst.json --model 2=lst.json --model 5=mst.json \
  --seed 7 < array.pst > camera.pst
```

`--model PATH` traces every telescope with one model. `--model ID=PATH`, repeated, gives each
telescope id its own model, so that one process traces a whole array and writes one stream in
event order; telescopes without a model are dropped, and an optical-model file named several times
is loaded once. The photons of a telescope do not depend on the other telescopes traced with it.
Records pass through; telescopes not listed in `--telescopes` are dropped. A summary (events,
photons in and out) goes to standard error. `-` (the default) is standard input or output.

The command runs a native program (`obdeect-ray-tracing-trace-stream`, C++), like the other
stream stages. The Python function `obdeect.ray_tracing.stream.trace_stream` runs the same code
and writes the same bytes. Both reject an optical-model file whose content does not match its
`sha256`.
The random numbers are keyed on the run seed, the event number (below 2^32), the telescope and the
photon index (the row of the telescope block in the event, below 2^40); the photon index continues
across the chunks of one telescope block, so the output does not depend on chunking.

## Input frames

| Frame | Photons | Requirements |
| --- | --- | --- |
| G (1) | Ground plane z = 0 through the telescope sphere centre; array axes (x north, y west, z up) | Pointing: `--pointing-zenith-deg` and `--pointing-azimuth-deg` (deg), or the run keys `telescope_pointing_zenith_rad` and `telescope_pointing_azimuth_rad` (rad). The azimuth is measured clockwise from north towards east; the optical axis is the sky-frame unit vector `(sin z cos a, -sin z sin a, cos z)`. The CORSIKA shower azimuth `azimuth_rad` is not used. |
| T (2) | Telescope frame of `OpticalModel.trace` (+z along the optical axis, towards the sky) | Column `z` |

Other frames are rejected. The input columns `x y cx cy t w` are required. `wavelength` is
used when present, and `zem` is copied to the output. A wavelength of 0 is drawn from the run
keys `wavelength_min_nm` and `wavelength_max_nm`, continuously in nm (see
[Air-shower photons](air-shower-photons.md#wavelength)). Equal bounds give that one wavelength. A `cz` column must agree with
`cx` and `cy`; it may be negative (down) or positive (up). In a plane run (the default) it may
not be zero: a horizontal photon has no input plane and is rejected with an error. Column `p`
(acceptance already applied) is rejected: the stage does not reweight by it. Column `path` (format
1.2) is carried through: the output `path` is the input path, moved to the start point, plus the
traced path inside the telescope (the camera-frame output keeps the column, valid in any frame).

Sphere runs (run key `ground_representation` = `sphere`, format 1.2): each G row is a point of the
telescope sphere, as defined in the [format](../stream/format.md#photon-chunk). The row is the start
point: the tracer does not move it to an input plane. Its radius is `telescope_r_m` of the run,
indexed by telescope id (id 1 is the first entry, as in sim_telarray); the rows are checked with
`validate_sphere_rows` (columns `x y z cx cy cz t zem w` required, |r| <= R). Horizontal rows (cz = 0) are allowed; each row takes the branch of its traced
direction (see [Light sources](light-sources.md#sphere-rows)). Before the first sphere row of a
telescope, the tracer checks that the sphere encloses the optical model (see
[Limitations](limitations.md#sphere-runs)); a sphere that is too small is an error.

Each photon moving down moves along its direction to an input plane above the incoming obscurers
and the mirrors it meets first (the primary, and the secondary if it blocks incoming light). The
plane follows the pointing: at grazing pointing the dish top lies well above the obscurers. A
photon moving up moves to a plane below every optic (see
[Light sources](light-sources.md#photons-from-below)). Its time
advances by the path length over the speed of light. The G rotation maps the ground frame to the telescope frame and takes the optical axis to +z, so
a shower from the optical axis maps to direction (0, 0, -1). For a telescope at zenith 20° and array azimuth 0°:

```bash
--pointing-zenith-deg 20 --pointing-azimuth-deg 0
```

Do not pass the CORSIKA shower azimuth (EVTH PHIP); it is a different quantity.

## Output frame (C)

| Column | Unit | Meaning |
| --- | --- | --- |
| `x`, `y` | m | Position on the focal surface in the C frame |
| `z` | m | For a curved dual-mirror focal surface, signed height relative to its vertex in the C frame |
| `cx`, `cy`, `cz` | 1 | Direction; reflected photons have cz > 0 (towards the camera). Dual mirror: y, cy and cz are those of the telescope frame times -1 (the camera frame, rotated 180 deg about x) |
| `t` | ns | Arrival time |
| `w` | photons | Weight (1 per survivor, or the weight corrected for the efficiency bound) |
| `wavelength` | nm | Wavelength |
| `zem` | m a.s.l. | Only if the input has it |

Axes follow the [C-frame convention](../stream/format.md#camera-frame-convention).
For curved dual-mirror focal surfaces the telescope record carries
`camera_focal_surface_group_index`, the air group index used for the traced flight time.
Chunks hold at most 2^16 rows; `first_index` counts the output rows of each telescope and event.
Random numbers: [](../stream/random-numbers.md).

The output `run` record carries the telescope pointing used, under the keys
`telescope_pointing_zenith_rad` and `telescope_pointing_azimuth_rad` (rad; zenith from the
vertical, azimuth from north towards east, as the input keys). The value is the command-line
pointing if one is given, which overrides the run keys of the input, else the input run keys
(passed on unchanged). Without a pointing the keys are absent. The keys describe the run only;
they do not change the photons. The camera stage reads them, so `obdeect camera run` takes the
pointing of a traced stream without the `--pointing-*` options.

## Efficiency status

The optical model applies `mirror_reflectivity` and, when present, `telescope_transmission` (or
structure shadowing), `camera_window` for a traced window, and the constant
`camera_transmission` to every photon, direct ones included, when that transmission differs from 1.
Their states are carried in `efficiency_status` records. The stage reads
each factor's state from the run level or the telescope level; the telescope level overrides the
run level.

| State | Action |
| --- | --- |
| absent or `pending` | The factor is applied in full by the trace. |
| `envelope` | The stream carries the efficiency bound f_env, so the output weight is multiplied by 1 / f_env(λ). The trace then gives f / f_env. Photons are traced with `roulette=False` (weight w / bound per survivor, unclamped, so the weights stay unbiased); the table is interpolated at each photon's wavelength. |
| `applied` | An error: the trace would apply the factor again. |

The vocabulary and the transition rules are in [](../stream/efficiency-status.md).

Other factors (for example `qe`) pass on unchanged. After the run record, the stage writes an
efficiency-status record after the incoming run statuses, marking the factors it applies `applied`, with
`source` set to obdeect and the model hash. With a model per telescope id, this record is written
in each telescope block instead, with the hash of that telescope's model: the first
telescope-level record of the block, or one written before its first photons. An incoming
telescope-level record naming these factors is rewritten into that record, so each factor is
marked `applied` once per block. For example, a run record with `mirror_reflectivity.state = envelope` (table over 300
to 600 nm) becomes:

```text
factors = mirror_reflectivity,telescope_transmission
mirror_reflectivity.state = applied
mirror_reflectivity.source = obdeect <version> model <sha256>
telescope_transmission.state = applied
...
```

`telescope_end` records get the sum of the output weights of their telescope. Other input keys,
such as `photons_fiducial`, are copied unchanged.

## Telescope transmission

`--telescope-transmission full` (default) applies t(θ), including its on-axis value t0.
`--telescope-transmission angular` applies t(θ) / t0 only, for a camera module that applies t0
itself. The weight per photon is unchanged; the expected sum of output weights of an on-axis
photon is 1 / t0 times that of `full`, so the camera multiplies by t0 to recover it. `angular`
needs a model with telescope transmission and a positive on-axis value. Both modes write the same
keys, with the choice recorded in `telescope_transmission.part`. In `angular` mode the
status also lists the remaining factor and its on-axis value:

```text
factors = mirror_reflectivity,telescope_transmission,telescope_transmission_constant
telescope_transmission.state = applied
telescope_transmission.part = angular
telescope_transmission_constant.state = pending
telescope_transmission_constant.value = 0.9
```

A telescope-level record naming `telescope_transmission` gets the same entries. A record that
already names `telescope_transmission_constant` is rejected in `angular` mode.

`camera_transmission` is a constant factor: the trace applies it in full, so its input state must
be absent or `pending` (`envelope` and `applied` are errors). The output marks it `applied`, with its
value in `camera_transmission.value`:

```text
factors = mirror_reflectivity,camera_transmission
mirror_reflectivity.state = applied
camera_transmission.state = applied
camera_transmission.value = 0.8
```

The compiler writes `camera_transmission` only when the model's value differs from 1. For those
models, `obdeect stream to-simtel`
refuses the applied factor in the camera and ground frames, where sim_telarray applies it again
unless it is accepted with `--allow-pending camera_transmission` (docs/stream/efficiency-status.md).

## Not applied here

Atmosphere, quantum efficiency and camera responses are applied in later stages.
