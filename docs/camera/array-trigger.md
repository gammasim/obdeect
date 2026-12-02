# Array trigger configuration

`obdeect camera run --array-config ARRAY.json` decides the array trigger of the telescope events of
a photon stream. The file is versioned: schema `obdeect.camera.array_trigger`, version `0.1.0`.
Readers accept major version 0 only. simtools writes the file from the array trigger model
parameter (`obdeect.camera.array_trigger` in `simtools.camera.native_array_trigger`).

## Format

| Key | Type | Content |
| --- | --- | --- |
| `schema` | string | `obdeect.camera.array_trigger` (required) |
| `schema_version` | string | `0.1.0` (required) |
| `name` | string | layout name (optional, informative) |
| `provenance` | object | free-form source information (optional) |
| `telescopes` | list (required, non-empty) | expected telescopes (below) |
| `groups` | list (required, non-empty) | coincidence groups (below) |
| `wavefront_speed` | number, m/ns | speed of the light front at the observation level (default c) |
| `pointing_zenith`, `pointing_azimuth` | number, rad | telescope pointing; both or neither. Without it the command line (`--pointing-zenith-deg`, `--pointing-azimuth-deg`) or the stream's run keys `telescope_pointing_zenith_rad` and `telescope_pointing_azimuth_rad` give it; if none does, the array decision fails. Convention: zenith from the vertical, azimuth from north towards east (the simtools telescope azimuth, as ray tracing reads it). The CORSIKA shower direction (event `zenith_rad`, `azimuth_rad`, EVTH PHIP) is never used |

Telescope entries (`telescopes[i]`): `telescope` (integer id, unique), `x`, `y`, `z` (m, ground
frame: x north, y west, z up), `delay` (ns, default 0; added to the central time), and optional
`name`. The stream's telescope ids must all be listed.

Group entries (`groups[i]`): `telescopes` (ids, non-empty), `multiplicity` (1 to the number of
members), `window` (ns, > 0), `hard_stereo` (default false), `min_separation` (m, default 0 = none).

Unknown keys are rejected. Lengths are in m and times in ns; angles in rad.

## Decision rules

The rules apply to the configured settings; `obdeect.camera.simulate.decide_array` documents the call.

- Central time of a telescope: its ADC time origin (0 for the event time frame of the stream) +
  local trigger time + `delay` + `(s . r) / c`, with `s` the unit vector towards the pointing and
  `r` the position. Coincidence uses times relative to a common ADC origin to preserve
  nanosecond differences. The nominal delay is the delay of the pointing direction plus the
  telescope delay.
- A group is satisfied when at least `multiplicity` triggered members lie in one window
  `[t - 0.1 ns, t + window)`, anchored at a triggered member. The lower allowance matches
  sim_telarray's rounding tolerance. The upper edge is strict.
- Hard stereo reads out a triggered member of a hard group if the telescope is mono, belongs
  to a non-hard group, or belongs to a satisfied hard group.
- `min_separation` applies to non-hard groups with multiplicity > 1. Once the time-window
  condition passes, count the triggered members that are at least `min_separation` from at
  least `multiplicity - 1` other triggered members in the group. The separation condition passes
  when at least `multiplicity - 1` members count.
- Readout: when any group is satisfied, every triggered telescope is read out, except hard-stereo
  blocks. When no group is satisfied, triggered mono telescopes are read out alone (mono flags are
  not in the stream; no telescope is mono).

## Telescope delays and the fixed delay of simtools

simtools sets `delay = -(focal_length + focus_offset + mirror_offset) / c_air` per telescope,
with `c_air = c / Nair` at the observation level. The zenith-dependent bending of `focus_offset`
must be zero. Whether the native stream time `t` has the same reference as the photon time of the
reference simulator is not verified yet.

## Pointing

The array decision needs one telescope pointing for the run. It comes from `--array-config`
(`pointing_zenith`/`pointing_azimuth`) or from the command line (`--pointing-zenith-deg`/
`--pointing-azimuth-deg`, degrees, both or neither); giving both is an error. Without either, the
run keys `telescope_pointing_zenith_rad`/`telescope_pointing_azimuth_rad` of the stream are used. The azimuth is the
simtools telescope azimuth (north towards east): the same value that `obdeect ray-tracing
trace-stream --pointing-azimuth-deg` takes, so a telescope pointing at 180 deg is at south. The
shower azimuth of the CORSIKA event record (PHIP, for example -0.0791 rad, 355.467 deg, in a
run simulated at 180 deg) is a different quantity and is never used.

## Command line

`obdeect camera run MODEL STREAM --seed N --output OUT.npz --array-config ARRAY.json`

- The telescope events of one stream event with the same array index form one array event.
- Only the telescopes in the readout mask are read out: their samples and readout window are kept.
  The others have `readout_index` -1 and a NaN `readout_start`.
- The npz output has the per telescope event fields `array_accepted`, `array_in_coincidence`,
  `array_readout` (bool) and `array_central_time` (float64, ns, relative to the earliest triggered
  telescope of its array event, which is at 0 ns; NaN if not triggered). Pedestal
  events are not decided: their array fields are False and NaN.
- With `--eventio`, the array event carries the same readout mask. `--readout-all` cannot be
  combined with `--array-config`.

## Not covered

- Required trigger types (`type`), mono flags, and per-telescope pointing.
- Telescope-wise array offsets (reuse) beyond the stream's array index.
- The reference comparison of the array decision (not yet run for a stereo case).
