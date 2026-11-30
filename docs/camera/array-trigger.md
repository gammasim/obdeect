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
| `pointing_zenith`, `pointing_azimuth` | number, rad | optional pointing override; both or neither. Without it the pointing of each stream event record (`zenith_rad`, `azimuth_rad`) is used |

Telescope entries (`telescopes[i]`): `telescope` (integer id, unique), `x`, `y`, `z` (m, ground
frame: x north, y west, z up), `delay` (ns, default 0; added to the central time), and optional
`name`. The stream's telescope ids must all be listed.

Group entries (`groups[i]`): `telescopes` (ids, non-empty), `multiplicity` (1 to the number of
members), `window` (ns, > 0), `hard_stereo` (default false), `min_separation` (m, default 0 = none).

Unknown keys are rejected. Lengths are in m and times in ns; angles in rad.

## Decision rules

The rules follow sim_telarray's `array_trigger` (`common/sim_signal.c`) for the configured
settings; `obdeect.camera.simulate.decide_array` documents the call.

- Central time of a telescope: its ADC time origin (0 for the event time frame of the stream) +
  local trigger time + `delay` + `(s . r) / c`, with `s` the unit vector towards the pointing and
  `r` the position. This is sim_telarray's `nominal_delay` plus `telescope_delay`.
- A group is satisfied when at least `multiplicity` triggered members lie in one window
  `[t, t + window)`. Hard stereo, as in sim_telarray: a triggered telescope of a hard group is read
  out only if it is mono, belongs to a non-hard group, or belongs to a satisfied hard group.
- `min_separation` (sim_telarray `minsep`, `sim_signal.c` "ag->min_sep"): only for non-hard groups
  with multiplicity > 1. A member counts when its nearest expected telescope is farther than
  `min_separation`, or when at least `multiplicity - 1` other members are at least
  `min_separation` away. The group passes when at least `multiplicity - 1` members count. The
  nearest distance is taken over the expected telescopes of the configuration.
- Readout: when any group is satisfied, every triggered telescope is read out, except hard-stereo
  blocks. When no group is satisfied, triggered mono telescopes are read out alone (mono flags are
  not in the stream; no telescope is mono).

## Telescope delays and the fixed delay of simtools

simtools sets `delay = -(focal_length + focus_offset + mirror_offset) / c_air` per telescope
(sim_telarray `init_setup`, `telescope_delay`, `common/sim_config.c`), with `c_air = c / Nair`
at the observation level. The zenith-dependent bending of `focus_offset` must be zero. Whether the
native stream time `t` has the same reference as sim_telarray's photon time is not verified yet.

## Command line

`obdeect camera run MODEL STREAM --seed N --output OUT.npz --array-config ARRAY.json`

- The telescope events of one stream event with the same array index form one array event.
- Only the telescopes in the readout mask are read out: their samples and readout window are kept.
  The others have `readout_index` -1 and a NaN `readout_start`.
- The npz output has the per telescope event fields `array_accepted`, `array_in_coincidence`,
  `array_readout` (bool) and `array_central_time` (float64, ns, NaN if not triggered). Pedestal
  events are not decided: their array fields are False and NaN.
- With `--eventio`, the array event carries the same readout mask. `--readout-all` cannot be
  combined with `--array-config`.

## Not covered

- Required trigger types (`type` in sim_telarray), mono flags, and per-telescope pointing.
- Telescope-wise array offsets (reuse) beyond the stream's array index.
- The sim_telarray comparison of the array decision (not yet run for a stereo case).
- Window test: sim_telarray also accepts a 0.1 ns rounding tolerance below the first member; this
  implementation uses the half-open window without tolerance.
