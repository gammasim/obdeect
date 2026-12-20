# Photon-stream format

A photon stream is a sequence of records. Integers and floats are little-endian. Lengths are in
metres, times in nanoseconds, wavelengths in nanometres and altitudes in metres above sea level.

## Record

| Field | Type | Meaning |
|---|---|---|
| magic | u32 | `0x52545347` (`"GSTR"`) |
| type | u16 | record type (table below) |
| flags | u16 | reserved, 0 |
| length | u64 | payload length in bytes |
| payload | bytes | `length` bytes |

Readers skip records of unknown type. A stream starts with one `stream` record and ends with
`stream_end`.

| Type | Name | Payload |
|---|---|---|
| 1 | `stream` | metadata: `format_major` (int), `format_minor` (int), `producer` (string) |
| 2 | `run` | metadata (run keys below) |
| 3 | `event` | metadata (event keys below) |
| 4 | `telescope` | metadata: `telescope_id` (int), `frame` (int), optional `array_index` (int, CORSIKA array reuse; missing: array 0), `x_m`, `y_m`, `z_m`, `r_m` |
| 5 | `photons` | photon chunk (below) |
| 6 | `telescope_end` | metadata: `telescope_id` (int), `photons` (float, sum of weights; from CORSIKA: the photon sum of its block header), optional `photons_fiducial` (float; from CORSIKA the same sum: the photons at the fiducial sphere before mirrors and QE, passed through unchanged by downstream stages and used by the camera for the min_photons skip cut) |
| 7 | `event_end` | metadata (optional keys) |
| 8 | `run_end` | metadata (optional keys): `misses_sphere` (int, sphere runs from CORSIKA 1217: bunches that miss the telescope sphere and are not written) |
| 9 | `blob` | u32 `eventio_type`, u32 `eventio_id`, then the raw EventIO block (header + body) |
| 10 | `efficiency_status` | metadata: efficiency status (below) |
| 15 | `stream_end` | empty |

Nesting: `stream` (`run` (`efficiency_status`* (`event` (`telescope` `photons`*
`telescope_end`)* `event_end`)* `run_end`)*) `stream_end`. `blob` records may appear anywhere
between `run` and `run_end`. An `efficiency_status` record after a `telescope` record applies to
that telescope only, and comes before that telescope's photons. A run `efficiency_status` comes
before the first event of its run.

Readers reject a record that breaks this nesting, for example photons outside a `telescope`
record, `telescope_end` without `telescope`, `event` inside an `event`, `run` inside a `run`, or
`stream_end` inside a `run`. Writers do not check the nesting; a stream that breaks it is still
written, and the readers reject it. The efficiency status transitions are checked by readers too
([](efficiency-status.md)).

Blobs keep the input order (CORSIKA: RUNH and TELPOS after `run`; EVTH and TELOFF before the
telescopes; EVTE after them; RUNE before `run_end`). Writers of EventIO output emit them in that
order. CORSIKA split-mode markers (1213, 1214) are blobs between the telescopes of an event;
`obdeect stream to-simtel` does not write them.

The format has a major and a minor version (`obdeect --version` prints them). Readers
reject a stream whose `format_major` differs from theirs. Minor versions are compatible within a
major version: a reader also reads a later `format_minor` (the current one is 2), and a column it
does not know fails the column-mask check. A negative `format_minor` is rejected. A stream without
`format_minor` is read as 1.0.

Version history:

- 1.0: photons move downwards; the `cz` column, if present, is negative.
- 1.1: the `cz` column may be positive (upward) or zero (horizontal) in every frame. Without a
  `cz` column a photon moves downwards. Streams without upward photons are the same in 1.0 and 1.1.
- 1.2: the `path` column (distance along the photon path, any frame) and the run key
  `ground_representation` with sphere rows in the G frame. Readers of 1.0 and 1.1 streams reject
  a `path` column and a `sphere` run in them; streams without these are the same in all versions.

## Metadata

A metadata payload is a u32 entry count followed by entries:

| Field | Type |
|---|---|
| key length | u16 |
| key | UTF-8 bytes |
| value type | u8: 1 = int (i64), 2 = float (f64), 3 = string, 4 = float array |
| value | i64 / f64 / (u32 length + bytes) / (u32 count + f64 values) |

Keys are unique within one payload. Unknown keys are kept.

Run keys (from CORSIKA RUNH and TELPOS, or from obdeect sources): `run_number`,
`observation_level_m`, `energy_min_gev`, `energy_max_gev`, `spectral_index`,
`n_telescopes`, `telescope_x_m`, `telescope_y_m`, `telescope_z_m`,
`telescope_r_m` (float arrays), `atmosphere_id`, `wavelength_min_nm`,
`wavelength_max_nm`, `refraction_applied` (int 0/1), `curvature_applied` (int 0/1).
`telescope_photons_identical` (int 1, optional) says that all telescope blocks of a run hold the same photons (obdeect sources with more than one telescope). Single scattering then needs exactly one `--scattering-primaries` ID, because scattering multiple blocks counts each photon more than once. `curvature_applied` is 1 if the producer already applied Earth curvature (CORSIKA CURVED
option, EVTH word 79 = 1 or 2); sources write 0.

Run key `ground_representation` (string, format 1.2): `plane` or `sphere`. Absent means `plane`;
any other value is rejected by readers and writers. It sets how the G-frame photons of the run
are represented (see "Ground frame" below). `from-corsika` writes `sphere` for runs with 1217 blocks; runs with 1205
blocks have no key (plane); see [](command-line.md).

Run keys `telescope_pointing_zenith_rad` and `telescope_pointing_azimuth_rad` (float, rad; give
both or neither): the telescope pointing, zenith from the vertical and azimuth from north towards
east (not the CORSIKA shower azimuth). `trace-stream` reads them
when it gets no pointing on its command line, and writes the pointing it used to its output run
record under the same keys: the command-line value if one is given (it overrides the input keys),
else the input keys. A stream without a pointing has neither key.

Event keys (from CORSIKA EVTH and TELOFF): `event_number`,
`primary_id` (integer: the CORSIKA particle code of the primary, EVTH word 3, in the producer's
CORSIKA numbering; 1 is the gamma ray), `energy_gev` (primary energy, GeV), `zenith_rad`
(zenith angle of the shower direction, rad, EVTH word 11), `azimuth_rad` (azimuth of the shower
direction, rad, EVTH word 12), `array_rotation_rad` (rotation of the array x-direction, rad, EVTH
word 93; sim_telarray `evth[92]`; the N->E azimuth of the shower is `180 deg - (azimuth_rad -
array_rotation_rad)`), `first_interaction_m` (height of the first interaction, m, never negative: the sign of EVTH word 7,
which marks a time start at the top of the atmosphere, stays in the EVTH blob), `core_x_m`,
`core_y_m` (offset of the array relative to the shower core in the TELOFF convention, m, sky axes:
CORSIKA 7 TELOFF / 100 and, from CORSIKA 8, `xOffset`, `yOffset`; the shower core in the array
frame is minus this value) and `time_offset_ns` (float arrays, one entry per array reuse). One `event` record per shower; telescope records carry the
`array_index`.

The camera writes Monte Carlo truth for an event only when its record names the primary
(`primary_id` or `energy_gev`); then `primary_id`, `energy_gev`, `zenith_rad`, `azimuth_rad`,
`core_x_m` and `core_y_m` must all be present, and a missing one is an error. A missing
`first_interaction_m` (CORSIKA 8 has none) is written as an unknown height (NaN). Without the
primary, the direction and core keys are event geometry only.

The azimuth is measured in the sky axes (x north, y west), so the same angle as `atan2(cy, cx)`
of a direction in those axes; the stream stores the value that the producer wrote and does not
transform it. The sign convention of the CORSIKA azimuth is the producer's and is not checked by
the stream. The telescope pointing azimuth (run keys below) uses a different convention, from north
towards east.

## Photon chunk

| Field | Type | Meaning |
|---|---|---|
| telescope_id | u32 | as in the enclosing `telescope` record |
| frame | u32 | 0 = sky, 1 = ground (G), 2 = telescope (T), 3 = camera (C) |
| columns | u32 | bit mask of present columns (table below) |
| rows | u32 | number of photons, at most 2^16 |
| first_index | u64 | index of the first row among all photons of this telescope and event; continues across array reuses (same `telescope_id`, different `array_index`) |
| data | f32 | one contiguous column of `rows` values per set bit, in bit order |

| Bit | Column | Meaning |
|---|---|---|
| 0 | `x` | position x [m] |
| 1 | `y` | position y [m] |
| 2 | `z` | position z [m]: frames sky and T, and G of a sphere run; in G of a plane run and in C the plane is z = 0 |
| 3 | `cx` | direction cosine x |
| 4 | `cy` | direction cosine y |
| 5 | `cz` | direction cosine z: negative downwards, positive upwards (format 1.1), zero horizontal (format 1.1); if absent: cz = −sqrt(1 − cx² − cy²), i.e. downwards |
| 6 | `t` | arrival time [ns] |
| 7 | `zem` | emission altitude [m a.s.l.] |
| 8 | `w` | weight (photons in the bunch) |
| 9 | `wavelength` | wavelength [nm]; 0 = not yet assigned |
| 10 | `p` | acceptance probability already applied (for reweighting) |
| 11 | `path` | distance [m] along the photon's path from its emission point to the row position (format 1.2); finite and >= 0; valid in any frame; written by producers that know it |

For C and T photons without a `zem` column, converters take the emission altitude as the observation
level plus z (z is measured from the observation level).

Columns `x y cx cy t w` are required; the others are optional. A chunk with 0 rows has column
mask 0. The column mask has 12 bits; bits 12 to 31 are undefined and rejected.

Direction `(cx, cy, cz)` is a unit vector. Without a `cz` column the photon moves downwards. A
photon moving upwards or horizontally needs the `cz` column (format 1.1). Consumers that cannot
handle upward photons must check the sign of `cz` and reject the photon rather than assume it is
downward.

Values: x, y, t and w must be finite, and so must every other column value. Readers reject a
non-finite value, a direction that is not a unit vector (cz inconsistent with cx and cy, or without
a `cz` column, (cx, cy) outside the unit disc), and in a format 1.0 stream an upward photon
(cz > 0). Writers check only the column layout and the path column, not these values. A reader
that decodes only some telescopes
(`keep_photons_of`) checks the header and the payload size of the others, not their values.

Frames are Cartesian frames with a fixed origin and axes. Lengths are in m.

- sky: emission positions and directions in a frame fixed to the ground. Origin: the array centre
  on the observation level. Axes: x points north, y west, z up (the vertical). These are the axes
  of CORSIKA, which the stream keeps. z is the height above the plane through the origin. With
  Earth curvature (run key `curvature_applied`, [](../propagation/curvature.md))
  the Earth centre lies on the vertical through the origin at z = −(R + observation level).
- G, plane (`ground_representation` absent or `plane`): horizontal plane through the telescope
  sphere centre; rows at z = 0 (no `z` column); x and y relative to the centre, in the sky axes.
- G, sphere (`ground_representation` `sphere`): 3D rows, relative to the telescope sphere centre
  of radius R (`telescope_r_m` of the run). Each row is the point where the photon's path inside
  the telescope sphere begins, with its direction and the time there: on the sphere (|r| = R) if
  the photon was emitted outside it, the emission point itself (|r| < R) if it was emitted inside.
  A photon emitted outside and crossing the sphere gives one row; a muon track crossing the sphere
  gives rows of both kinds in one event. Columns `x y z cx cy cz t zem w` are required (`z`, `cz`
  included), `path` is optional, and `t` is the time at the row point. Rows satisfy
  `|r| <= R (1 + 1e-6) + 1e-4 m`. Consumers check them with `validate_sphere_rows`
  (C++, `obdeect/stream/photons.hpp`).
- T: telescope frame, a 3D frame with its origin at the telescope reference point of the optical model (the dish
  vertex lies at z = −`mirror_offset`). z runs along the optical axis towards the sky.
- C: camera frame, a focal-plane frame: x and y on the camera entrance, along the telescope axes;
  the camera plane is z = 0 (T translated along z). Conversion to sim_telarray conventions
  happens only in `obdeect stream to-simtel`.

Sphere rows are not plane rows: a consumer that reads G rows must check the run's
`ground_representation` and either handle `sphere` runs or reject them. `obdeect stream to-simtel`
converts downward sphere rows on the sphere to plane rows (docs/stream/command-line.md) and rejects
the others; `obdeect stream to-grisu` rejects sphere runs.

(camera-frame-convention)=
### Camera frame (C) convention

The camera frame is the telescope frame T translated along z: x and y are the telescope axes,
z is the optical axis (up, towards the sky), and the camera plane is z = 0 at the focal surface
(z_C = z_T - vertex z, for both mirror classes). The optics of a single mirror lie at z < 0, and
light enters the camera from there. For a dual mirror the light comes from z > 0 (the focal surface
lies below the secondary).

- Positions: x and y give the hit on the focal surface. A telescope record with
  `camera_focal_surface_group_index` identifies a curved dual-mirror surface. Its `z` column gives
  the hit height relative to the focal vertex in the C frame, in metres. The metadata value is
  the dimensionless group index used for flight time at the telescope. A plane hit has z = 0.
  A source in front of the camera sits at z < 0 for a single mirror (dish flasher, LED); the LED
  of a dual mirror sits at z > 0.
- Directions: camera-frame photons keep their direction from T. A single-mirror photon travels
  towards the camera plane, cz > 0; a dual-mirror photon has cz < 0. Reflected photons from
  `obdeect ray-tracing` have cz > 0 (single mirror) or cz < 0 (dual mirror) in this frame
  ([](../ray-tracing/photon-stream.md#output-frame-c)). Photons with the other sign are rejected:
  `obdeect stream to-simtel` checks cz against the mirror class of the camera map, and a camera
  model checks it against its `pixel_frame` and `mirror_class`
  ([](../camera/model.md#pixel-frame)). The rule has one
  implementation, `to_camera_frame` in `stream_trace.hpp`. trace-stream applies it to its output,
  and the optical model applies it to emitter photons (`trace_emitter_blocks(frame="camera")`)
  through the binding `obdeect.ray_tracing.camera_frame`. Callers do not apply it again.
  `obdeect stream to-simtel` converts to the sim_telarray convention: single mirror, y and cy change
  sign; dual mirror in mode 2, the camera rotation only (see [](command-line.md)).
- Consistency: a photon emitted at (x_s, y_s, z_s) with direction (cx, cy, cz) moves towards the
  plane z = 0 when z_s cz < 0: z_s < 0 and cz > 0 for a single mirror, z_s > 0 and cz < 0 for a
  dual mirror. It reaches the plane at x = x_s - z_s cx / cz and y = y_s - z_s cy / cz, after the
  path -z_s / cz (positive in both cases). Sources that move photons to the plane (`to_plane_z0`)
  apply this rule.
- sim_telarray: `obdeect stream to-simtel` moves curved dual-mirror hits with
  `camera_focal_surface_group_index` back to the vertex plane. The move uses a signed path
  `-z/cz`, changes x, y and arrival time, and lets sim_telarray reconstruct the same ray from the
  plane. Streams without the metadata retain their previous conversion. See [](command-line.md).

Sources ([](../sources/presets.md#flasher)) and the camera ([](../camera/model.md)) follow this
convention.

The efficiency factors that modules apply are recorded in `efficiency_status` records: [](efficiency-status.md). Random numbers: [](random-numbers.md). Reading and writing from code: [](programming.md).
