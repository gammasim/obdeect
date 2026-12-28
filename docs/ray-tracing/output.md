# Output

## Photon stream

`trace-stream` writes the detected photons in the camera frame C
([convention](../stream/format.md#camera-frame-convention)), input of the
[camera simulation](../camera/index.md).

| Column | Content |
| --- | --- |
| `x`, `y` | Position on the focal surface, m |
| `z` | Height on a curved focal surface relative to its vertex, m |
| `cx`, `cy`, `cz` | Direction; towards the camera: cz > 0 (single mirror), cz < 0 (dual mirror) |
| `t` | Arrival time, ns |
| `w` | 1 per surviving photon; an integer above 1 for photons with a weight above the response bound (for example direct hits) |
| `wavelength` | nm |
| `zem` | Emission altitude, m a.s.l., if in the input |

- The run record holds the telescope pointing used (`telescope_pointing_zenith_rad`,
  `telescope_pointing_azimuth_rad`), read by the camera simulation.
- For a curved focal surface the telescope record holds the group index of air used for the
  flight time.
- `telescope_end` holds the sum of the output weights; `photons_fiducial` is kept.

## Efficiency status

The trace applies mirror reflectivity, telescope transmission (or the traced structure), a traced
camera window and the camera transmission, and marks them `applied`, with the optical-model hash
as source ([efficiency status](../stream/efficiency-status.md)).

| Input state of a factor | Action |
| --- | --- |
| Absent or `pending` | Applied in full |
| `envelope` | Thinned upstream with the efficiency bound E: the trace applies ε/E ([thinning](physics.md#thinning-of-photon-bunches)) |
| `applied` | Rejected (it would be applied twice) |

With `--telescope-transmission angular` the angular part T(θ)/t₀ is applied and the on-axis
value is left to the camera:

```text
factors = mirror_reflectivity,telescope_transmission,telescope_transmission_constant
telescope_transmission.state = applied
telescope_transmission.part = angular
telescope_transmission_constant.state = pending
telescope_transmission_constant.value = 0.9
```

For a [source inside the telescope](simulation.md#sources-inside-the-telescope)
(`source_inside_telescope` = 1) the mirrors and the telescope transmission are not on the light
path. They are marked `applied` with source `not on the light path (source inside the telescope)`;
the camera window and the camera transmission are marked as above, when the optical model has
them:

```text
factors = mirror_reflectivity,telescope_transmission,telescope_transmission_constant,camera_window
mirror_reflectivity.state = applied
mirror_reflectivity.source = not on the light path (source inside the telescope)
camera_window.state = applied
```

Quantum efficiency and other camera factors pass unchanged.

## Photon fates

`OpticalModel.trace` returns per photon a status and the arrival or loss data:

| Status | Fate |
|---|---|
| `detected` | Reached the focal surface |
| `missed_primary`, `missed_secondary`, `missed_focal_surface` | Met no primary, secondary or focal surface |
| `blocked` | Absorbed by an obscurer or the back of a mirror |
| `blocked_camera_window` | Lost on the rim of the camera window |
| `camera_window_total_reflection` | Total internal reflection in the camera window |
| `direct_focal` | Hit a plane focal surface from its receiving side before the last mirror |
| `bounce_limit` | More than 16 reflections |
| `invalid_input`, `numerical_failure` | Rejected input; unresolved intersection |

Every status but `detected` has weight zero.

| Array | Content |
| --- | --- |
| `status`, `terminal_surface` | Fate and surface where the photon ended |
| `position_m`, `direction` | On the focal surface, or where the photon was lost |
| `time_ns`, `path_length_m` | Arrival time and geometric path |
| `weight` | Input weight times the responses met |
| `primary_point_m`, `primary_incidence_deg` | First reflection on the primary (likewise `secondary_*`) |
| `focal_incidence_deg` | Angle to the focal-surface normal |
| `reflections` | Number of reflections |
| `window_incident_weight`, `window_transmission` | Optional: weight before the window and window throughput |

`outputs=(...)` selects the arrays; `detected_only=True` returns the detected photons only, with
their input row in `index`.
