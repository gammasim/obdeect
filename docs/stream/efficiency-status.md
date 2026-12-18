# Efficiency status

Many effects reduce the number of photons that reach the camera: the atmosphere, mirror reflectivity,
quantum efficiency and others. Each module records which of these factors it has already applied,
so that no factor is applied twice or forgotten. The record is `efficiency_status`; its metadata are:

- `factors` (string): comma-separated factor names, e.g.
  `atmosphere,qe,mirror_reflectivity,telescope_transmission`.
- per factor `<name>.state` (string): `applied`, `envelope` (only the envelope f^env was
  applied), or `pending`.
- per factor `<name>.source` (string): provenance (file name, model version).
- per factor with a λ table: `<name>.wavelength_nm` and `<name>.value` (float arrays) of the
  applied (envelope) values.

An *efficiency bound* (named `envelope` in options and states) is an upper bound f_k^env of a factor that a module has used early, to thin photons
before the exact factor is known. A module applying factor k with an envelope in the efficiency
status applies f_k / f_k^env and sets `<name>.state` to `applied`. A module never applies a factor whose state is `applied`.

Run status records (before the first event) apply to all telescopes. A telescope status (after
its `telescope` record, before its photons) applies to that telescope and overrides the run
status per factor. Within either scope, a factor may only advance `pending` → `envelope` →
`applied`; a repeated or backward state is invalid. Telescope updates are checked separately from
run updates before the telescope status overrides the run status.

Every reader checks these transitions when it reads the record: the C++ `Reader` (so `obdeect
stream cat`, the converters and the Python `Reader` reject them), and the Python `transform` stage
also checks that a factor it writes advances from the state the input has in run scope. Writers
do not check them. Each `efficiency_status` record must name its factors in `factors` and give
`<name>.state` for each one, with a state of the three; a factor listed twice is an error.

`obdeect stream to-simtel` checks the efficiency status of each telescope against the frame of
its photons. It accepts a factor that is `applied` upstream unless sim_telarray applies it again
in that frame. It accepts `pending` only for factors that sim_telarray applies in that frame.
`envelope` is always an error for those factors: sim_telarray applies the full factor, not f/f_env.
A `camera_transmission` that the ray tracer has applied (model value other than 1) is `applied`.
It is accepted only together with `--unity-factor camera_transmission`, which requires sim_telarray
to run with `camera_transmission = 1`; the command prints that setting. `--allow-pending` does not
accept it. See [](#camera-transmission).
For camera- and telescope-frame photons the atmosphere must be `applied`: a status without
`atmosphere`, or with it `pending`, is an error. A stream without any efficiency status is not
checked.

| Factor | Camera frame (C) | Ground frame (G) |
|---|---|---|
| `qe`, `camera_filter` | sim_telarray applies: pending ok; applied is an error | sim_telarray applies: pending ok; applied is an error |
| `camera_transmission` | sim_telarray applies: pending ok; applied with `--unity-factor` | sim_telarray applies: pending ok; applied with `--unity-factor` |
| `mirror_reflectivity`, `telescope_transmission` | applied upstream: ok; pending is an error | sim_telarray applies: pending ok; applied is an error |
| `atmosphere` | must be applied upstream (absent or pending: error) | any state; with `applied` sim_telarray needs an all-zero optical-depth table |
| `wavelength`, `scattering` | must be applied upstream | must be applied upstream |
| `telescope_transmission_constant`, `camera_window` | applied upstream: ok; pending is an error | applied upstream: ok; pending is an error |
| any other name | error | error |

Each factor has a place on the light path (atmosphere, telescope, camera), and a photon frame
sees the factors downstream of it. The table in `efficiency_policy.hpp`
(`src/stream/cpp/include/obdeect/stream/`) gives these places; `simtel.hpp` in the same directory
holds the list of factors that sim_telarray models itself.

`camera_window` is the transmission of a camera window traced by the ray tracing (Fresnel loss at
both surfaces and bulk absorption). sim_telarray has no traced window: it applies the flat-window
approximation `camera_filter` instead. The optical model that traces the window is compiled only
when `camera_filter` is `none` (see [](../ray-tracing/optical-elements.md#refracting-elements)),
so the sim_telarray configuration written from the same model does not apply the window again.

Any other factor (or unknown name) raises an error that names it, unless it is given to
`obdeect stream to-simtel --allow-pending FACTOR` or `allow_pending=` in Python. Where sim_telarray
is meant to apply the atmosphere in the camera or telescope frame, use
`obdeect stream to-simtel --allow-pending-atmosphere` or `allow_pending_atmosphere=True` in Python.

`envelope` for a factor that sim_telarray applies is valid only with
`obdeect stream to-simtel --scaled-factor FACTOR` (`scaled_factors=` in Python): the sim_telarray
table of the factor then holds f/f_env, e.g. the QE table divided by the QE envelope applied
upstream. Every `--scaled-factor` needs a matching efficiency status in state `envelope`; a
missing status or any other state is an error.

`obdeect camera run` reads the record for camera-frame photons and is the final consumer: it applies
`qe` and `camera_filter` itself (absent or pending in full; `envelope` divided by the bound; `applied`
is an error), requires the other factors that it reads to be applied upstream, and writes no record.
It applies `camera_transmission` only when it is absent or pending (see below).
The telescope-level status overrides the run-level status per factor, as here. See
[](../camera/architecture.md).

The commands that read and write this record: [](command-line.md#efficiency-checks), [](../propagation/propagation.md#efficiency-status), [](../ray-tracing/photon-stream.md#efficiency-status).

## Camera transmission

The constant camera transmission is applied exactly once. Two paths carry camera-frame photons to the
detector; the rule per path is:

| Path | Applied by | Efficiency status of `camera_transmission` | Sim_telarray / camera setting |
|---|---|---|---|
| traced: photons go through `obdeect ray-tracing` (`obdeect_optics`) | ray tracing | `applied` | sim_telarray `camera_transmission = 1` (`--unity-factor`) |
| direct injection, native camera (`obdeect camera run`) | camera, from `telescope.camera.window.global_transmission` | absent or `pending` | none |
| direct injection, sim_telarray reference (`obdeect stream to-simtel`) | sim_telarray, its `camera_transmission` | absent or `pending` | sim_telarray value as configured |

Never both: a traced stream is `applied`, so the camera and sim_telarray (set to 1) do not apply it
again; a direct-injection stream is `pending` or absent, so the ray tracing does not apply it. `envelope`
is an error on both paths. `obdeect stream to-simtel --unity-factor camera_transmission` refuses a
stream whose factor is pending or absent in the camera frame, since sim_telarray would then apply
nothing.
