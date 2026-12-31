# Output

`obdeect camera run` writes two kinds of output:

- `--output events.npz`: one entry per telescope and event, with trigger results, photon and
  photoelectron counts and signal traces (NumPy archive).
- `--eventio events.simtel`: the events in EventIO format, with Monte Carlo (MC) truth, for event
  reconstruction.

## Telescope events

A telescope event is one telescope for one shower at one core position, or an added pedestal
event. Each quantity is an array over the N telescope events; per-pixel quantities are in model
pixel order.

| Quantity | Content |
|---|---|
| `event`, `reuse`, `telescope` | Event number, core position (`array_index`), telescope ID |
| `pedestal`, `skipped` | Pedestal event; removed by a [skip cut](physics.md#telescope-skip-cuts) |
| `rows`, `weight_in` | Photon bunches and photons entering the camera |
| `weight_gap`, `weight_masked`, `weight_back` | Photons lost between pixels, on masked pixels and on the back of pixels |
| `photons_fiducial` | Photons at the fiducial sphere, if given in the photon stream |
| `photoelectrons_primary`, `photoelectrons_nsb` | Signal and NSB photoelectrons |
| `pe_pixel`, `pe_nsb_pixel` | Signal and NSB photoelectrons per pixel |
| `pe_first_time` | Earliest signal photoelectron per pixel (ns, after jitter) |
| `triggered`, `trigger_time` | Telescope trigger and its time (NaN if not triggered) |
| `first_group`, `group_fired`, `group_time` | First trigger group to fire; per group: fired and time |
| `array_accepted`, `array_in_coincidence`, `array_readout`, `array_central_time` | With `--array-config`: array trigger fired; telescope in a fired group; telescope read out; corrected trigger time relative to the earliest telescope |
| `time_origin`, `readout_start`, `readout_forced` | Start of the ADC time axis; start of the readout window; read out at a fixed time |
| `readout_index` | Row of the signal trace in `samples`, −1 if not read out |
| `samples` | Signal traces in ADC counts: (readouts, gains, pixels, samples), high gain first |
| `nsb_scale`, `run`, `seed`, `realized`, `camera_name`, `pixel_id` | NSB scale; run number; seed; pixel variations applied; camera model name; pixel IDs |

`--trigger-only` stores no per-pixel photoelectrons and no traces.

### Time references

All times in ns. `readout_start` and `pe_first_time` are in photon-stream time. `trigger_time`
and `group_time` are relative to `time_origin`: a trigger at 12 ns with `time_origin` 80 ns
happens at 92 ns in photon-stream time, 4 ns after a `readout_start` of 88 ns.

### Example: trigger efficiency

```python
import numpy as np

with np.load("events.npz") as data:
    simulated = (data["telescope"] == 1) & ~data["pedestal"] & ~data["skipped"]
    print("Trigger efficiency", data["triggered"][simulated].mean())

    rows = np.flatnonzero(simulated & (data["readout_index"] >= 0))
    if rows.size:
        trace = data["samples"][data["readout_index"][rows[0]], 0, 0, :]
        print("High-gain trace of the first pixel", trace)
```

The efficiency is conditional on the skip cuts; for all simulated showers, count the skipped
events in the denominator. Check `readout_index >= 0` before indexing `samples`.

## EventIO output

`--eventio FILE` writes camera descriptions, telescope and array triggers, signal traces and MC
truth in the EventIO (hessio) format read by IACT event-reconstruction software. It also supports
several camera types in one run:

```sh
obdeect camera run -i camera.pst --seed 7 --array-config array.json \
    --telescope-model 1=first.json --telescope-model 2=second.json \
    --eventio events.simtel
```

| Required | Source |
|---|---|
| Telescope positions | Photon stream (`x_m`, `y_m`, `z_m`) or array configuration |
| Telescope pointing | Array configuration, command line or photon stream |
| Focal length | `optics.focal_length` of the camera model or `--focal-length` |
| Effective focal length | `optics.effective_focal_length`, else the focal length |

- **Event numbers.** Each core position is an event, numbered 100 × shower number + `array_index`
  (shower 42, core position 3: event 4203).
- **Selection.** Only events with a read-out telescope have detector data. Forced readouts of
  `--readout-all` are not written. Pedestal events are written as calibration events.
- **Times.** `readout_time + relative_trigger_time` of the telescope header is the trigger time in
  photon-stream time.
- **Metadata.** `--metadata history.json` adds history records, with sections `global` and
  `telescopes`.

### Pedestal events

The events of `--pedestal-events` are written as calibration events (object 2028), before the
events of the showers. Each calibration event wraps one array event with the event of one
telescope: raw samples of all gains and pixels, and no trigger.

| Item | Value |
|---|---|
| Calibration type | 1 (pedestal) with `--nsb`, 0 (dark) without |
| Event ID | 1, 2, ... in the order of the telescopes and their pedestal events |
| Local event count | Number of the pedestal event of the telescope, from 0 |
| Telescopes | Those of `--telescope`; with `--array-config`, all must be listed |
| Telescope positions | Array configuration, else the photon stream; (0, 0, 0) without a stream |
| MC truth | None |

With a photon stream and without `--array-config`, each telescope of `--telescope` needs a
position in the stream. Readers return these events only on request, for example
`eventio.SimTelFile(path, skip_calibration=False)`; the obdeect reader lists them in
`data["calibration_events"]`.

### MC truth

If the event record of the photon stream names the primary (`primary_id` or `energy_gev`), the file
has one MC shower per shower and one MC event per core position, also without detector data, so the
number of simulated showers is known. Then `primary_id`, `energy_gev`, `zenith_rad`, `azimuth_rad`,
`core_x_m` and `core_y_m` must all be present; a missing one is an error. The shower record has
energy, direction and first-interaction height (NaN, unknown, if the stream has no
`first_interaction_m`, as from CORSIKA 8); the longitudinal profile (X_max and the profiles) is
written as zero.

| Field per telescope | Written value |
|---|---|
| `num_pe` | Signal photoelectrons (no NSB) |
| `photons` | Photons at the fiducial sphere; without them in the stream, the photons entering the camera |
| `photons_atm_qe` | Σ w × QE(λ) × cover(λ) × ε_coll × T_cam over the photons entering the camera |
| `photons_atm`, `photons_atm_3_6`, `photons_atm_400`, `num_pixels` | 0 (not available) |

In `photons_atm_qe`, cover(λ) is the filter transmission maximised over angle (1 without
filter). Atmosphere and mirrors are applied before the camera, so this is not the photon sum
after the atmosphere alone.

### Reading

```python
from obdeect.camera import eventio

data = eventio.read("events.simtel")
for event in data["events"][:3]:
    print(event["event_id"], event["central"]["telescopes_with_data"])
```

`data["events"]` holds the array events with detector data and MC truth, `data["telescopes"]`
the camera descriptions. The reader skips the MC run, shower and event headers, so the number of
events is not the number of simulated showers.

### Limitations

- Traces are written as samples, without ADC sums or overflow flags.
- Trigger pixel lists exist for majority triggers only; no sector trigger times.
- Tracking positions require telescope IDs below 256.
