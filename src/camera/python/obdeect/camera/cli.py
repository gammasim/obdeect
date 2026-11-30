"""Commands of ``obdeect camera``.

``check MODEL`` reads a native camera model (JSON), checks its structure and values and prints
a summary.

``run MODEL INPUT --seed N --output OUT.npz`` simulates every telescope event of a photon stream
(camera frame C) with the camera model and writes the trigger results and readout samples. With
``--eventio OUT.simtel`` it also writes the read-out telescope events as sim_telarray-compatible
EventIO.
"""

import argparse
import dataclasses
import json
import math
import sys

import numpy as np
from obdeect.camera import _core, simulate
from obdeect.camera import model as camera_model
from obdeect.stream.cli import Command, Group
from obdeect.stream.stream import FRAMES, Reader

CAMERA_FRAME = FRAMES["camera"]
FRAME_NAMES = {number: name for name, number in FRAMES.items()}
REQUIRED_COLUMNS = simulate.REQUIRED_PHOTON_COLUMNS

# Event key of the pedestal events (``--pedestal-events``): the event numbers of these events are
# 0, 1, ... (the npz ``event`` column); their random keys use this offset, so they never share a
# key with a stream event of the same run.
PEDESTAL_EVENT_OFFSET = 2**31

RUN_EPILOG = """\
Input: a photon stream (.pst, or - for stdin) with photons in the camera frame (C, frame 3) and
the columns x y cx cy cz t w wavelength (cz is required: without it the stream means downward
photons, which the camera rejects). Other columns (z, zem, p, path) are not used by the camera.
Each telescope block of the stream (telescope record up to its telescope_end) is one telescope
event; its array_index is the reuse index. Without --array-config every telescope that triggers
on its own is read out. With --array-config (ARRAY.json, schema obdeect.camera.array_trigger,
version 0.1.0; documented in docs/camera/array-trigger.md) the telescope events of one stream
event with the same array index form one array event, decided with obdeect.camera.simulate.
decide_array. Only the telescopes of the decision's readout mask are read out (their samples and
readout window are kept; the others have readout_index -1). Pedestal events are not decided.

Channel variations: the run-level variations of the model (QE, gain, pedestal, threshold, ... and
the pixel current limit) are realized for each telescope with realize_run. The key is --seed, the
run_number of the stream's run record and the telescope id; the same key gives the same camera,
other keys give other cameras. A model with active variations needs a run record with run_number,
otherwise the command fails. --nominal skips the realization (debugging only); the output then
records realized = False.

Night-sky background: --nsb adds the NSB of the model (nsb_rate per pixel, times the collection
efficiency and the pixel qe_scale). The NSB scale is --nsb-scale X (dimensionless, >= 0) or, when
the model has an NSB zenith auto-scale (electronics.nsb_autoscale_airmass), the scale of the
telescope zenith angle --zenith-deg; the zenith defaults to the pointing of the stream's event
records (zenith_rad), which must not change between events for a telescope. The two options
conflict. Default: scale 1 (the model has no auto-scale).

Readout of untriggered telescopes:
  --readout-all          read out every telescope event: triggered telescopes at their trigger
                         time, untriggered ones at --forced-readout-time (default: the start of
                         the trace, model trace_start).
  --pedestal-events N    simulate N events without photons for each telescope in --telescope
                         (calibration-like events: read out at the forced time, NSB as --nsb says).
                         These rows are marked pedestal = True; their event is 0, 1, ... .

EventIO (--eventio OUT.simtel, needs --focal-length): run header, camera and telescope
descriptions of each telescope of the stream, and one array event per stream event with the
read-out telescopes. Without --array-config the telescope positions (m, ground frame) and the
pointing (zenith_rad and azimuth_rad of the event record) come from the stream, and every triggered
telescope is read out. With --array-config the positions, delays and groups come from the file, and
the pointing is the file's pointing_zenith and pointing_azimuth when given, else the stream's. The
stream must have one array index (0) per event, and one pointing for all events. Pedestal events
are not written to EventIO. --readout-all cannot be combined with --array-config.

Output (.npz, compressed; N = telescope events, G = trigger groups of the model, M = read out,
G and the pixel counts from the model):
  seed                     uint64, random seed
  realized                 bool, True when the cameras are realized (see above)
  run                      int64, run_number of the run record; -1 if the stream has none
  nsb_scale                float64 (N), NSB scale of the telescope (--nsb-scale, or from the zenith)
  camera_name              string, model name
  pixel_id                 int64 (pixels), model pixel identifiers in pixel order
  event                    int64 (N), event_number of the event record (its ordinal if absent);
                           0, 1, ... for pedestal events
  telescope                int64 (N), telescope_id
  reuse                    int64 (N), array_index of the telescope record (0 if absent)
  pedestal                 bool (N), True for pedestal events (--pedestal-events)
  triggered                bool (N)
  trigger_time             float64 (N), ns, earliest group trigger; NaN if not triggered
  first_group              int64 (N), group of trigger_time
  group_fired              bool (N, G)
  group_time               float64 (N, G), ns; NaN where the group did not fire
  rows                     int64 (N), photon rows
  weight_in, weight_gap,   float64 (N), photons: total, outside the pixels, in disabled pixels,
  weight_masked,           from behind the pixel surface
  weight_back
  photoelectrons_primary   int64 (N), primary photoelectrons
  photoelectrons_nsb       int64 (N), night-sky background photoelectrons (with --nsb)
  pe_pixel                 uint32 (N, pixels), primary photoelectrons per pixel
  pe_nsb_pixel             uint32 (N, pixels), night-sky background photoelectrons per pixel
  pe_first_time            float32 (N, pixels), ns, earliest primary photoelectron after jitter;
                           NaN where the pixel has none
  readout_start            float64 (N), ns, readout window start; NaN if not read out
  readout_forced           bool (N), True when read out at the forced time (not triggered, or a
                           pedestal event)
  readout_index            int64 (N), row of samples for this event, -1 if not read out
  samples                  uint16 (M, gains, pixels, samples), high gain first

With --array-config the npz has the array decision of each telescope event (stream events; the
pedestal events have False and NaN):
  array_accepted           bool (N), the array decision of the telescope's array event accepted
  array_in_coincidence     bool (N), the telescope is a triggered member of a satisfied group
  array_readout            bool (N), the telescope is in the readout mask (its samples are kept
                           only then)
  array_central_time       float64 (N), ns, central time of the telescope (array decision frame);
                           NaN if not triggered
"""


def check(argv: list[str]) -> int:
    """``obdeect camera check``."""
    parser = argparse.ArgumentParser(
        prog="obdeect camera check", description="validate a native camera model"
    )
    parser.add_argument("model", help="camera model file (.json)")
    parser.add_argument("--json", action="store_true", help="print the summary as JSON")
    args = parser.parse_args(argv)
    try:
        model = camera_model.load(args.model)
        _core.validate_model(model)
    except (OSError, ValueError) as error:
        print(f"obdeect camera check: {error}", file=sys.stderr)
        return 1
    summary = camera_model.summary(model)
    if args.json:
        print(json.dumps(summary, indent=1))
    else:
        for key, value in summary.items():
            print(f"{key}: {value}")
    return 0


def _pointing(metadata):
    """(zenith, azimuth) in rad of an event record, or None when the record has none."""
    if "zenith_rad" in metadata and "azimuth_rad" in metadata:
        return float(metadata["zenith_rad"]), float(metadata["azimuth_rad"])
    return None


def _position(metadata):
    """(x, y, z) in m of a telescope record (ground frame), or None when it has none."""
    if all(key in metadata for key in ("x_m", "y_m", "z_m")):
        return float(metadata["x_m"]), float(metadata["y_m"]), float(metadata["z_m"])
    return None


def _telescope_blocks(path, selected):
    """Yield the telescope blocks of a stream.

    Each block is a dict with run (run_number of the run record, None if absent), event, telescope,
    reuse, position (x, y, z in m, None if absent), pointing ((zenith, azimuth) rad of the event
    record, None if absent) and the photon records of the block.

    Blocks of telescopes not in ``selected`` (None: all) are skipped. Photon records must be in
    the camera frame.
    """
    event_index = -1
    event = None
    pointing = None
    block = None
    run = None
    with Reader(path) as reader:
        for record in reader:
            kind = record["type"]
            if kind == "run":
                run = record["metadata"].get("run_number")
                run = None if run is None else int(run)
            elif kind == "event":
                event_index += 1
                event = int(record["metadata"].get("event_number", event_index))
                pointing = _pointing(record["metadata"])
            elif kind == "telescope":
                metadata = record["metadata"]
                if "telescope_id" not in metadata:
                    raise ValueError("telescope record lacks telescope_id")
                if event is None:
                    raise ValueError("telescope record outside an event")
                telescope = int(metadata["telescope_id"])
                if selected is None or telescope in selected:
                    block = {
                        "run": run,
                        "event": event,
                        "telescope": telescope,
                        "reuse": int(metadata.get("array_index", 0)),
                        "position": _position(metadata),
                        "pointing": pointing,
                        "photons": [],
                    }
                else:
                    block = None
            elif kind == "photons" and block is not None:
                frame = record["frame"]
                if frame != CAMERA_FRAME:
                    name = FRAME_NAMES.get(frame, f"frame {frame}")
                    raise ValueError(
                        f"telescope {record['telescope_id']} has photons in the {name} frame; "
                        "obdeect camera run needs camera-frame (C, frame 3) photons"
                    )
                if record["telescope_id"] != block["telescope"]:
                    raise ValueError("photon record of another telescope inside a telescope block")
                block["photons"].append(record)
            elif kind == "telescope_end" and block is not None:
                yield block
                block = None


def _photon_arrays(telescope: int, records: list) -> tuple[int, dict[str, np.ndarray]]:
    """Concatenate the photon records of one telescope block: (first_index, columns)."""
    chunks = [record for record in records if record["columns"]]
    if not chunks:
        return 0, {name: np.zeros(0, dtype=np.float32) for name in simulate.REQUIRED_PHOTON_COLUMNS}
    names = set(chunks[0]["columns"])
    if any(set(chunk["columns"]) != names for chunk in chunks):
        raise ValueError(f"telescope {telescope}: photon records have different columns")
    missing = [name for name in REQUIRED_COLUMNS if name not in names]
    if missing:
        raise ValueError(f"telescope {telescope}: photon columns lack {', '.join(missing)}")
    expected = first = chunks[0]["first_index"]
    for chunk in chunks:
        if chunk["first_index"] != expected:
            raise ValueError(
                f"telescope {telescope}: photon records are not contiguous "
                f"(first_index {chunk['first_index']}, expected {expected})"
            )
        expected += len(chunk["columns"]["x"])
    arrays = {
        name: np.concatenate([chunk["columns"][name] for chunk in chunks])
        for name in simulate.PHOTON_COLUMNS
        if name in names
    }
    return first, arrays


def _write_npz(path, results, model, seed, realized, run, pedestal, array_fields=None) -> None:
    """Write the results of ``obdeect camera run`` (layout in RUN_EPILOG)."""
    n = len(results)
    groups = len(model["trigger"]["groups"])
    n_pixels = len(model["pixels"]["id"])
    n_gains = len(model["electronics"]["gains"])
    n_samples = model["electronics"]["n_samples"]
    read = [i for i, result in enumerate(results) if result.samples is not None]
    readout_index = np.full(n, -1, dtype=np.int64)
    samples = np.zeros((len(read), n_gains, n_pixels, n_samples), np.uint16)
    for row, i in enumerate(read):
        readout_index[i] = row
        samples[row] = results[i].samples
    forced = [
        result.samples is not None and (is_pedestal or not result.triggered)
        for result, is_pedestal in zip(results, pedestal)
    ]
    arrays = {
        "seed": np.uint64(seed),
        "realized": np.bool_(realized),
        "run": np.int64(-1 if run is None else run),
        "nsb_scale": np.array([r.nsb_scale for r in results], dtype=np.float64),
        "camera_name": np.array(model["name"]),
        "pixel_id": np.asarray(model["pixels"]["id"], dtype=np.int64),
        "event": np.array([r.event for r in results], dtype=np.int64),
        "telescope": np.array([r.telescope for r in results], dtype=np.int64),
        "reuse": np.array([r.reuse for r in results], dtype=np.int64),
        "pedestal": np.array(pedestal, dtype=bool),
        "triggered": np.array([r.triggered for r in results], dtype=bool),
        "trigger_time": np.array([r.time for r in results], dtype=np.float64),
        "first_group": np.array([r.first_group for r in results], dtype=np.int64),
        "group_fired": np.array([r.group_fired for r in results], dtype=bool).reshape(n, groups),
        "group_time": np.array([r.group_time for r in results], dtype=np.float64).reshape(
            n, groups
        ),
        "rows": np.array([r.rows for r in results], dtype=np.int64),
        "weight_in": np.array([r.weight_in for r in results], dtype=np.float64),
        "weight_gap": np.array([r.weight_gap for r in results], dtype=np.float64),
        "weight_masked": np.array([r.weight_masked for r in results], dtype=np.float64),
        "weight_back": np.array([r.weight_back for r in results], dtype=np.float64),
        "photoelectrons_primary": np.array(
            [r.photoelectrons_primary for r in results], dtype=np.int64
        ),
        "photoelectrons_nsb": np.array([r.photoelectrons_nsb for r in results], dtype=np.int64),
        "pe_pixel": np.array([r.pixel_photoelectrons for r in results], dtype=np.uint32).reshape(
            n, n_pixels
        ),
        "pe_nsb_pixel": np.array(
            [r.pixel_nsb_photoelectrons for r in results], dtype=np.uint32
        ).reshape(n, n_pixels),
        "pe_first_time": np.array([r.pixel_first_time for r in results], dtype=np.float32).reshape(
            n, n_pixels
        ),
        "readout_start": np.array(
            [np.nan if r.readout_start is None else r.readout_start for r in results],
            dtype=np.float64,
        ),
        "readout_forced": np.array(forced, dtype=bool),
        "readout_index": readout_index,
        "samples": samples,
    }
    if array_fields is not None:
        arrays.update(array_fields)
    with open(path, "wb") as file:
        np.savez_compressed(file, **arrays)


def _compiled_camera(model, args, run, telescope, zenith=None):
    """Compile the camera of one telescope: realized with the stream's run (see RUN_EPILOG). The
    NSB scale is --nsb-scale, or the auto-scale at the zenith (--zenith-deg, else ``zenith``, rad).
    """
    if args.zenith_deg is not None:
        zenith = math.radians(args.zenith_deg)
    if args.nsb_scale is not None:
        zenith = None
    scale = {"nsb_scale": args.nsb_scale, "zenith": zenith}
    if args.nominal:
        return simulate.compile_camera(model, nominal=True, **scale)
    if run is None:
        # Without a run number only a model without active variations compiles (nominal).
        return simulate.compile_camera(model, **scale)
    return simulate.compile_camera(model, seed=args.seed, run=run, telescope=telescope, **scale)


def _forced_readout_time(args, model) -> float:
    """Readout time (ns, trigger-time equivalent) of untriggered telescopes (see RUN_EPILOG)."""
    if args.forced_readout_time is not None:
        return float(args.forced_readout_time)
    return float(model["electronics"]["trace_start"])


def _simulate_stream(args, model):
    """Simulate the telescope blocks of the stream: (results, pedestal flags, runs, cameras,
    positions, pointings of the events)."""
    selected = set(args.telescope) if args.telescope else None
    forced = _forced_readout_time(args, model) if args.readout_all else None
    cameras = {}
    zeniths = {}
    runs = set()
    results = []
    positions = {}
    pointings = {}
    seen = set()
    airmass = model["electronics"].get("nsb_autoscale_airmass", [0.0, 0.0])
    autoscale = airmass[0] != 0.0 and args.nsb_scale is None and args.zenith_deg is None
    for block in _telescope_blocks(args.input, selected):
        runs.add(block["run"])
        if len(runs) > 1:
            raise ValueError("the stream has more than one run record; one run is supported")
        key = (block["event"], block["telescope"], block["reuse"])
        if key in seen:
            raise ValueError(
                f"event {block['event']}: telescope {block['telescope']} with array index "
                f"{block['reuse']} occurs twice in the stream"
            )
        seen.add(key)
        if block["position"] is not None:
            positions.setdefault(block["telescope"], block["position"])
        if block["pointing"] is not None:
            pointings.setdefault(block["event"], block["pointing"])
        telescope = block["telescope"]
        zenith = block["pointing"][0] if block["pointing"] is not None else None
        if telescope not in cameras:
            cameras[telescope] = _compiled_camera(model, args, block["run"], telescope, zenith)
            zeniths[telescope] = zenith
        elif autoscale and zenith is not None and zeniths[telescope] is not None:
            if abs(zenith - zeniths[telescope]) > 1e-9:
                raise ValueError(
                    f"telescope {telescope} points at different zenith angles; the NSB "
                    "auto-scale needs one: give --zenith-deg or --nsb-scale"
                )
        camera = cameras[telescope]
        first_index, arrays = _photon_arrays(block["telescope"], block["photons"])
        results.append(
            simulate.simulate_telescope(
                camera,
                arrays,
                seed=args.seed,
                event=block["event"],
                telescope=block["telescope"],
                reuse=block["reuse"],
                first_index=first_index,
                include_nsb=args.nsb,
                allow_weighted=args.allow_weighted,
                forced_readout_time=forced,
            )
        )
    return results, cameras, runs, positions, pointings, selected


def _simulate_pedestals(args, model, runs, cameras):
    """Pedestal events of the telescopes in ``--telescope``: (results, flags)."""
    results = []
    run = next(iter(runs)) if runs else None
    forced = _forced_readout_time(args, model)
    empty = {name: np.zeros(0, dtype=np.float32) for name in simulate.REQUIRED_PHOTON_COLUMNS}
    for telescope in sorted(set(args.telescope)):
        if telescope not in cameras:
            cameras[telescope] = _compiled_camera(model, args, run, telescope)
        for number in range(args.pedestal_events):
            result = simulate.simulate_telescope(
                cameras[telescope],
                empty,
                seed=args.seed,
                event=PEDESTAL_EVENT_OFFSET + number,
                telescope=telescope,
                include_nsb=args.nsb,
                forced_readout_time=forced,
                calibration=True,
            )
            results.append(dataclasses.replace(result, event=number))
    return results, [True] * len(results)


ARRAY_SCHEMA = "obdeect.camera.array_trigger"
ARRAY_SCHEMA_MAJOR = "0"
ARRAY_FIELDS = ("array_accepted", "array_in_coincidence", "array_readout", "array_central_time")
_ARRAY_KEYS = {
    "schema",
    "schema_version",
    "name",
    "provenance",
    "telescopes",
    "groups",
    "wavefront_speed",
    "pointing_zenith",
    "pointing_azimuth",
}
_ARRAY_TELESCOPE_KEYS = {"telescope", "name", "x", "y", "z", "delay"}
_ARRAY_GROUP_KEYS = {"telescopes", "multiplicity", "window", "hard_stereo", "min_separation"}


@dataclasses.dataclass(frozen=True)
class _ArrayConfig:
    """Array trigger of one run: ``decide`` is the configuration of simulate.decide_array without
    pointing, ``delays`` the fixed telescope delays (ns, by id) and ``pointing`` the pointing
    override (zenith, azimuth in rad) or None for the pointing of the stream's event records."""

    decide: dict
    delays: dict
    pointing: tuple | None


def _keys_check(section: dict, allowed: set, where: str) -> None:
    unknown = sorted(set(section) - allowed)
    if unknown:
        raise ValueError(f"{where} has unknown keys {unknown}")


def _number_of(section: dict, key: str, where: str, default=None) -> float:
    if key not in section:
        if default is None:
            raise ValueError(f"{where} lacks '{key}'")
        return float(default)
    value = section[key]
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{where}: '{key}' must be a number, not {value!r}")
    return float(value)


def _integer_of(section: dict, key: str, where: str, default=None) -> int:
    value = _number_of(section, key, where, default)
    if not float(value).is_integer():
        raise ValueError(f"{where}: '{key}' must be an integer, not {value}")
    return int(value)


def _entries_of(document: dict, key: str, allowed: set, where: str) -> list:
    entries = document.get(key)
    if not isinstance(entries, list) or not entries:
        raise ValueError(f"{where}: '{key}' must be a non-empty list")
    for index, entry in enumerate(entries):
        if not isinstance(entry, dict):
            raise ValueError(f"{where}: {key}[{index}] must be an object")
        _keys_check(entry, allowed, f"{where}: {key}[{index}]")
    return entries


def _group_of(entry: dict, where: str) -> dict:
    members = entry.get("telescopes")
    if not isinstance(members, list) or not members:
        raise ValueError(f"{where}: 'telescopes' must be a non-empty list of ids")
    hard = entry.get("hard_stereo", False)
    if not isinstance(hard, bool):
        raise ValueError(f"{where}: 'hard_stereo' must be true or false")
    return {
        "telescopes": [_integer_of({"t": t}, "t", where) for t in members],
        "multiplicity": _integer_of(entry, "multiplicity", where),
        "window": _number_of(entry, "window", where),
        "hard_stereo": hard,
        "min_separation": _number_of(entry, "min_separation", where, default=0.0),
    }


def load_array_config(path) -> _ArrayConfig:
    """Read and validate an array configuration (schema obdeect.camera.array_trigger, major 0).

    Raises ValueError for a missing or unknown schema, unknown keys, and invalid values. The
    pointing is optional; when given, both pointing_zenith and pointing_azimuth (rad) are needed.
    """
    with open(path, encoding="utf-8") as file:
        document = json.load(file)
    where = str(path)
    if not isinstance(document, dict):
        raise ValueError(f"{where}: the array configuration must be a JSON object")
    _keys_check(document, _ARRAY_KEYS, where)
    if document.get("schema") != ARRAY_SCHEMA:
        raise ValueError(f"{where}: schema must be '{ARRAY_SCHEMA}'")
    version = str(document.get("schema_version", ""))
    if version.split(".")[0] != ARRAY_SCHEMA_MAJOR:
        raise ValueError(f"{where}: unsupported schema_version '{version}' (major 0 is read)")
    telescopes = []
    delays = {}
    for index, entry in enumerate(
        _entries_of(document, "telescopes", _ARRAY_TELESCOPE_KEYS, where)
    ):
        item = f"{where}: telescopes[{index}]"
        telescope = _integer_of(entry, "telescope", item)
        telescopes.append({
            "telescope": telescope,
            "x": _number_of(entry, "x", item),
            "y": _number_of(entry, "y", item),
            "z": _number_of(entry, "z", item),
        })
        delays[telescope] = _number_of(entry, "delay", item, default=0.0)
    groups = [
        _group_of(entry, f"{where}: groups[{index}]")
        for index, entry in enumerate(_entries_of(document, "groups", _ARRAY_GROUP_KEYS, where))
    ]
    decide = {"telescopes": telescopes, "groups": groups}
    if "wavefront_speed" in document:
        decide["wavefront_speed"] = _number_of(document, "wavefront_speed", where)
    pointing = None
    if ("pointing_zenith" in document) != ("pointing_azimuth" in document):
        raise ValueError(f"{where}: pointing_zenith and pointing_azimuth must be given together")
    if "pointing_zenith" in document:
        pointing = (
            _number_of(document, "pointing_zenith", where),
            _number_of(document, "pointing_azimuth", where),
        )
    return _ArrayConfig(decide=decide, delays=delays, pointing=pointing)


def _stream_array_config(telescopes, positions) -> _ArrayConfig:
    """Array of the stream without --array-config: the stream's telescope positions, one group
    per telescope (multiplicity 1), so every triggered telescope is read out; no delays."""
    no_position = [t for t in telescopes if t not in positions]
    if no_position:
        raise ValueError(
            f"telescopes {no_position} have no position in the stream (x_m, y_m, z_m); "
            "give --array-config"
        )
    return _ArrayConfig(
        decide={
            "telescopes": [
                {"telescope": t, "x": positions[t][0], "y": positions[t][1], "z": positions[t][2]}
                for t in telescopes
            ],
            "groups": [
                {"telescopes": [t], "multiplicity": 1, "window": 1.0, "hard_stereo": False}
                for t in telescopes
            ],
        },
        delays={},
        pointing=None,
    )


def _check_array_telescopes(array: _ArrayConfig, results) -> None:
    """Every telescope of the stream must be in the array configuration."""
    known = {int(t["telescope"]) for t in array.decide["telescopes"]}
    absent = sorted({r.telescope for r in results} - known)
    if absent:
        raise ValueError(f"--array-config lacks telescopes {absent} of the stream")


def _event_pointing(array: _ArrayConfig, event: int, pointings) -> tuple:
    """(zenith, azimuth) in rad of an event: the configuration override or the stream's pointing."""
    if array.pointing is not None:
        return array.pointing
    if event not in pointings:
        raise ValueError(
            f"event {event} has no pointing (zenith_rad, azimuth_rad); give pointing_zenith and "
            "pointing_azimuth in --array-config"
        )
    return pointings[event]


def _summaries(results, delays: dict) -> list:
    """Per-telescope summaries of the array decision (fixed delays from the configuration; the
    trigger times are in the event time frame, so the time origin is 0)."""
    summaries = []
    for result in results:
        summary = {
            "telescope": result.telescope,
            "triggered": bool(result.triggered),
            "trigger_bits": 1 if result.triggered else 0,
            "time_origin": 0.0,
            "delay": delays.get(result.telescope, 0.0),
        }
        if result.triggered:
            summary["trigger_time"] = float(result.time)
        summaries.append(summary)
    return summaries


def _decide_events(array: _ArrayConfig, results, pointings) -> dict:
    """Array decision of each array event: {(event, array index): (result indices, decision)}.
    The results of one stream event with the same array index form one array event."""
    events = {}
    for index, result in enumerate(results):
        events.setdefault((result.event, result.reuse), []).append(index)
    decisions = {}
    for key, indices in events.items():
        zenith, azimuth = _event_pointing(array, key[0], pointings)
        config = {**array.decide, "pointing_zenith": zenith, "pointing_azimuth": azimuth}
        summaries = _summaries([results[i] for i in indices], array.delays)
        decisions[key] = (indices, simulate.decide_array(config, summaries))
    return decisions


def _array_fields(results, decisions) -> dict:
    """Per telescope event (npz rows, stream events first): the array decision. Pedestal events
    (rows from n_stream on) are not decided: accepted and readout are False, the time is NaN."""
    n = len(results)
    fields = {
        "array_accepted": np.zeros(n, dtype=bool),
        "array_in_coincidence": np.zeros(n, dtype=bool),
        "array_readout": np.zeros(n, dtype=bool),
        "array_central_time": np.full(n, np.nan, dtype=np.float64),
    }
    for indices, decision in decisions.values():
        column = {telescope: k for k, telescope in enumerate(decision["telescopes"])}
        for i in indices:
            k = column[results[i].telescope]
            fields["array_accepted"][i] = decision["accepted"]
            fields["array_in_coincidence"][i] = decision["in_coincidence"][k]
            fields["array_readout"][i] = decision["readout"][k]
            fields["array_central_time"][i] = decision["central_time"][k]
    return fields


def _apply_readout_mask(results, n_stream: int, fields: dict) -> list:
    """Drop the readout of stream telescope events that the array decision does not read out."""
    masked = []
    for index, result in enumerate(results):
        if index < n_stream and not fields["array_readout"][index] and result.samples is not None:
            result = dataclasses.replace(result, samples=None, readout_start=None)
        masked.append(result)
    return masked


def _write_eventio(path, args, model, stream_results, run, array, decisions, pointings) -> int:
    """Write the stream events as EventIO (layout in RUN_EPILOG); returns the number of events."""
    for event, reuse in decisions:
        if reuse != 0:
            raise ValueError(f"EventIO output needs array index 0 (event {event} has {reuse})")
    pointing_values = {_event_pointing(array, event, pointings) for event, _ in decisions}
    if len(pointing_values) > 1:
        raise ValueError(
            "the pointing differs between events; EventIO needs one array pointing: "
            "give --array-config with pointing_zenith and pointing_azimuth"
        )
    zenith, azimuth = next(iter(pointing_values)) if pointing_values else (0.0, 0.0)
    telescope_ids = [int(t["telescope"]) for t in array.decide["telescopes"]]
    sampling_rate = float(model["electronics"]["sampling_rate"])
    writer = _core.EventioWriter(str(path))
    try:
        header = {**array.decide, "pointing_zenith": zenith, "pointing_azimuth": azimuth}
        writer.write_run(1 if run is None else run, 0, "", "", header)
        for telescope in telescope_ids:
            writer.write_telescope(model, telescope, args.focal_length)
        local_count = {}
        for (event, _), (indices, decision) in decisions.items():
            event_results = [stream_results[i] for i in indices]
            read_out = {
                telescope
                for telescope, flag in zip(decision["telescopes"], decision["readout"])
                if flag
            }
            readouts = []
            for r in event_results:
                if r.telescope not in read_out:
                    continue
                if r.samples is None or r.readout_start is None:
                    raise ValueError(f"event {event}: telescope {r.telescope} has no readout")
                count = local_count.get(r.telescope, 0)
                local_count[r.telescope] = count + 1
                readouts.append({
                    "telescope": r.telescope,
                    "local_count": count,
                    "start_bin": int(round((r.readout_start - r.grid_origin) * sampling_rate)),
                    "readout_time": float(r.readout_start),
                    "relative_trigger_time": float(r.time - r.readout_start),
                    "samples": r.samples,
                })
            event_config = {**array.decide, "pointing_zenith": zenith, "pointing_azimuth": azimuth}
            writer.write_event(
                event, event_config, _summaries(event_results, array.delays), readouts
            )
    finally:
        writer.close()
    return len(decisions)


def _run(args) -> int:
    model = camera_model.load(args.model)
    stream_results, cameras, runs, positions, pointings, selected = _simulate_stream(args, model)
    results = list(stream_results)
    pedestal = [False] * len(stream_results)
    if args.pedestal_events:
        pedestal_results, flags = _simulate_pedestals(args, model, runs, cameras)
        results.extend(pedestal_results)
        pedestal.extend(flags)
    if selected and not args.pedestal_events:
        for telescope in sorted(selected - {result.telescope for result in stream_results}):
            print(
                f"obdeect camera run: telescope {telescope} is not in the stream", file=sys.stderr
            )
    realized = bool(cameras) and all(camera.realized for camera in cameras.values())
    run = next(iter(runs)) if runs else None
    array = None
    if args.array_config:
        array = load_array_config(args.array_config)
        _check_array_telescopes(array, stream_results)
    fields = None
    decisions = None
    if array is not None or args.eventio:
        if array is None:
            array = _stream_array_config(sorted({r.telescope for r in stream_results}), positions)
        decisions = _decide_events(array, stream_results, pointings)
    if args.array_config:
        fields = _array_fields(results, decisions)
        results = _apply_readout_mask(results, len(stream_results), fields)
    _write_npz(args.output, results, model, args.seed, realized, run, pedestal, fields)
    triggered = sum(result.triggered for result in results)
    read_out = sum(result.samples is not None for result in results)
    print(
        f"obdeect camera run: {len(results)} telescope events, {triggered} triggered, "
        f"{read_out} read out, written to {args.output}"
    )
    if args.eventio:
        events = _write_eventio(
            args.eventio, args, model, stream_results, run, array, decisions, pointings
        )
        print(f"obdeect camera run: {events} array events written to {args.eventio}")
    return 0


def _validate_options(args) -> None:
    """Options that depend on each other (ValueError)."""
    if args.nsb_scale is not None and args.zenith_deg is not None:
        raise ValueError("--nsb-scale and --zenith-deg conflict: give one of them")
    if args.zenith_deg is not None and not (0.0 <= args.zenith_deg <= 90.0):
        raise ValueError("--zenith-deg must be from 0 to 90")
    if args.nsb_scale is not None and not (args.nsb_scale >= 0.0):
        raise ValueError("--nsb-scale must be >= 0")
    if args.pedestal_events < 0:
        raise ValueError("--pedestal-events must not be negative")
    if args.pedestal_events and not args.telescope:
        raise ValueError("--pedestal-events needs --telescope (the telescopes to simulate)")
    if args.forced_readout_time is not None and not (args.readout_all or args.pedestal_events):
        raise ValueError("--forced-readout-time needs --readout-all or --pedestal-events")
    if args.eventio and args.focal_length is None:
        raise ValueError("--eventio needs --focal-length (m)")
    if args.focal_length is not None and not (args.focal_length > 0):
        raise ValueError("--focal-length must be positive")
    if args.array_config and args.readout_all:
        raise ValueError(
            "--array-config conflicts with --readout-all: the array decision reads out triggered "
            "telescopes only"
        )


def run(argv: list[str]) -> int:
    """``obdeect camera run``."""
    parser = argparse.ArgumentParser(
        prog="obdeect camera run",
        description=(
            "simulate the cameras of a photon stream (camera frame) with a native camera model: "
            "detection, electronics, local trigger and readout of each telescope event; "
            "optionally pedestal events and EventIO output."
        ),
        epilog=RUN_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("model", help="camera model file (.json)")
    parser.add_argument("input", help="photon stream (.pst) in the camera frame, or - for stdin")
    parser.add_argument("--seed", type=int, required=True, help="random seed (0 to 2^64 - 1)")
    parser.add_argument(
        "--telescope",
        type=int,
        action="append",
        metavar="ID",
        help="simulate only this telescope id (repeat for several; default: all). Required "
        "with --pedestal-events",
    )
    parser.add_argument(
        "--nsb", action="store_true", help="add night-sky background from the model's nsb_rate"
    )
    parser.add_argument(
        "--nsb-scale",
        type=float,
        default=None,
        metavar="X",
        help="multiply the NSB rate of every pixel by X (dimensionless, >= 0; default 1 unless the "
        "model has a zenith auto-scale)",
    )
    parser.add_argument(
        "--zenith-deg",
        type=float,
        default=None,
        metavar="DEG",
        help="telescope zenith angle (deg, 0 to 90) for the model's NSB zenith auto-scale; "
        "default: the pointing of the stream's event records",
    )
    parser.add_argument(
        "--nominal",
        action="store_true",
        help="skip the realization of the run-level variations (debugging; records realized = "
        "False)",
    )
    parser.add_argument(
        "--allow-weighted",
        action="store_true",
        help="accept fractional (efficiency-corrected) photon weights; their photoelectron "
        "fluctuations are larger than those of unthinned light",
    )
    parser.add_argument(
        "--readout-all",
        action="store_true",
        help="read out every telescope event: untriggered telescopes at --forced-readout-time",
    )
    parser.add_argument(
        "--forced-readout-time",
        type=float,
        default=None,
        metavar="NS",
        help="readout time (ns, trigger-time equivalent) of untriggered telescopes (default: the "
        "model's trace_start)",
    )
    parser.add_argument(
        "--pedestal-events",
        type=int,
        default=0,
        metavar="N",
        help="simulate N events without photons for each telescope in --telescope",
    )
    parser.add_argument(
        "--eventio",
        metavar="OUT.simtel",
        help="also write the read-out telescope events as sim_telarray-compatible EventIO",
    )
    parser.add_argument(
        "--focal-length",
        type=float,
        default=None,
        metavar="M",
        help="telescope focal length (m) for the EventIO camera settings",
    )
    parser.add_argument(
        "--array-config",
        metavar="CONFIG.json",
        help="array configuration (schema obdeect.camera.array_trigger): telescopes with x, y, z "
        "(m), delays and groups; the array decision sets the readout (see RUN_EPILOG)",
    )
    parser.add_argument("--output", required=True, metavar="OUT.npz", help="output file (.npz)")
    args = parser.parse_args(argv)
    try:
        _validate_options(args)
        return _run(args)
    except (OSError, ValueError, TypeError, RuntimeError) as error:
        print(f"obdeect camera run: {error}", file=sys.stderr)
        return 1


group = Group(
    package="obdeect.camera",
    help="camera response: native camera models, photoelectrons, electronics and triggers",
    commands={
        "check": Command("validate a native camera model and print a summary", function=check),
        "run": Command(
            "simulate the telescope cameras of a photon stream and write triggers and samples",
            function=run,
        ),
    },
)
