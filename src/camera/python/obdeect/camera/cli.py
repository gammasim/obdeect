"""Commands of ``obdeect camera``.

``check MODEL`` reads a camera model (JSON), checks its structure and values and prints
a summary.

``build-model`` builds a camera model from resolved simulation-model bundles (telescope bundle,
site bundle) and writes it as JSON.

``run MODEL INPUT --seed N --output OUT.npz`` simulates every telescope event of a photon stream
(camera frame C) with the camera model and writes the trigger results and readout samples. With
``--eventio OUT.simtel`` it also writes the read-out telescope events as EventIO in the hessio
layout.
"""

import argparse
import copy
import dataclasses
import json
import math
import sys
from argparse import Namespace
from collections import deque
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from pathlib import Path
from typing import Any

import numpy as np
from obdeect.camera import _core, simulate
from obdeect.camera import bundle as bundle_model
from obdeect.camera import model as camera_model
from obdeect.stream.cli import Command, Group
from obdeect.stream.stream import FRAMES, Reader

CAMERA_FRAME = FRAMES["camera"]
FRAME_NAMES = {number: name for name, number in FRAMES.items()}
# EventIO blocks of the CORSIKA input kept as blob records: InputCard, AtmosphericProfile.
INPUT_BLOCK_TYPES = (1212, 1216)
REQUIRED_COLUMNS = simulate.REQUIRED_PHOTON_COLUMNS

# Event key of the pedestal events (``--pedestal-events``): the event numbers of these events are
# 0, 1, ... (the npz ``event`` column); their random keys use this offset, so they never share a
# key with a stream event of the same run.
PEDESTAL_EVENT_OFFSET = 2**31
# Telescope ids of the simulation metadata (EventIO small ids; no id reaches the global -1).
MAX_HISTORY_TELESCOPE_ID = 32767

RUN_EPILOG = """\
Input: a photon stream (.pst, or - for stdin) with photons in the camera frame (C, frame 3) and
the columns x y cx cy cz t w wavelength (cz is required: without it the stream means downward
photons, which the camera rejects). Other columns (z, zem, p, path) are not used by the camera.
The stream has one run record at most (more is an error, whatever the run numbers and the
telescopes selected). Each telescope block of the stream (telescope record up to its telescope_end)
is one telescope event; its array_index is the reuse index. Without --array-config every telescope
that triggers on its own is read out. With --array-config (ARRAY.json, schema
obdeect.camera.array_trigger, version 0.1.0; documented in docs/camera/array-trigger.md) the
telescope events of one stream
event with the same array index form one array event, decided with obdeect.camera.simulate.
decide_array. Only the telescopes of the decision's readout mask are read out (their samples and
readout window are kept; the others have readout_index -1). Pedestal events are not decided.

Efficiency status: the efficiency_status records of the stream (run level, and telescope level,
which overrides the run level per factor; docs/stream/efficiency-status.md) say which factors
upstream modules applied. The camera applies qe and camera_filter itself: absent or pending, in
full; envelope, divided by the bound of the record (the photon probability is factor / bound, so a
probability above 1 or a wavelength outside the bound is an error); applied, rejected (the camera
would apply the factor twice). camera_transmission (the model's constant
entrance.transmission) is applied by the camera when it is absent or pending, and not
when it is applied upstream (the ray tracing applied it); envelope is rejected. The other factors
of camera-frame photons (atmosphere, mirror_reflectivity, telescope_transmission,
telescope_transmission_constant, wavelength, scattering) must be applied when they are named, and
atmosphere must be applied whenever the stream has an efficiency status. Other factor names are
rejected. The camera writes no efficiency_status record: its output is not a stream.

Channel variations: the run-level variations of the model (QE, gain, pedestal, threshold, ... and
the pixel current limit) are realized for each telescope with realize_run. The key is --seed, the
run_number of the stream's run record and the telescope id; the same key gives the same camera,
other keys give other cameras. A model with active variations needs a run record with run_number,
otherwise the command fails. --nominal skips the realization (debugging only); the output then
records realized = False.

Telescope pointing: the array decision (central times), the EventIO header and the NSB zenith
auto-scale need the pointing of the telescopes, in the simtools convention of ray tracing (zenith
from the vertical, azimuth from north towards east). It is, in this order: --pointing-zenith-deg
and --pointing-azimuth-deg (deg), pointing_zenith and pointing_azimuth of --array-config (rad;
not both), or the run keys telescope_pointing_zenith_rad and telescope_pointing_azimuth_rad of the
stream. The shower direction of the event records (zenith_rad, azimuth_rad: CORSIKA EVTH, PHIP) is
never used. Without a pointing these outputs fail with an error.

Night-sky background: --nsb adds the NSB of the model (nsb_rate per pixel, times the collection
efficiency and the pixel relative QE). The NSB scale is --nsb-scale X (dimensionless, >= 0) or, when
the model has an NSB zenith auto-scale (conditions.night_sky.airmass_scaling), the scale of the
telescope zenith angle --zenith-deg; the zenith defaults to the telescope pointing zenith (above).
The two options conflict. Default: scale 1 (the model has no auto-scale).

Readout of untriggered telescopes:
  --readout-all          read out every telescope event: triggered telescopes at their trigger
                         time, untriggered ones at --forced-readout-time (default: the start of
                         the trace, model trace_start). Times of the readout are ADC-frame times.
  --pedestal-events N    simulate N events without photons for each telescope in --telescope
                         (calibration-like events: read out at the forced time, NSB as --nsb says).
                         Their cameras take the run number, the telescope pointing (NSB auto-scale)
                         and the run-level efficiency status of the stream, as the stream
                         telescopes do, also for a telescope without a block in the stream. These
                         rows are marked pedestal = True; their event is 0, 1, ... .

EventIO (--eventio OUT.simtel): run header, MC run header, the input card (1212) and atmospheric
profile (1216) of the CORSIKA input if the stream has them (verbatim), camera and telescope
descriptions of each telescope of the stream, and, as sim_telarray, one array event (with its
trigger information, photo-electron sum and read-out telescope events) per stream event with a
triggered telescope; MC shower and MC event for every stream event with an MC truth. Tracking
positions for all telescopes of the array. Without --array-config the telescope positions (m,
ground frame) come from the stream, and every triggered telescope is read out. With --array-config
the positions, delays and groups come from the file. The pointing is the telescope pointing (see
above); EventIO needs one for the whole run. The stream must have one array index (0) per event.
Pedestal events are not written to EventIO. --readout-all cannot be combined with --array-config.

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
  skipped                  bool (N), True for a telescope event below the skip cut
                           (run.min_photons, run.min_photoelectrons): no electronics,
                           NSB, trigger or readout; calibration events are never skipped
  time_origin              float64 (N), ns, photon frame: the event's time origin t0, the median
                           primary photoelectron arrival minus fadc_delay;
                           0 without photoelectrons, minus fadc_delay for calibration events
  trigger_time             float64 (N), ns, earliest group trigger, from time_origin (ADC
                           time frame: photon time = trigger_time + time_origin); NaN if not
                           triggered
  first_group              int64 (N), group of trigger_time
  group_fired              bool (N, G)
  group_time               float64 (N, G), ns from time_origin; NaN where the group did not fire
  rows                     int64 (N), photon rows
  weight_in, weight_gap,   float64 (N), photons: total, outside the pixels, in disabled pixels,
  weight_masked,           from behind the pixel surface
  weight_back
  photons_fiducial         float64 (N), only when the stream gives photons_fiducial (telescope_end):
                           photons at the fiducial sphere, the count of the skip cut; NaN for
                           the events without it
  photoelectrons_primary   int64 (N), primary photoelectrons
  photoelectrons_nsb       int64 (N), night-sky background photoelectrons (with --nsb)
  pe_pixel                 uint32 (N, pixels), primary photoelectrons per pixel
  pe_nsb_pixel             uint32 (N, pixels), night-sky background photoelectrons per pixel
  pe_first_time            float32 (N, pixels), ns, photon frame: earliest primary photoelectron
                           after jitter; NaN where the pixel has none
  readout_start            float64 (N), ns, photon frame: t0 + the readout window start
                           (time origin + start bin x sample interval); NaN if not read out
  readout_forced           bool (N), True when read out at the forced time (not triggered, or a
                           pedestal event)
  readout_index            int64 (N), row of samples for this event, -1 if not read out
  samples                  uint16 (M, gains, pixels, samples), high gain first

With --trigger-only the per-pixel arrays pe_pixel, pe_nsb_pixel and pe_first_time are not written,
no event is read out (readout_index is -1, readout_start NaN) and samples is empty (M = 0); all
other arrays are as without the option.

With --array-config the npz has the array decision of each telescope event (stream events; the
pedestal events have False and NaN):
  array_accepted           bool (N), the array decision of the telescope's array event accepted
  array_in_coincidence     bool (N), the telescope is a triggered member of a satisfied group
  array_readout            bool (N), the telescope is in the readout mask (its samples are kept
                           only then)
  array_central_time       float64 (N), ns, central time of the telescope relative to the earliest
                           triggered telescope of its array event (that one at 0, as in the
                           EventIO central event); NaN if not triggered
"""


def check(argv: list[str]) -> int:
    """``obdeect camera check``."""
    parser = argparse.ArgumentParser(
        prog="obdeect camera check", description="validate a camera model"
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


RUN_POINTING_KEYS = ("telescope_pointing_zenith_rad", "telescope_pointing_azimuth_rad")


def build_model(argv: list[str]) -> int:
    """``obdeect camera build-model``: write a camera model built from resolved bundles."""
    parser = argparse.ArgumentParser(
        prog="obdeect camera build-model",
        description="build a camera model from a resolved telescope bundle and its site bundle",
    )
    parser.add_argument("--bundle", required=True, help="resolved bundle of the telescope")
    parser.add_argument("--site-bundle", help="resolved bundle of the telescope site (required)")
    parser.add_argument("--analog-step", type=float, required=True, help="analog step (ns)")
    parser.add_argument("--trace-start", type=float, required=True, help="trace start (ns)")
    parser.add_argument(
        "--night-sky-scaling",
        type=float,
        default=None,
        help="night-sky pixel-rate factor replacing the site value (default: the site value)",
    )
    parser.add_argument(
        "--ignore",
        action="append",
        default=[],
        metavar="PATH",
        help="canonical path of an active unsupported feature to drop (repeatable)",
    )
    parser.add_argument("--output", required=True, help="camera model file to write (.json)")
    args = parser.parse_args(argv)
    try:
        model = bundle_model.camera_model_from_bundle(
            args.bundle,
            analog_step_ns=args.analog_step,
            trace_start_ns=args.trace_start,
            site_bundle_dir=args.site_bundle,
            night_sky_scaling=args.night_sky_scaling,
            ignore_unsupported=args.ignore,
        )
        _core.validate_model(model)
    except (OSError, ValueError, KeyError) as error:
        print(f"obdeect camera build-model: {error}", file=sys.stderr)
        return 1
    text = json.dumps(model, sort_keys=True, indent=1) + "\n"
    Path(args.output).write_text(text, encoding="utf-8")
    return 0


def _run_pointing(metadata):
    """(zenith, azimuth) in rad of the telescopes from a run record (the keys ray tracing reads,
    simtools convention), or None when it has none. The shower direction is never read here."""
    present = [key in metadata for key in RUN_POINTING_KEYS]
    if not any(present):
        return None
    if not all(present):
        raise ValueError(f"run record: give both {' and '.join(RUN_POINTING_KEYS)} or neither")
    return float(metadata[RUN_POINTING_KEYS[0]]), float(metadata[RUN_POINTING_KEYS[1]])


def _position(metadata):
    """(x, y, z) in m of a telescope record (ground frame), or None when it has none."""
    if all(key in metadata for key in ("x_m", "y_m", "z_m")):
        return float(metadata["x_m"]), float(metadata["y_m"]), float(metadata["z_m"])
    return None


def _status_entries(metadata) -> dict[str, dict[str, Any]]:
    """Factor -> {state, wavelength_nm, value} of an efficiency_status record (the reader has
    checked the record; a factor without a state is pending)."""
    names = [name.strip() for name in str(metadata.get("factors", "")).split(",") if name.strip()]
    return {
        name: {
            "state": str(metadata.get(f"{name}.state", "pending")),
            "wavelength_nm": metadata.get(f"{name}.wavelength_nm"),
            "value": metadata.get(f"{name}.value"),
        }
        for name in names
    }


# Efficiency factors that the camera applies itself (docs/stream/efficiency-status.md): absent or
# pending, the camera applies the factor in full; envelope, it applies the factor divided by its
# bound; applied, it is rejected (the camera would apply the factor again).
CAMERA_FACTORS = ("qe", "camera_filter")
# The constant camera transmission: applied by the camera when absent or pending, not when applied
# upstream (then the camera uses 1); an envelope is rejected.
CAMERA_TRANSMISSION = "camera_transmission"
# Factors of camera-frame photons that the camera does not apply: they must be applied upstream
# (absent is accepted, except for atmosphere, see _envelopes).
UPSTREAM_FACTORS = (
    "atmosphere",
    "camera_window",
    "mirror_reflectivity",
    "scattering",
    "telescope_transmission",
    "telescope_transmission_constant",
    "wavelength",
)


def _bound(where: str, name: str, entry: dict, wavelengths) -> tuple[list[float], list[float]]:
    """The envelope (wavelength_nm, bound) of a camera factor in state envelope; ValueError unless
    the table is valid and the photon wavelengths lie inside it."""
    nodes, values = entry["wavelength_nm"], entry["value"]
    if nodes is None or values is None:
        raise ValueError(f"{where}: {name} is envelope but has no {name}.wavelength_nm and value")
    nodes = np.atleast_1d(np.asarray(nodes, dtype=np.float64))
    values = np.atleast_1d(np.asarray(values, dtype=np.float64))
    valid = (
        nodes.size == values.size > 0
        and bool(np.all(np.isfinite(nodes)))
        and bool(np.all(np.diff(nodes) > 0.0))
        and bool(np.all(np.isfinite(values)))
        and bool(np.all(values > 0.0))
    )
    if not valid:
        raise ValueError(
            f"{where}: the envelope of {name} needs increasing wavelengths and positive values "
            "of the same length"
        )
    if wavelengths is not None and wavelengths.size:
        low, high = float(wavelengths.min()), float(wavelengths.max())
        if low < nodes[0] or high > nodes[-1]:
            raise ValueError(
                f"{where}: photon wavelengths [{low:g}, {high:g}] nm lie outside the envelope of "
                f"{name} [{nodes[0]:g}, {nodes[-1]:g}] nm"
            )
    return nodes.tolist(), values.tolist()


def _envelopes(status: dict, telescope: int, wavelengths=None) -> dict:
    """Efficiency bounds of the camera factors of one telescope event.

    ``status`` is the efficiency status of the event (run status overridden by the telescope
    status). Returns {factor: (wavelength_nm, bound)} for the camera factors in state envelope;
    absent and pending camera factors are applied in full. Raises ValueError for a status the
    camera cannot apply: an unknown factor, a camera factor in state applied, an upstream factor
    that is not applied, a status without atmosphere, or an invalid envelope or photon wavelengths
    outside it (``wavelengths``, nm).
    """
    where = f"telescope {telescope}"
    if status and "atmosphere" not in status:
        raise ValueError(
            f"{where}: the efficiency status lacks atmosphere, which must be applied upstream "
            "for camera-frame photons"
        )
    envelopes = {}
    for name, entry in status.items():
        state = entry["state"]
        if name in CAMERA_FACTORS:
            if state == "applied":
                raise ValueError(
                    f"{where}: the efficiency status says {name} is applied; the camera applies "
                    f"{name} itself and cannot apply it again"
                )
            if state == "envelope":
                envelopes[name] = _bound(where, name, entry, wavelengths)
        elif name == CAMERA_TRANSMISSION:
            if state == "envelope":
                raise ValueError(
                    f"{where}: camera_transmission has an envelope; the camera does not divide "
                    "its constant factor by an envelope (use applied or pending)"
                )
        elif name in UPSTREAM_FACTORS:
            if state != "applied":
                raise ValueError(
                    f"{where}: the efficiency status says {name} is {state}; the camera does not "
                    f"apply {name}, so it must be applied upstream"
                )
        else:
            raise ValueError(
                f"{where}: unknown efficiency factor '{name}' (the camera accepts "
                f"{', '.join(CAMERA_FACTORS + (CAMERA_TRANSMISSION,) + UPSTREAM_FACTORS)})"
            )
    return envelopes


def _upstream_camera_transmission(status: dict) -> bool:
    """True if the efficiency status says camera_transmission is applied upstream (the camera then
    uses 1 for it). Absent or pending: the camera applies the model's constant."""
    return status.get(CAMERA_TRANSMISSION, {}).get("state") == "applied"


def _envelope_key(envelopes: dict) -> tuple:
    """Hashable key of the envelopes of a camera (cameras are compiled per key)."""
    return tuple(
        sorted((name, tuple(nodes), tuple(values)) for name, (nodes, values) in envelopes.items())
    )


def _telescope_blocks(path, selected, info: dict[str, Any]) -> Iterator[dict[str, Any]]:
    """Yield the telescope blocks of a stream.

    Each block is a dict with event, telescope, reuse, position (x, y, z in m, None if absent)
    and status (efficiency status of the telescope: the run status overridden by the telescope
    status, see ``_envelopes``), and the photon records of the block.

    ``info`` receives the run: run (run_number of the run record, None if absent), run_pointing
    ((zenith, azimuth) rad of the run record, None if absent) and run_status (the run-level
    efficiency status). A stream has one run record at most; this is checked on all records,
    before the telescopes are selected. Blocks of telescopes not in ``selected`` (None: all) are
    skipped. Photon records must be in the camera frame.
    """
    event_index = -1
    event: int | None = None
    block: dict[str, Any] | None = None
    runs = 0
    with Reader(path) as reader:
        for record in reader:
            kind = record["type"]
            if kind == "run":
                runs += 1
                if runs > 1:
                    raise ValueError(
                        "the stream has more than one run record; obdeect camera reads one run"
                    )
                run = record["metadata"].get("run_number")
                info["run"] = None if run is None else int(run)
                info["run_pointing"] = _run_pointing(record["metadata"])
            elif kind == "efficiency_status":
                if event is None:
                    info["run_status"].update(_status_entries(record["metadata"]))
                elif block is not None:
                    block["telescope_status"].update(_status_entries(record["metadata"]))
            elif kind == "blob":
                if record["eventio_type"] in INPUT_BLOCK_TYPES:
                    info.setdefault("input_blocks", []).append(record)
            elif kind == "event":
                event_index += 1
                event = int(record["metadata"].get("event_number", event_index))
                info.setdefault("events", {})[event] = dict(record["metadata"])
            elif kind == "telescope":
                metadata = record["metadata"]
                if "telescope_id" not in metadata:
                    raise ValueError("telescope record lacks telescope_id")
                if event is None:
                    raise ValueError("telescope record outside an event")
                telescope = int(metadata["telescope_id"])
                if selected is None or telescope in selected:
                    block = {
                        "event": event,
                        "telescope": telescope,
                        "reuse": int(metadata.get("array_index", 0)),
                        "position": _position(metadata),
                        "telescope_status": {},
                        "photons": [],
                        "photons_fiducial": None,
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
                block["status"] = {**info["run_status"], **block.pop("telescope_status")}
                if "photons_fiducial" in record["metadata"]:
                    block["photons_fiducial"] = _photons_fiducial(
                        record["metadata"]["photons_fiducial"], block["telescope"]
                    )
                yield block
                block = None


def _photons_fiducial(value, telescope: int) -> float:
    """The photons_fiducial of a telescope_end record: a finite number >= 0."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"telescope {telescope}: photons_fiducial must be a number")
    value = float(value)
    if not (math.isfinite(value) and value >= 0.0):
        raise ValueError(f"telescope {telescope}: photons_fiducial must be finite and >= 0")
    return value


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


def _write_npz(
    path, results, model, seed, realized, run, pedestal, array_fields=None, trigger_only=False
) -> None:
    """Write the results of ``obdeect camera run`` (layout in RUN_EPILOG)."""
    n = len(results)
    groups = len(model["camera"]["trigger"]["groups"])
    n_pixels = len(model["camera"]["pixels"]["layout"]["id"])
    n_gains = len(model["camera"]["signal_chain"]["gain_channels"])
    n_samples = model["camera"]["readout"]["window"]["bins"]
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
    arrays: dict[str, Any] = {
        "seed": np.uint64(seed),
        "realized": np.bool_(realized),
        "run": np.int64(-1 if run is None else run),
        "nsb_scale": np.array([r.nsb_scale for r in results], dtype=np.float64),
        "camera_name": np.array(model["name"]),
        "pixel_id": np.asarray(model["camera"]["pixels"]["layout"]["id"], dtype=np.int64),
        "event": np.array([r.event for r in results], dtype=np.int64),
        "telescope": np.array([r.telescope for r in results], dtype=np.int64),
        "reuse": np.array([r.reuse for r in results], dtype=np.int64),
        "pedestal": np.array(pedestal, dtype=bool),
        "triggered": np.array([r.triggered for r in results], dtype=bool),
        "skipped": np.array([r.skipped for r in results], dtype=bool),
        "time_origin": np.array([r.time_origin for r in results], dtype=np.float64),
        "trigger_time": np.array([r.time for r in results], dtype=np.float64),
        "first_group": np.array([r.first_group for r in results], dtype=np.int64),
        "group_fired": np.array([r.group_fired for r in results], dtype=bool).reshape(n, groups),
        "group_time": np.array([r.group_time for r in results], dtype=np.float64).reshape(
            n, groups
        ),
        "rows": np.array([r.rows for r in results], dtype=np.int64),
        "weight_in": np.array([r.weight_in for r in results], dtype=np.float64),
        **(
            {"photons_fiducial": np.array([r.photons_fiducial for r in results], dtype=np.float64)}
            if any(not math.isnan(r.photons_fiducial) for r in results)
            else {}
        ),
        "weight_gap": np.array([r.weight_gap for r in results], dtype=np.float64),
        "weight_masked": np.array([r.weight_masked for r in results], dtype=np.float64),
        "weight_back": np.array([r.weight_back for r in results], dtype=np.float64),
        "photoelectrons_primary": np.array(
            [r.photoelectrons_primary for r in results], dtype=np.int64
        ),
        "photoelectrons_nsb": np.array([r.photoelectrons_nsb for r in results], dtype=np.int64),
        "readout_start": np.array(
            [
                np.nan if r.readout_start is None else r.readout_start + r.time_origin
                for r in results
            ],
            dtype=np.float64,
        ),
        "readout_forced": np.array(forced, dtype=bool),
        "readout_index": readout_index,
        "samples": samples,
    }
    if not trigger_only:
        arrays["pe_pixel"] = np.array(
            [r.pixel_photoelectrons for r in results], dtype=np.uint32
        ).reshape(n, n_pixels)
        arrays["pe_nsb_pixel"] = np.array(
            [r.pixel_nsb_photoelectrons for r in results], dtype=np.uint32
        ).reshape(n, n_pixels)
        arrays["pe_first_time"] = np.array(
            [r.pixel_first_time for r in results], dtype=np.float32
        ).reshape(n, n_pixels)
    if array_fields is not None:
        arrays.update(array_fields)
    with open(path, "wb") as file:
        np.savez_compressed(file, **arrays)


def _compiled_camera(
    model,
    args: Namespace,
    run,
    telescope,
    zenith=None,
    envelopes=None,
    upstream_transmission=False,
):
    """Compile the camera of one telescope: realized with the stream's run (see RUN_EPILOG). The
    NSB scale is --nsb-scale, or the auto-scale at the zenith (--zenith-deg, else ``zenith``, rad).
    ``envelopes`` are the efficiency bounds of the camera factors (see ``_envelopes``).
    ``upstream_transmission``: camera_transmission is applied upstream, so the camera uses 1."""
    if upstream_transmission:
        model = copy.deepcopy(model)
        model["camera"]["entrance"]["transmission"] = 1.0
    if args.zenith_deg is not None:
        zenith = math.radians(args.zenith_deg)
    if args.nsb_scale is not None:
        zenith = None
    scale: dict[str, Any] = {
        "nsb_scale": args.nsb_scale,
        "zenith": zenith,
        "envelopes": envelopes or None,
    }
    if args.nominal:
        return simulate.compile_camera(model, nominal=True, **scale)
    if run is None:
        # Without a run number only a model without active variations compiles (nominal).
        return simulate.compile_camera(model, **scale)
    seed = int(args.seed) if args.seed is not None else None
    return simulate.compile_camera(
        model,
        seed=seed,
        run=int(run),
        telescope=None if telescope is None else int(telescope),
        **scale,
    )


def _cached_camera(cameras, model, args, run, telescope, zenith, envelopes, upstream):
    key = (telescope, _envelope_key(envelopes), upstream)
    if key not in cameras:
        cameras[key] = _compiled_camera(model, args, run, telescope, zenith, envelopes, upstream)
    return cameras[key]


class CameraModels:
    """The camera model of each telescope of a run: ``--telescope-model ID=FILE`` for a telescope,
    else the positional model. Indexing by telescope id gives its model."""

    def __init__(self, default, by_id):
        self._default = default
        self._by_id = by_id

    def __getitem__(self, telescope):
        model = self._by_id.get(telescope, self._default)
        if model is None:
            raise ValueError(
                f"no camera model for telescope {telescope}: give --telescope-model "
                f"{telescope}=FILE (or a positional model for all telescopes)"
            )
        return model

    def single(self):
        """The one camera model of the run; the npz output holds one camera only."""
        models = [m for m in [self._default, *self._by_id.values()] if m is not None]
        first = json.dumps(models[0], sort_keys=True)
        if any(json.dumps(m, sort_keys=True) != first for m in models[1:]):
            raise ValueError(
                "the npz output (--output) needs one camera model for all telescopes; "
                "mixed arrays write EventIO (--eventio) only"
            )
        return models[0]


def _load_camera_models(args) -> CameraModels:
    """Load the positional model and the --telescope-model files (each file once)."""
    loaded = {}

    def load(path):
        if path not in loaded:
            loaded[path] = camera_model.load(path)
        return loaded[path]

    by_id = {}
    for entry in args.telescope_model or []:
        telescope, separator, path = entry.partition("=")
        if not separator or not telescope.isdigit():
            raise ValueError(f"--telescope-model needs ID=FILE, got {entry!r}")
        by_id[int(telescope)] = load(path)
    default = load(args.model) if args.model else None
    return CameraModels(default, by_id)


def _forced_readout_time(args, model) -> float:
    """Readout time (ns, ADC frame: trigger-time equivalent) of untriggered telescopes (see
    RUN_EPILOG)."""
    if args.forced_readout_time is not None:
        return float(args.forced_readout_time)
    return float(model["run"]["trace_start"])


def _pointing(explicit, info):
    """(zenith, azimuth) rad of the telescopes: ``explicit`` (command line or array configuration),
    else the run record's pointing, else None (see RUN_EPILOG)."""
    return explicit if explicit is not None else info["run_pointing"]


def _kept(result, trigger_only):
    """The result, reduced to the trigger results with --trigger-only (no samples, no per-pixel
    arrays), so that memory does not grow with the number of triggered events."""
    if not trigger_only:
        return result
    empty = np.zeros(0)
    return dataclasses.replace(
        result,
        samples=None,
        readout_start=None,
        pixel_photoelectrons=empty,
        pixel_nsb_photoelectrons=empty,
        pixel_first_time=empty,
    )


def _simulate_kept(camera, arrays, options, trigger_only):
    """simulate_telescope, reduced as in ``_kept`` (run in the worker thread)."""
    return _kept(simulate.simulate_telescope(camera, arrays, **options), trigger_only)


def _simulate_stream(args, model, explicit, info):
    """Simulate the telescope blocks of the stream: (results, cameras, positions, pointing,
    selected). ``explicit`` is the telescope pointing given by the command line or the array
    configuration (rad), else the run record's pointing is used; ``pointing`` is None without
    one. ``info`` is filled with the run record (see ``_telescope_blocks``)."""
    selected = set(args.telescope) if args.telescope else None
    cameras = {}
    results = []
    positions = {}
    seen = set()
    pending = deque()
    executor = ThreadPoolExecutor(max_workers=args.workers) if args.workers > 1 else nullcontext()
    with executor as pool:
        for block in _telescope_blocks(args.input, selected, info):
            key = (block["event"], block["telescope"], block["reuse"])
            if key in seen:
                raise ValueError(
                    f"event {block['event']}: telescope {block['telescope']} with array index "
                    f"{block['reuse']} occurs twice in the stream"
                )
            seen.add(key)
            if block["position"] is not None:
                positions.setdefault(block["telescope"], block["position"])
            pointing = _pointing(explicit, info)
            zenith = None if pointing is None else pointing[0]
            telescope = block["telescope"]
            first_index, arrays = _photon_arrays(telescope, block["photons"])
            envelopes = _envelopes(block["status"], telescope, arrays["wavelength"])
            upstream = _upstream_camera_transmission(block["status"])
            camera = _cached_camera(
                cameras,
                model[telescope],
                args,
                info["run"],
                telescope,
                zenith,
                envelopes,
                upstream,
            )
            options: dict[str, Any] = {
                "seed": args.seed,
                "event": block["event"],
                "telescope": telescope,
                "reuse": block["reuse"],
                "first_index": first_index,
                "photons_fiducial": block["photons_fiducial"],
                "include_nsb": bool(args.nsb),
                "allow_weighted": bool(args.allow_weighted),
                "forced_readout_time": (
                    _forced_readout_time(args, model[telescope]) if args.readout_all else None
                ),
            }
            if pool is None:
                results.append(
                    _kept(simulate.simulate_telescope(camera, arrays, **options), args.trigger_only)
                )
            else:
                pending.append(
                    pool.submit(_simulate_kept, camera, arrays, options, args.trigger_only)
                )
                if len(pending) == args.workers:
                    results.append(pending.popleft().result())
        # Consume results in stream order, regardless of worker completion order.
        results.extend(future.result() for future in pending)
    return results, cameras, positions, _pointing(explicit, info), selected


def _simulate_pedestals(args, model, info, pointing, cameras):
    """Pedestal events of the telescopes in ``--telescope``: (results, flags). The cameras use the
    run's pointing (zenith, for the NSB auto-scale), the run number and the run-level efficiency
    status, as the stream telescopes do; they have no photons, so no telescope status applies."""
    results = []
    zenith = None if pointing is None else pointing[0]
    empty = {name: np.zeros(0, dtype=np.float32) for name in simulate.REQUIRED_PHOTON_COLUMNS}
    for telescope in sorted(set(args.telescope)):
        envelopes = _envelopes(info["run_status"], telescope)
        upstream = _upstream_camera_transmission(info["run_status"])
        camera = _cached_camera(
            cameras, model[telescope], args, info["run"], telescope, zenith, envelopes, upstream
        )
        forced = _forced_readout_time(args, model[telescope])
        for number in range(args.pedestal_events):
            result = simulate.simulate_telescope(
                camera,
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
ARRAY_SCHEMA_VERSION = "0.1.0"
ARRAY_SCHEMA_MAJOR = ARRAY_SCHEMA_VERSION.split(".")[0]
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
    override (zenith, azimuth in rad) or None (the command line or the run record gives it)."""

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


def _explicit_pointing(args, array: _ArrayConfig | None):
    """(zenith, azimuth) in rad of the telescopes given on the command line (--pointing-zenith-deg
    and --pointing-azimuth-deg) or in the array configuration (pointing_zenith, pointing_azimuth),
    else None. Giving both is an error. The run record's pointing is the fallback (see
    _simulate_stream); the shower direction is never used."""
    command_line = None
    if args.pointing_zenith_deg is not None:
        command_line = (
            math.radians(args.pointing_zenith_deg),
            math.radians(args.pointing_azimuth_deg),
        )
    configured = None if array is None else array.pointing
    if command_line is not None and configured is not None:
        raise ValueError(
            "give the telescope pointing once: --pointing-zenith-deg or pointing_zenith in "
            "--array-config, not both"
        )
    return command_line if command_line is not None else configured


def _require_pointing(pointing, use: str):
    """The telescope pointing, or an error naming the sources of it (``use``: what needs it)."""
    if pointing is None:
        raise ValueError(
            f"{use} needs the telescope pointing: give --pointing-zenith-deg and "
            "--pointing-azimuth-deg, pointing_zenith and pointing_azimuth in --array-config, or "
            f"the run keys {' and '.join(RUN_POINTING_KEYS)} of the stream (the shower direction "
            "zenith_rad, azimuth_rad of the event records is not the telescope pointing)"
        )
    return pointing


def _summaries(results, delays: dict) -> list:
    """Per-telescope summaries of the array decision (fixed delays from the configuration). The
    trigger times are ADC-frame times, so each telescope's time origin (its t0) is added, as in
    the central time (time_offset + trigger time + delays)."""
    summaries = []
    for result in results:
        summary = {
            "telescope": result.telescope,
            "status": "skipped" if result.skipped else "completed",
            "triggered": bool(result.triggered),
            "trigger_bits": 1 if result.triggered else 0,
            "time_origin": float(result.time_origin),
            "delay": delays.get(result.telescope, 0.0),
        }
        if result.triggered:
            summary["trigger_time"] = float(result.time)
        summaries.append(summary)
    return summaries


def _decide_events(array: _ArrayConfig, results, pointing) -> dict:
    """Array decision of each array event: {(event, array index): (result indices, decision)}.
    The results of one stream event with the same array index form one array event. ``pointing``
    is the telescope pointing (zenith, azimuth in rad)."""
    events = {}
    for index, result in enumerate(results):
        events.setdefault((result.event, result.reuse), []).append(index)
    decisions = {}
    zenith, azimuth = pointing
    for key, indices in events.items():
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


# CORSIKA particle codes of the stream (EVTH) and their hessio primary ids (sim_conv2hess.c);
# unknown particles are 99 as in sim_telarray; nuclei are 100 A + Z.
_HESSIO_PRIMARY = {1: 0, 2: -1, 3: 1, 5: -2, 6: 2, 13: 100, 14: 101, 15: -101}
# The array rotation is optional: streams without it (older producers) use a rotation of 0.
_EVENT_KEYS = (
    "primary_id",
    "energy_gev",
    "zenith_rad",
    "azimuth_rad",
    "first_interaction_m",
    "core_x_m",
    "core_y_m",
)


def _hessio_primary(corsika_id: int) -> int:
    if corsika_id in _HESSIO_PRIMARY:
        return _HESSIO_PRIMARY[corsika_id]
    return corsika_id if corsika_id >= 100 else 99


def _hessio_azimuth(corsika_azimuth: float, array_rotation: float) -> float:
    """Shower azimuth N->E (rad) in [0, 2 pi) as sim_skeleton.c:809: 180 deg - (azimuth - array
    rotation). The CORSIKA azimuth (EVTH word 12) is in the array frame."""
    two_pi = 2.0 * math.pi
    azimuth = math.pi - (corsika_azimuth - array_rotation)
    return azimuth - math.floor(azimuth / two_pi) * two_pi


def _array_rotation(record) -> float:
    """Array rotation (rad) of the record; 0 when the stream has no such value."""
    value = record.get("array_rotation_rad")
    return 0.0 if value is None else float(value)


def _core_at_reuse(record, key, reuse, event) -> float:
    """Shower core coordinate (m) of one reuse: the stream has one value per array index."""
    values = record[key]
    if not 0 <= reuse < len(values):
        raise ValueError(
            f"event {event}: array index {reuse} has no {key} (the record has {len(values)})"
        )
    return float(values[reuse])


def _fiducial_photons(result) -> float:
    """Photons of the MC truth: at the telescope's fiducial sphere (photons_fiducial); without it
    (NaN, as for the runs of artificial light sources) the weight sum of the photons entering the
    camera, which is zero for a pedestal event."""
    value = getattr(result, "photons_fiducial", None)
    if value is None or math.isnan(value):
        return float(result.weight_in)
    return float(value)


def _photoelectron_lists(event_results) -> list[dict]:
    """Photo-electron lists (1208) of the telescope events that kept one (store_photoelectrons):
    per telescope, its pixels (ascending) with their counts, and the times (float32, ns, pixel
    after pixel, sorted within each pixel) of the photo-electrons; n_pixels is the camera's pixel
    count."""
    lists = []
    for r in event_results:
        pe = getattr(r, "photoelectrons", None)
        if pe is None:
            continue
        pixels, counts = np.unique(np.asarray(pe["pixel"], dtype=np.uint32), return_counts=True)
        lists.append({
            "telescope": int(r.telescope),
            "n_pixels": int(len(r.pixel_photoelectrons)),
            "pixels": [int(p) for p in pixels],
            "counts": [int(c) for c in counts],
            "times": np.asarray(pe["time"], dtype=np.float32),
        })
    return lists


def _mc_truth(event, event_results, events, reuse=None) -> dict | None:
    """MC truth of an array event (shower and photo-electron sums), or None.

    None without an event record of the stream that has the EVTH values (see _EVENT_KEYS); a
    missing or None value counts as absent, as in _write_mc_run_header. A missing array rotation
    is 0 (older streams). The
    shower takes the record's values in hessio units (azimuth N->E, height as an absolute value in
    m, core -TELOFF in m), its core at the array index of the reuse of the array event (``reuse``
    for a reuse without telescope events, which has no event results).
    A telescope's photo-electrons are its primary (Cherenkov or light-source) photo-electrons,
    without the night-sky background, as sim_telarray's MC truth (sim_conv2hess.c: num_pe =
    photons_detected). Its photons are the photons at the fiducial sphere (the stream's
    photons_fiducial; the weight sum of its photons when absent), and its photons_atm_qe the
    efficiency-weighted photon sum (sum of w * QE(wavelength) and the other camera efficiency
    factors, see DetectionCounts)."""
    record = events.get(event)
    if record is None or any(record.get(key) is None for key in _EVENT_KEYS):
        return None
    if reuse is None:
        reuse = event_results[0].reuse if event_results else 0
    primary = _hessio_primary(int(record["primary_id"]))
    return {
        "shower": {
            "shower": event,
            "primary_id": primary,
            "energy_gev": float(record["energy_gev"]),
            "azimuth_rad": _hessio_azimuth(float(record["azimuth_rad"]), _array_rotation(record)),
            "altitude_rad": math.pi / 2.0 - float(record["zenith_rad"]),
            "first_interaction_m": abs(float(record["first_interaction_m"])),
            "core_x_m": -_core_at_reuse(record, "core_x_m", reuse, event),
            "core_y_m": -_core_at_reuse(record, "core_y_m", reuse, event),
        },
        "telescopes": [int(r.telescope) for r in event_results],
        "npe": [int(r.photoelectrons_primary) for r in event_results],
        "photons": [_fiducial_photons(r) for r in event_results],
        "photons_atm_qe": [float(r.weight_qe) for r in event_results],
        "photoelectrons": _photoelectron_lists(event_results),
    }


def _write_mc_run_header(writer, events) -> None:
    """Write the MC run header: the simulated showers of the stream (one event record each), their
    energy range in TeV and the reuse factor n_use (array reuses of a shower), as sim_telarray
    does. Without the shower energies it is not written.
    """
    if not events:
        return
    energies = [meta.get("energy_gev") for meta in events.values()]
    if any(energy is None for energy in energies):
        return
    tev = [float(energy) / 1000.0 for energy in energies]
    # The reuse factor: the array reuses of a shower (core positions of its record, at least 1).
    # The header has one value, so all showers must have the same number.
    counts = {_reuse_count(meta) for meta in events.values() if "core_x_m" in meta}
    if len(counts) > 1:
        raise ValueError(
            "event records have different numbers of core positions (array reuses): "
            "the MC run header has one reuse factor"
        )
    writer.write_mc_run_header(len(events), min(tev), max(tev), max([1, *counts]))


def _sim_telarray_event_number(shower, reuse) -> int:
    """Event number of an array event as sim_telarray writes it (sim_skeleton.c): 100 * shower
    number + array index (reuse). The array index must be below 100 and the number must fit a
    signed 32-bit identifier."""
    if not 0 <= reuse < 100:
        raise ValueError(
            f"array index {reuse} of shower {shower} is not below 100 "
            "(event number = 100 * shower + array index)"
        )
    number = 100 * shower + reuse
    if number > 2**31 - 1:
        raise ValueError(f"event number of shower {shower} exceeds 2^31 - 1")
    return number


def _read_history(path) -> dict:
    """Read the simulation metadata of --metadata (JSON, ValueError).

    The file holds ``{"global": {key: value}, "telescopes": {telescope id: {key: value}}}``. Values
    are written as text (sim_telarray history); null values are left out.
    """
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, dict) or set(data) != {"global", "telescopes"}:
        raise ValueError("--metadata: expected exactly the keys 'global' and 'telescopes'")

    def values(section, name) -> dict:
        if not isinstance(section, dict):
            raise ValueError(f"--metadata: '{name}' must be an object")
        for key, value in section.items():
            if isinstance(value, dict | list):
                raise ValueError(f"--metadata: value of '{key}' must be a scalar")
        return {str(k): str(v) for k, v in section.items() if v is not None}

    telescopes = data["telescopes"]
    if not isinstance(telescopes, dict):
        raise ValueError("--metadata: 'telescopes' must be an object")
    return {
        "global": values(data["global"], "global"),
        "telescopes": {
            _history_telescope_id(tel): values(v, f"telescope {tel}")
            for tel, v in telescopes.items()
        },
    }


def _history_telescope_id(text) -> int:
    """Return a telescope id of the metadata: 0 to 32767 (the EventIO small-id range)."""
    telescope = int(text)
    if not 0 <= telescope <= MAX_HISTORY_TELESCOPE_ID:
        raise ValueError(
            f"--metadata: telescope id {text} is outside 0 to {MAX_HISTORY_TELESCOPE_ID}"
        )
    return telescope


def _reuse_count(record) -> int:
    """Number of array reuses of a shower: the stream has one core position per array index."""
    values = None if record is None else record.get("core_x_m")
    return len(values) if isinstance(values, list | tuple | np.ndarray) else 0


def _event_slots(decisions, events):
    """(event, reuse, entry) of the events to write: per shower, the array events of the stream
    (entry = indices and decision), then each reuse of the shower without telescope events
    (entry None; it has MC blocks only). As sim_telarray, which writes the MC event of every
    reuse of every shower, whether photons reach a telescope or not."""
    showers = {}
    for (event, reuse), entry in decisions.items():
        showers.setdefault(event, {})[reuse] = entry
    for event in sorted(events or {}):
        showers.setdefault(event, {})
    for event, present in showers.items():
        for reuse, entry in present.items():
            yield event, reuse, entry
        for reuse in range(_reuse_count((events or {}).get(event))):
            if reuse not in present:
                yield event, reuse, None


def _write_eventio(
    path,
    args,
    model,
    stream_results,
    run,
    array,
    decisions,
    pointing,
    events=None,
    input_blocks=None,
    history=None,
) -> int:
    """Write the stream events as EventIO (layout in RUN_EPILOG); returns the number of array events
    written (those with a triggered telescope).
    ``pointing`` is the telescope pointing (zenith, azimuth in rad); ``events`` the event records
    of the stream (event number -> metadata), for the MC truth; ``input_blocks`` the blob records
    of the CORSIKA input (InputCard, AtmosphericProfile), written verbatim if given; ``history``
    the simulation metadata (see _read_history), written first as sim_telarray history."""
    zenith, azimuth = pointing
    telescope_ids = [int(t["telescope"]) for t in array.decide["telescopes"]]
    written = 0
    writer = _core.EventioWriter(str(path))
    try:
        if history is not None:
            writer.write_history(history["global"], history["telescopes"])
        header = {**array.decide, "pointing_zenith": zenith, "pointing_azimuth": azimuth}
        writer.write_run(1 if run is None else run, 0, "", "", header)
        _write_mc_run_header(writer, events)
        # InputCard, then AtmosphericProfile, as in sim_telarray; each block as in the stream.
        for eventio_type in INPUT_BLOCK_TYPES:
            for block in input_blocks or []:
                if block["eventio_type"] == eventio_type:
                    writer.write_blob(eventio_type, block["eventio_id"], block["data"])
        for telescope in telescope_ids:
            writer.write_telescope(model[telescope], telescope, args.focal_length)
        local_count = {}
        shower_written = set()
        # Each array event (a shower reuse included) has its own event number, as in sim_telarray;
        # the MC shower block of a shower is written with its first array event.
        for event, reuse, entry in _event_slots(decisions, events):
            array_event = _sim_telarray_event_number(event, reuse)
            if entry is None:
                # A reuse without telescope events: its MC shower (with the first block of the
                # shower) and MC event, as sim_telarray writes them.
                truth = _mc_truth(event, [], events or {}, reuse)
                if truth is not None:
                    writer.write_event(
                        array_event,
                        {**array.decide, "pointing_zenith": zenith, "pointing_azimuth": azimuth},
                        [],
                        [],
                        truth,
                        shower_block=event not in shower_written,
                    )
                    shower_written.add(event)
                continue
            indices, decision = entry
            shower_block = event not in shower_written
            shower_written.add(event)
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
                    "start_bin": int(
                        round(
                            (r.readout_start - r.grid_origin)
                            * float(model[r.telescope]["camera"]["digitiser"]["sampling_rate"])
                        )
                    ),
                    "readout_time": float(r.readout_start + r.time_origin),
                    "relative_trigger_time": float(r.time - r.readout_start),
                    "samples": r.samples,
                    # Trigger pixels (majority trigger) of a triggered telescope: pixel list 2027.
                    "trigger_pixels": (
                        [int(p) for p in np.flatnonzero(getattr(r, "pixel_fired", []))]
                        if r.triggered
                        else []
                    ),
                })
            event_config = {**array.decide, "pointing_zenith": zenith, "pointing_azimuth": azimuth}
            summaries = _summaries(event_results, array.delays)
            # The writer writes the array event only when a telescope triggered (as sim_telarray);
            # its MC shower and MC event are written for every event with an MC truth.
            writer.write_event(
                array_event,
                event_config,
                summaries,
                readouts,
                _mc_truth(event, event_results, events or {}),
                shower_block=shower_block,
            )
            written += any(summary["triggered"] for summary in summaries)
    finally:
        writer.close()
    return written


def _run(args) -> int:
    model = _load_camera_models(args)
    array = load_array_config(args.array_config) if args.array_config else None
    explicit = _explicit_pointing(args, array)
    info = {"run": None, "run_pointing": None, "run_status": {}}
    stream_results, cameras, positions, pointing, selected = _simulate_stream(
        args, model, explicit, info
    )
    results = list(stream_results)
    pedestal = [False] * len(stream_results)
    if args.pedestal_events:
        pedestal_results, flags = _simulate_pedestals(args, model, info, pointing, cameras)
        results.extend(pedestal_results)
        pedestal.extend(flags)
    if selected and not args.pedestal_events:
        for telescope in sorted(selected - {result.telescope for result in stream_results}):
            print(
                f"obdeect camera run: telescope {telescope} is not in the stream", file=sys.stderr
            )
    realized = bool(cameras) and all(camera.realized for camera in cameras.values())
    run = info["run"]
    if array is not None:
        _check_array_telescopes(array, stream_results)
    fields = None
    decisions = None
    if array is not None or args.eventio:
        if array is None:
            array = _stream_array_config(sorted({r.telescope for r in stream_results}), positions)
        pointing = _require_pointing(pointing, "the array decision")
        decisions = _decide_events(array, stream_results, pointing)
    if args.array_config:
        fields = _array_fields(results, decisions)
        results = _apply_readout_mask(results, len(stream_results), fields)
    if args.output:
        _write_npz(
            args.output,
            results,
            model.single(),
            args.seed,
            realized,
            run,
            pedestal,
            fields,
            args.trigger_only,
        )
    triggered = sum(result.triggered for result in results)
    skipped = sum(result.skipped for result in results)
    read_out = sum(result.samples is not None for result in results)
    print(
        f"obdeect camera run: {len(results)} telescope events, {triggered} triggered, "
        f"{skipped} skipped, {read_out} read out, written to {args.output}"
    )
    if args.eventio:
        events = _write_eventio(
            args.eventio,
            args,
            model,
            stream_results,
            run,
            array,
            decisions,
            pointing,
            info.get("events"),
            info.get("input_blocks"),
            history=_read_history(args.metadata) if args.metadata else None,
        )
        print(f"obdeect camera run: {events} array events written to {args.eventio}")
    return 0


def _validate_options(args) -> None:
    """Check run options (ValueError)."""
    if args.workers < 1:
        raise ValueError("--workers must be at least 1")
    if args.metadata and not args.eventio:
        raise ValueError("--metadata needs --eventio: the metadata is written to the EventIO file")
    if args.nsb_scale is not None and args.zenith_deg is not None:
        raise ValueError("--nsb-scale and --zenith-deg conflict: give one of them")
    if args.zenith_deg is not None and not (0.0 <= args.zenith_deg <= 90.0):
        raise ValueError("--zenith-deg must be from 0 to 90")
    if (args.pointing_zenith_deg is None) != (args.pointing_azimuth_deg is None):
        raise ValueError("give both --pointing-zenith-deg and --pointing-azimuth-deg, or neither")
    if args.pointing_zenith_deg is not None and not (0.0 <= args.pointing_zenith_deg <= 90.0):
        raise ValueError("--pointing-zenith-deg must be from 0 to 90")
    if args.nsb_scale is not None and not (args.nsb_scale >= 0.0):
        raise ValueError("--nsb-scale must be >= 0")
    if args.pedestal_events < 0:
        raise ValueError("--pedestal-events must not be negative")
    if args.pedestal_events and not args.telescope:
        raise ValueError("--pedestal-events needs --telescope (the telescopes to simulate)")
    if args.forced_readout_time is not None and not (args.readout_all or args.pedestal_events):
        raise ValueError("--forced-readout-time needs --readout-all or --pedestal-events")
    if args.focal_length is not None and not (args.focal_length > 0):
        raise ValueError("--focal-length must be positive")
    if args.keep_all_events and args.trigger_only:
        raise ValueError(
            "--keep-all-events conflicts with --trigger-only: the samples and the per-pixel "
            "arrays are not kept"
        )
    if args.trigger_only:
        if args.readout_all or args.pedestal_events:
            raise ValueError(
                "--trigger-only conflicts with --readout-all and --pedestal-events: "
                "they need the samples"
            )
        if args.array_config or args.eventio:
            raise ValueError(
                "--trigger-only conflicts with --array-config and --eventio: "
                "the readout needs the samples"
            )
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
            "simulate the cameras of a photon stream (camera frame) with a camera model: "
            "detection, electronics, local trigger and readout of each telescope event; "
            "optionally pedestal events and EventIO output."
        ),
        epilog=RUN_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "model",
        nargs="?",
        help="camera model file (.json) of the telescopes without a --telescope-model entry",
    )
    parser.add_argument("input", help="photon stream (.pst) in the camera frame, or - for stdin")
    parser.add_argument(
        "--telescope-model",
        action="append",
        metavar="ID=FILE",
        help="camera model file of telescope ID (repeat for each camera of a mixed array)",
    )
    parser.add_argument("--seed", type=int, required=True, help="random seed (0 to 2^64 - 1)")
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="number of concurrent telescope simulations (default: 1, same output order)",
    )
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
        "default: the telescope pointing zenith (see --pointing-zenith-deg)",
    )
    parser.add_argument(
        "--pointing-zenith-deg",
        type=float,
        default=None,
        metavar="DEG",
        help="telescope pointing zenith angle (deg, 0 to 90; simtools convention, as ray tracing "
        "--pointing-zenith-deg). Needed by the array decision, EventIO and the NSB auto-scale "
        "unless the stream or --array-config give it. Not the CORSIKA shower direction",
    )
    parser.add_argument(
        "--pointing-azimuth-deg",
        type=float,
        default=None,
        metavar="DEG",
        help="telescope pointing azimuth (deg, from north towards east; simtools convention, as "
        "ray tracing --pointing-azimuth-deg). Give with --pointing-zenith-deg. Not the CORSIKA "
        "shower azimuth (EVTH PHIP)",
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
        "--trigger-only",
        action="store_true",
        help="keep only the trigger results: no samples and no per-pixel photoelectron arrays "
        "(pe_pixel, pe_nsb_pixel, pe_first_time are not written), so memory does not grow with "
        "the number of triggered events; conflicts with --readout-all, --pedestal-events, "
        "--array-config and --eventio",
    )
    parser.add_argument(
        "--keep-all-events",
        action="store_true",
        help="keep every measurement of every telescope event, also of the events that no output "
        "needs. The Python run always does; the native run frees what the EventIO output does "
        "not read while it runs, unless --output is given or this option; conflicts with "
        "--trigger-only",
    )
    parser.add_argument(
        "--buffered",
        action="store_true",
        help="hold all telescope events in memory and write the output after the run. The Python "
        "run always does; the native run with --array-config decides and writes each shower as "
        "it is complete (the memory of the telescope events does not grow with the number of "
        "showers) unless this option is given; needed for streams whose telescope events of a "
        "shower do not follow each other",
    )
    parser.add_argument(
        "--tmpdir",
        default=None,
        metavar="DIR",
        help="directory of the temporary files of the native streaming output (default: $TMPDIR, "
        "else the directory of the output file); the Python run writes none",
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
        help="also write the read-out telescope events as EventIO in the hessio layout",
    )
    parser.add_argument(
        "--metadata",
        metavar="FILE.json",
        help="simulation metadata written as sim_telarray history with --eventio: "
        '{"global": {key: value}, "telescopes": {telescope id: {key: value}}}',
    )
    parser.add_argument(
        "--focal-length",
        type=float,
        default=None,
        metavar="M",
        help="telescope focal length (m) for the EventIO camera settings; optional when the "
        "model has an optics section, which it must then equal",
    )
    parser.add_argument(
        "--array-config",
        metavar="CONFIG.json",
        help="array configuration (schema obdeect.camera.array_trigger): telescopes with x, y, z "
        "(m), delays and groups; the array decision sets the readout (see RUN_EPILOG)",
    )
    parser.add_argument(
        "--output", metavar="OUT.npz", help="output file (.npz; one camera model only)"
    )
    args = parser.parse_args(argv)
    try:
        _validate_options(args)
        return _run(args)
    except (OSError, ValueError, TypeError, RuntimeError) as error:
        print(f"obdeect camera run: {error}", file=sys.stderr)
        return 1


group = Group(
    package="obdeect.camera",
    help="camera response: camera models, photoelectrons, electronics and triggers",
    commands={
        "check": Command("validate a camera model and print a summary", function=check),
        "build-model": Command(
            "build a camera model from resolved simulation-model bundles",
            function=build_model,
        ),
        "run": Command(
            "simulate the telescope cameras of a photon stream and write triggers and samples",
            program="obdeect-camera-run",
        ),
    },
)
