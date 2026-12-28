"""Options and helpers shared by the presets.

Profile options take ``KIND`` or ``KIND:NAME=VALUE,...`` with the keys of the run description,
and ``table:FILE`` for a two-column table file::

    --spectrum fixed:wavelength_nm=400
    --spectrum inverse_square:low_nm=300,high_nm=600
    --pulse gauss:sigma_ns=2.5
    --angular cone:angle_deg=1.2
    --spectrum table:night_sky.dat
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
from obdeect.sources import _core

#: Philox stage of the random choices of presets (obdeect stream ``stage_programs``), read from
#: the compiled stream contract (tests/test_stream_contract.py checks the header value).
STAGE_PRESETS = _core.stream_contract()["stages"]["programs"]

#: Speed of light, exact SI value [m/s and m/ns].
SPEED_OF_LIGHT_M_S = 299792458.0
SPEED_OF_LIGHT_M_PER_NS = SPEED_OF_LIGHT_M_S * 1e-9

#: Planck constant [J s], exact SI value.
PLANCK_J_S = 6.62607015e-34


def photons_per_pulse(energy_j: float, wavelength_nm: float) -> float:
    """Photons in a monochromatic pulse of energy ``E`` [J] at wavelength ``lambda`` [nm]:
    E lambda / (h c)."""
    return energy_j * (wavelength_nm * 1e-9) / (PLANCK_J_S * SPEED_OF_LIGHT_M_S)


# Keys of the two table columns per profile.
_TABLE_KEYS = {
    "spectrum": ("wavelength_nm", "density"),
    "pulse": ("time_ns", "rate"),
    "angular": ("angle_deg", "value"),
}


def read_table(path: str | Path) -> tuple[list[float], list[float]]:
    """Two-column table: ``#`` starts a comment, blank lines are skipped, others need 2 numbers."""
    x, y = [], []
    for number, line in enumerate(Path(path).read_text().splitlines(), start=1):
        text = line.split("#", 1)[0].split()
        if not text:
            continue
        if len(text) != 2:
            raise ValueError(f"{path} line {number}: needs exactly two columns")
        try:
            x.append(float(text[0]))
            y.append(float(text[1]))
        except ValueError:
            raise ValueError(f"{path} line {number}: not a number") from None
    if not x:
        raise ValueError(f"{path}: no rows")
    return x, y


def profile(text: str, section: str) -> dict:
    """Profile dictionary of a ``KIND[:NAME=VALUE,...]`` or ``table:FILE`` option."""
    kind, _, rest = text.partition(":")
    if not kind:
        raise ValueError(f"{section} '{text}': needs a kind")
    if kind == "table":
        if not rest:
            raise ValueError(f"{section} '{text}': table needs a file")
        x_key, y_key = _TABLE_KEYS[section]
        x, y = read_table(rest)
        return {"kind": "table", x_key: x, y_key: y}
    out: dict = {"kind": kind}
    for item in filter(None, rest.split(",")):
        name, eq, value = item.partition("=")
        if not eq or not name:
            raise ValueError(f"{section} '{text}': '{item}' is not NAME=VALUE")
        try:
            out[name] = float(value)
        except ValueError:
            raise ValueError(f"{section} '{text}': '{value}' is not a number") from None
    return out


def vector(text: str) -> list[float]:
    """``x,y,z`` as three floats."""
    items = text.split(",")
    if len(items) != 3:
        raise argparse.ArgumentTypeError(f"'{text}' needs three comma-separated values")
    try:
        return [float(v) for v in items]
    except ValueError:
        raise argparse.ArgumentTypeError(f"'{text}' is not three numbers") from None


def parse_telescope(text: str) -> dict:
    """Telescope of ``X,Y,Z,R`` (sphere centre [m] and radius [m])."""
    items = text.split(",")
    try:
        x, y, z, r = (float(v) for v in items)
    except ValueError:
        raise argparse.ArgumentTypeError(f"'{text}' needs four numbers X,Y,Z,R") from None
    return {"position_m": [x, y, z], "radius_m": r}


def single_telescope(radius_m: float, position_m: Sequence[float] = (0.0, 0.0, 0.0)) -> list:
    """The telescope list of a run with one telescope (id 1)."""
    return [{"id": 1, "position_m": [float(v) for v in position_m], "radius_m": float(radius_m)}]


def point_emission(
    *,
    photons: float,
    bunch_size: float,
    position_m: Sequence[float],
    axis: Sequence[float],
    angular: dict,
    spectrum: dict,
    pulse: dict,
    target: Any,
    time_offset_ns: float = 0.0,
    to_plane_z0: bool = False,
) -> dict:
    """A point emission of a run description (the keys shared by the point-like presets)."""
    return {
        "kind": "point",
        "photons": photons,
        "bunch_size": bunch_size,
        "time_offset_ns": time_offset_ns,
        "to_plane_z0": to_plane_z0,
        "position_m": list(position_m),
        "axis": list(axis),
        "angular": angular,
        "spectrum": spectrum,
        "pulse": pulse,
        "target": target,
    }


def add_run_arguments(parser: argparse.ArgumentParser, *, events_per_value: bool = False) -> None:
    """Options of the run section and the event count.

    ``events_per_value``: --events takes one count for all --photons values or one per value
    (read with :func:`events_per_value`).
    """
    group = parser.add_argument_group("run")
    group.add_argument(
        "--observation-level",
        type=float,
        required=True,
        metavar="M",
        help="observation level above sea level [m]",
    )
    group.add_argument("--run-number", type=int, default=1, metavar="N")
    group.add_argument("--seed", type=int, default=1, metavar="N")
    group.add_argument(
        "--atmosphere-id",
        type=int,
        default=-1,
        metavar="N",
        help="atmosphere profile number (-1: none)",
    )
    if events_per_value:
        group.add_argument(
            "--events",
            type=int,
            nargs="+",
            default=[1],
            metavar="N",
            help="events per --photons value: one count for all values or one per value",
        )
    else:
        group.add_argument("--events", type=int, default=1, metavar="N", help="events to write")


def events_per_value(events: Sequence[int], photons: Sequence[float]) -> list[int]:
    """The event count of each --photons value (one --events count for all, or one per value)."""
    counts = list(events) * len(photons) if len(events) == 1 else list(events)
    if len(counts) != len(photons):
        raise ValueError(
            f"--events takes one count or one per --photons value (got {len(events)} counts "
            f"for {len(photons)} --photons values)"
        )
    if any(count < 1 for count in counts):
        raise ValueError(f"--events counts must be at least 1 (got {list(events)})")
    return counts


def add_profile_arguments(parser: argparse.ArgumentParser, *, angular: str | None) -> None:
    """--spectrum (required), --pulse, and --angular when the preset takes one."""
    group = parser.add_argument_group("profiles")
    group.add_argument("--spectrum", required=True, metavar="KIND[:K=V,...]")
    group.add_argument(
        "--pulse",
        default="fixed:time_ns=0",
        metavar="KIND[:K=V,...]",
        help="pulse shape; the shapes are centred on their delay or mean (a tophat of width w "
        "spans delay -w/2 to +w/2, an exponential starts at mean - tau), so the default pulses "
        "have photons at negative times (docs/sources/spec/distributions.md)",
    )
    if angular is not None:
        group.add_argument("--angular", default=angular, metavar="KIND[:K=V,...]")


def run_section(args: argparse.Namespace, frame: str = "sky", **metadata) -> dict:
    """The run section from the run options."""
    run = {
        "number": args.run_number,
        "seed": args.seed,
        "observation_level_m": args.observation_level,
        "atmosphere_id": args.atmosphere_id,
        "frame": frame,
    }
    if metadata:
        run["metadata"] = metadata
    return run


_INSIDE_SOURCE = "not on the light path (source inside the telescope)"
#: Telescope-level factors upstream of the camera entrance (efficiency_policy.hpp, PathStage).
_TELESCOPE_FACTORS = (
    "mirror_reflectivity",
    "telescope_transmission",
    "telescope_transmission_constant",
)


def inside_telescope_status(frame: str) -> dict[str, dict[str, str]]:
    """Run-level efficiency status of a source inside the telescope.

    Factors that are not on its light path are a factor 1 that is already applied: the atmosphere
    always, and for the camera frame (photons already at the camera entrance) also the telescope
    factors. In the telescope frame the mirrors are left to the ray tracer.
    """
    names = ["atmosphere", *(_TELESCOPE_FACTORS if frame == "camera" else ())]
    return {name: {"state": "applied", "source": _INSIDE_SOURCE} for name in names}


def choice_rng(seed: int) -> np.random.Generator:
    """Generator of a preset's random choices (pixels, core positions), never of photons.

    One rule for all presets: Philox keyed on (run seed, ``STAGE_PRESETS``); photons use the
    emission seeds of the run (``source_seed(run.seed, k)``), so the two never share draws.
    """
    return np.random.Generator(np.random.Philox(key=[seed % 2**64, STAGE_PRESETS]))


def sky_truth_metadata(
    zenith_deg: float, travel: Sequence[float], first_interaction_m: float
) -> dict[str, float]:
    """Event-metadata keys of the shower direction and first interaction that the camera EventIO
    writer reads for the Monte Carlo truth (docs/stream/format.md): ``zenith_rad``,
    ``azimuth_rad`` (``atan2(y, x)`` of the travel direction in the sky axes, as the CORSIKA
    azimuth) and ``first_interaction_m`` (height above sea level [m])."""
    return {
        "zenith_rad": math.radians(zenith_deg),
        "azimuth_rad": math.atan2(travel[1], travel[0]),
        "first_interaction_m": first_interaction_m,
    }


#: Monte Carlo truth of a light-source event, as sim_telarray's LightEmission programs write their
#: CORSIKA event header (IactLightEmission.cc): a gamma-ray primary (id 1) with a dummy energy of
#: 1 eV, a vertical direction (CORSIKA azimuth pi), the first interaction at the observation level
#: and no core offset. The camera EventIO writer then writes telescope (data) events with Monte
#: Carlo truth, as for sim_telarray (docs/camera/output.md).
LIGHT_SOURCE_PRIMARY_ID = 1
LIGHT_SOURCE_ENERGY_GEV = 1e-9


def light_source_truth_metadata(observation_level_m: float) -> dict:
    """Event-metadata keys of the Monte Carlo truth of a light-source event."""
    return {
        "primary_id": LIGHT_SOURCE_PRIMARY_ID,
        "energy_gev": LIGHT_SOURCE_ENERGY_GEV,
        "zenith_rad": 0.0,
        "azimuth_rad": math.pi,
        "first_interaction_m": float(observation_level_m),
        "core_x_m": [0.0],
        "core_y_m": [0.0],
    }
