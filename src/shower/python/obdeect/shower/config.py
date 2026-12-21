"""Load a versioned shower run and resolve its input artifacts."""

import hashlib
import json
import math
from pathlib import Path
from typing import Any


def _fields(data: object, required: set[str], optional: tuple[str, ...] = ()) -> None:
    if not isinstance(data, dict):
        raise ValueError("expected a JSON object")
    missing = required - data.keys()
    unknown = data.keys() - required - set(optional)
    if missing or unknown:
        raise ValueError(
            f"configuration fields: missing {sorted(missing)}, unknown {sorted(unknown)}"
        )


def _version(data: object, name: str) -> None:
    if not isinstance(data, dict) or type(data.get("version")) is not int or data["version"] != 1:
        raise ValueError(f"unsupported {name} version")


def _number(value: object, name: str) -> float:
    # bool is an int subclass: reject it explicitly, as the JSON schema does.
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number")
    if not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return float(value)


def _integer(value: object, name: str, low: int, high: int) -> int:
    if type(value) is not int or not low <= value <= high:
        raise ValueError(f"{name} must be an integer in [{low}, {high}]")
    return value


def _vector(value: object, name: str, size: int | None = None) -> list[float]:
    if not isinstance(value, list) or (size is not None and len(value) != size) or not value:
        raise ValueError(f"invalid {name} array")
    return [_number(item, name) for item in value]


def _artifact(config_path: Path, value: object, key: str) -> tuple[Path, bytes, str]:
    if not isinstance(value, str) or not value:
        raise ValueError(f"{key} must be a nonempty file path")
    if Path(value).is_absolute():
        raise ValueError(f"{key} must be a relative file path")
    path = (config_path.parent / value).resolve()
    raw = path.read_bytes()
    return path, raw, hashlib.sha256(raw).hexdigest()


def _events(events: object, use_empirical: bool) -> list[dict[str, Any]]:
    if not isinstance(events, list) or not events:
        raise ValueError("events must be a nonempty array")
    ids = set()
    for event in events:
        _fields(
            event,
            {"id", "energy_gev", "zenith_deg", "azimuth_deg", "core_xy_m"},
            ("first_interaction_g_cm2",),
        )
        identifier = _integer(event["id"], "event id", 1, 2**32 - 1)
        if identifier in ids:
            raise ValueError(f"duplicate event id {identifier}")
        ids.add(identifier)
        for key in ("energy_gev", "zenith_deg", "azimuth_deg"):
            event[key] = _number(event[key], key)
        event["core_xy_m"] = _vector(event["core_xy_m"], "core_xy_m", 2)
        if "first_interaction_g_cm2" in event:
            event["first_interaction_g_cm2"] = _number(
                event["first_interaction_g_cm2"], "first_interaction_g_cm2"
            )
            if event["first_interaction_g_cm2"] <= 0:
                raise ValueError("first_interaction_g_cm2 must be positive")
        elif not use_empirical:
            raise ValueError("event needs first_interaction_g_cm2 or a first_interaction_file")
    return events


def _telescopes(telescopes: object) -> list[dict[str, Any]]:
    if not isinstance(telescopes, list) or not telescopes:
        raise ValueError("telescopes must be a nonempty array")
    for telescope in telescopes:
        _fields(telescope, {"id", "centre_m", "radius_m"})
        _integer(telescope["id"], "telescope id", 1, 65535)
        telescope["centre_m"] = _vector(telescope["centre_m"], "centre_m", 3)
        telescope["radius_m"] = _number(telescope["radius_m"], "radius_m")
        if telescope["radius_m"] <= 0:
            raise ValueError("radius_m must be positive")
    ordered = sorted(telescopes, key=lambda telescope: telescope["id"])
    if any(telescope["id"] != index for index, telescope in enumerate(ordered, 1)):
        raise ValueError("telescope IDs must be consecutive from one")
    return ordered


def load(path: Path) -> dict[str, Any]:
    """Read a version 1 JSON run with paths relative to the run file."""
    run = json.loads(path.read_text(encoding="utf-8"))
    _version(run, "shower configuration")
    _fields(
        run,
        {
            "version",
            "model",
            "atmosphere",
            "observation_level_m",
            "events",
            "telescopes",
            "wavelength_nm",
            "seed",
            "sampling",
        },
        ("first_interaction_file",),
    )
    run["observation_level_m"] = _number(run["observation_level_m"], "observation_level_m")
    _integer(run["seed"], "seed", 0, 2**64 - 1)
    low, high = run["wavelength_nm"] = _vector(run["wavelength_nm"], "wavelength_nm", 2)
    if not 0 < low < high:
        raise ValueError("wavelength_nm must be positive and increasing")
    _fields(
        run["sampling"],
        {
            "depth_strata",
            "candidates_per_band_stratum",
            "refraction_margin_rad",
            "minimum_axis_cosine",
        },
    )
    for key in ("depth_strata", "candidates_per_band_stratum"):
        _integer(run["sampling"][key], key, 1, 2**32 - 1)
    margin = _number(run["sampling"]["refraction_margin_rad"], "refraction_margin_rad")
    if not 0 <= margin < math.pi / 2:
        raise ValueError("refraction_margin_rad must be in [0, pi/2)")
    run["sampling"]["refraction_margin_rad"] = margin
    cos_min = _number(run["sampling"]["minimum_axis_cosine"], "minimum_axis_cosine")
    if not 0 < cos_min < 1:
        raise ValueError("minimum_axis_cosine must be in (0, 1)")
    run["sampling"]["minimum_axis_cosine"] = cos_min

    model_path, model, run["model_sha256"] = _artifact(path, run["model"], "model")
    atmosphere_path, atmosphere, run["atmosphere_sha256"] = _artifact(
        path, run["atmosphere"], "atmosphere"
    )
    run["input_paths"] = [path.resolve(), model_path, atmosphere_path]
    run["model"] = json.loads(model)
    _version(run["model"], "shower model")
    model = run["model"]
    _fields(
        model,
        {
            "version",
            "energy_thresholds_mev",
            "angular_log10_u_min",
            "lateral_x_points",
            "primary_energy_range_gev",
            "max_zenith_deg",
            "provenance",
        },
        ("calibrated",),
    )
    energies = model["energy_thresholds_mev"] = _vector(
        model["energy_thresholds_mev"], "energy_thresholds_mev"
    )
    if len(energies) < 2 or energies[0] <= 0 or any(a >= b for a, b in zip(energies, energies[1:])):
        raise ValueError("energy_thresholds_mev must be positive and strictly increasing")
    model["angular_log10_u_min"] = _number(model["angular_log10_u_min"], "angular_log10_u_min")
    if not isinstance(model["lateral_x_points"], list) or len(model["lateral_x_points"]) < 2:
        raise ValueError("lateral_x_points needs at least two entries")
    model["lateral_x_points"] = [
        _vector(point, "lateral_x_points entry", 2) for point in model["lateral_x_points"]
    ]
    low, high = model["primary_energy_range_gev"] = _vector(
        model["primary_energy_range_gev"], "primary_energy_range_gev", 2
    )
    max_zenith = model["max_zenith_deg"] = _number(model["max_zenith_deg"], "max_zenith_deg")
    if not 0 < low <= high or not 0 <= max_zenith < 90:
        raise ValueError("invalid model energy range or zenith limit")
    if not isinstance(model["provenance"], str) or not model["provenance"]:
        raise ValueError("model needs a provenance string")
    # A model is uncalibrated unless it says otherwise; the status goes into the run record.
    model["calibrated"] = model.get("calibrated", False)
    if type(model["calibrated"]) is not bool:
        raise ValueError("model calibrated must be true or false")
    run["atmosphere"] = atmosphere.decode("utf-8")

    run["first_interaction_values"] = []
    run["first_interaction_sha256"] = ""
    if "first_interaction_file" in run:
        source, raw, run["first_interaction_sha256"] = _artifact(
            path, run.pop("first_interaction_file"), "first_interaction_file"
        )
        table = json.loads(raw)
        _version(table, "first-interaction distribution")
        _fields(table, {"version", "depths_g_cm2"}, ("provenance",))
        depths = _vector(table["depths_g_cm2"], "depths_g_cm2")
        if min(depths) <= 0:
            raise ValueError("first-interaction depths must be positive")
        run["first_interaction_values"] = depths
        run["input_paths"].append(source)
    run["events"] = _events(run["events"], bool(run["first_interaction_values"]))
    for event in run["events"]:
        if not low <= event["energy_gev"] <= high or not 0 <= event["zenith_deg"] <= max_zenith:
            raise ValueError(f"event {event['id']} is outside the model energy or zenith range")
    run["telescopes"] = _telescopes(run["telescopes"])
    return run
