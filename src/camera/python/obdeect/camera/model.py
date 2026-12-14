"""Camera models (``docs/camera/model.md``): reading, key checks and summaries.

A model file is JSON written by simtools. :func:`load` checks the schema name and version and
rejects missing or unknown keys; the native core (``_core.validate_model``) then checks the
values. :func:`check` returns the model unchanged: no default is written into it here. The
defaults of optional keys are applied by the native loader (``cpp/bindings/core.cpp``); they are
listed in the defaults table of ``docs/camera/model.md``.
"""

import json
import os
from typing import Any

SCHEMA = "obdeect.camera.model"
SCHEMA_VERSION = "0.1.0"

_CURVE = {"x", "y"}
_TABLE = {"u", "v", "values"}
_PIXEL_COLUMNS = {
    "x",
    "y",
    "z",
    "nx",
    "ny",
    "nz",
    "id",
    "module",
    "enabled",
    "qe_scale",
    "gain_scale",
    "nsb_rate",
    "time_offset",
}
_TOP = {
    "schema",
    "schema_version",
    "name",
    "pixel_shape",
    "pixel_size",
    "pixel_rotation",
    "pixel_frame",
    "mirror_class",
    "pixels",
    "detection",
    "spe",
    "electronics",
    "trigger",
    "provenance",
    "variations",
    "optics",
}
_TOP_OPTIONAL = frozenset({"variations", "optics", "pixel_frame", "mirror_class"})
_OPTICS = {"focal_length", "effective_focal_length"}
_DETECTION = {
    "quantum_efficiency",
    "filter",
    "filter_angle",
    "light_guide",
    "collection_efficiency",
    "camera_transmission",
    "pixel_cells",
}
_DETECTION_OPTIONAL = {
    "filter",
    "filter_angle",
    "light_guide",
    "camera_transmission",
    "pixel_cells",
}
FILTER_ANGLES = ("pixel_normal", "camera_axis")
_SPE = {"amplitude_pdf", "time_jitter", "amplitude_pdf_nsb"}
_SPE_OPTIONAL = frozenset({"amplitude_pdf_nsb"})
_ELECTRONICS = {
    "sampling_rate",
    "n_samples",
    "readout_offset",
    "analog_step",
    "trace_start",
    "trace_length",
    "gains",
    "fadc_ac_coupled",
    "disc_ac_coupled",
    "trigger_path_offset",
    "photon_delay",
    "pixel_current",
    "nsb_autoscale_airmass",
}
_ELECTRONICS_OPTIONAL = frozenset({
    "fadc_ac_coupled",
    "disc_ac_coupled",
    "trigger_path_offset",
    "photon_delay",
    "pixel_current",
    "nsb_autoscale_airmass",
})
_PIXEL_CURRENT = {"limit_ua", "pm_gain", "spe_norm", "elementary_charge_c"}
_GAIN = {"pulse_shape", "amplitude", "pedestal", "noise", "max_signal"}
_TRIGGER_ANALOG_PATH = {"pulse_shape", "amplitude"}
# Telescope skip cut (0 = off, docs/camera/model.md).
_TRIGGER_SKIP = {"min_photons", "min_photoelectrons", "store_photoelectrons"}
# Optional parameters (defaults: docs/camera/model.md, defaults table).
_TRIGGER_SIM = {
    "threshold_scale",
    "time_over_threshold",
    "sigsum_over_threshold",
    "gate_strict",
    "output_amplitude",
    "output_rise_time",
    "output_fall_time",
    "multiplicity_offset",
    "min_time",
    "min_sigsum",
    "asum_shape",
    "asum_offset",
}
# Optional digital sum parameters (defaults: docs/camera/model.md, defaults table; dsum_pedsub on).
_TRIGGER_DSUM = {
    "dsum_pedsub",
    "dsum_pre_clipping",
    "dsum_shape",
    "dsum_shape_offset",
    "dsum_offset",
    "dsum_ignore_below",
    "dsum_zero_clip",
    "dsum_prescale",
    "dsum_presum_shift",
    "dsum_presum_max",
}
_TRIGGER = {
    "kind",
    "groups",
    "threshold",
    "clipping",
    "gate_length",
    "hysteresis",
    "time_step",
    "delay",
    *_TRIGGER_ANALOG_PATH,
    *_TRIGGER_SIM,
    *_TRIGGER_DSUM,
    *_TRIGGER_SKIP,
}
_TRIGGER_OPTIONAL = _TRIGGER_ANALOG_PATH | _TRIGGER_SIM | _TRIGGER_DSUM | _TRIGGER_SKIP
_GROUP = {"pixels", "required", "multiplicity"}
_GROUP_OPTIONAL = frozenset({"presum_from"})
_VARIATIONS = {
    "qe_relative_sigma",
    "gain_relative_sigma",
    "voltage_relative_sigma",
    "sensitivity_relative_sigma",
    "pedestal_sigma",
    "discriminator_threshold_sigma",
    "discriminator_gate_length_sigma",
    "discriminator_time_over_threshold_sigma",
    "transit_time_sigma",
    "pedestal_event_sigma",
    "pedestal_calibration_sigma",
    "flatfielding",
    "voltage",
    "sensitivity_shared_between_gains",
    "transit_time_error",
    "transit_time_compensate_step",
    "transit_time_compensate_error",
    "discriminator_output_var_percent",
}
_VARIATIONS_OPTIONAL = frozenset({
    "pedestal_calibration_sigma",
    "sensitivity_shared_between_gains",
    "transit_time_error",
    "transit_time_compensate_step",
    "transit_time_compensate_error",
    "discriminator_output_var_percent",
})
_VOLTAGE = {"transit_time", "transit_time_first_dynode", "first_dynode_fraction", "gain_index"}
_VARIATIONS_LISTS = (
    "sensitivity_relative_sigma",
    "pedestal_sigma",
    "pedestal_event_sigma",
    "pedestal_calibration_sigma",
)
_PROVENANCE = {"model_version", "telescope", "parameters", "ignored", "applied_upstream"}
_PROVENANCE_OPTIONAL = {"ignored", "applied_upstream"}
PIXEL_SHAPES = ("circle", "hexagon", "square")
PIXEL_FRAMES = ("sim_telarray", "T")
MIRROR_CLASSES = (1, 2)
TRIGGER_KINDS = ("analog_sum", "majority", "digital_sum")


class ModelError(ValueError):
    """A camera model that does not follow the schema."""


def _keys(section: Any, where: str, required: set[str], optional: frozenset = frozenset()):
    if not isinstance(section, dict):
        raise ModelError(f"{where}: expected an object")
    missing = sorted(required - optional - section.keys())
    if missing:
        raise ModelError(f"{where}: missing {', '.join(missing)}")
    unknown = sorted(section.keys() - required)
    if unknown:
        raise ModelError(f"{where}: unknown {', '.join(unknown)}")


def _curve(value: Any, where: str):
    _keys(value, where, _CURVE)


def _variations(value: Any):
    """Check the optional channel-variations section (keys are required within it, except the
    optional ones, which default to inactive)."""
    _keys(value, "model.variations", _VARIATIONS, _VARIATIONS_OPTIONAL)
    for key in _VARIATIONS_LISTS:
        if key in value and not isinstance(value[key], list):
            raise ModelError(f"model.variations.{key}: expected a list (one value per gain)")
    if not isinstance(value["flatfielding"], bool):
        raise ModelError("model.variations.flatfielding: expected true or false")
    if "sensitivity_shared_between_gains" in value and not isinstance(
        value["sensitivity_shared_between_gains"], bool
    ):
        raise ModelError(
            "model.variations.sensitivity_shared_between_gains: expected true or false"
        )
    _keys(value["voltage"], "model.variations.voltage", _VOLTAGE)


def _check_pixel_frame(model: dict):
    """Optional pixel_frame (absent or null = sim_telarray) and mirror_class (1 or 2).

    mirror_class is required if and only if pixel_frame is "T"; any other combination is an
    error, as is any other value. With "T" the sign of every pixel nz must follow the mirror class
    (light along +z for class 1, along -z for class 2; the normal points along the light).
    Mirrors the rules of CameraModel::validate in the native core.
    """
    frame = model.get("pixel_frame")
    if frame is not None and frame not in PIXEL_FRAMES:
        raise ModelError(
            f"model.pixel_frame: expected one of {', '.join(PIXEL_FRAMES)}, not {frame!r}"
        )
    mirror = model.get("mirror_class")
    if frame == "T" and mirror is None:
        raise ModelError('model.pixel_frame "T" needs mirror_class (1 or 2)')
    if frame in (None, "sim_telarray") and mirror is not None:
        raise ModelError('model.mirror_class is given with pixel_frame "sim_telarray" (only "T")')
    if mirror is not None and (
        not isinstance(mirror, int) or isinstance(mirror, bool) or mirror not in MIRROR_CLASSES
    ):
        raise ModelError(f"model.mirror_class: expected 1 or 2, not {mirror!r}")
    if frame == "T":
        dual = mirror == 2
        for index, nz in enumerate(model["pixels"]["nz"]):
            if not (nz < 0.0 if dual else nz > 0.0):
                raise ModelError(
                    f'model.pixels.nz[{index}]: pixel_frame "T" with mirror_class {mirror} needs '
                    + ("nz < 0 (light travels along -z)" if dual else "nz > 0 (light along +z)")
                )


def check(model: dict) -> dict:
    """Check the structure of a model dictionary; return it unchanged. Raises ModelError."""
    _keys(model, "model", _TOP, _TOP_OPTIONAL)
    if model["schema"] != SCHEMA:
        raise ModelError(f"model: schema must be {SCHEMA!r}, not {model['schema']!r}")
    version = str(model["schema_version"])
    if version.split(".")[0] != SCHEMA_VERSION.split(".")[0]:
        raise ModelError(f"model: unsupported schema_version {version} (reader {SCHEMA_VERSION})")
    if model["pixel_shape"] not in PIXEL_SHAPES:
        raise ModelError(f"model.pixel_shape: expected one of {', '.join(PIXEL_SHAPES)}")
    _keys(model["pixels"], "model.pixels", _PIXEL_COLUMNS)
    _check_pixel_frame(model)
    detection = model["detection"]
    _keys(detection, "model.detection", _DETECTION, frozenset(_DETECTION_OPTIONAL))
    _curve(detection["quantum_efficiency"], "model.detection.quantum_efficiency")
    if detection.get("filter") is not None:
        _keys(detection["filter"], "model.detection.filter", _TABLE)
    if detection.get("filter_angle") is not None:
        if detection["filter_angle"] not in FILTER_ANGLES:
            raise ModelError(
                f"model.detection.filter_angle: expected one of {', '.join(FILTER_ANGLES)}"
            )
        if detection.get("filter") is None:
            raise ModelError("model.detection.filter_angle needs a detection filter table")
    if detection.get("light_guide") is not None:
        _curve(detection["light_guide"], "model.detection.light_guide")
    _keys(model["spe"], "model.spe", _SPE, _SPE_OPTIONAL)
    _curve(model["spe"]["amplitude_pdf"], "model.spe.amplitude_pdf")
    if model["spe"].get("amplitude_pdf_nsb") is not None:
        _curve(model["spe"]["amplitude_pdf_nsb"], "model.spe.amplitude_pdf_nsb")
    electronics = model["electronics"]
    _keys(electronics, "model.electronics", _ELECTRONICS, _ELECTRONICS_OPTIONAL)
    if not isinstance(electronics["gains"], list) or not electronics["gains"]:
        raise ModelError("model.electronics.gains: expected a non-empty list")
    for i, gain in enumerate(electronics["gains"]):
        _keys(gain, f"model.electronics.gains[{i}]", _GAIN)
        _curve(gain["pulse_shape"], f"model.electronics.gains[{i}].pulse_shape")
    if electronics.get("pixel_current") is not None:
        _keys(electronics["pixel_current"], "model.electronics.pixel_current", _PIXEL_CURRENT)
    airmass = electronics.get("nsb_autoscale_airmass")
    if airmass is not None and (
        not isinstance(airmass, list)
        or len(airmass) != 2
        or not all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in airmass)
    ):
        raise ModelError("model.electronics.nsb_autoscale_airmass: expected [fraction, extinction]")
    trigger = model["trigger"]
    _keys(trigger, "model.trigger", _TRIGGER, frozenset(_TRIGGER_OPTIONAL))
    if trigger["kind"] not in TRIGGER_KINDS:
        raise ModelError(f"model.trigger.kind: expected one of {', '.join(TRIGGER_KINDS)}")
    if trigger["kind"] != "digital_sum":
        for key in sorted(_TRIGGER_ANALOG_PATH):
            if trigger.get(key) is None:
                raise ModelError(f"model.trigger: missing {key} (analog trigger path)")
        _curve(trigger["pulse_shape"], "model.trigger.pulse_shape")
    if not isinstance(trigger["groups"], list) or not trigger["groups"]:
        raise ModelError("model.trigger.groups: expected a non-empty list")
    for i, group in enumerate(trigger["groups"]):
        _keys(group, f"model.trigger.groups[{i}]", _GROUP | _GROUP_OPTIONAL, _GROUP_OPTIONAL)
    _keys(model["provenance"], "model.provenance", _PROVENANCE, frozenset(_PROVENANCE_OPTIONAL))
    for i, entry in enumerate(model["provenance"].get("applied_upstream", [])):
        _keys(entry, f"model.provenance.applied_upstream[{i}]", {"name", "applied_by", "value"})
    if model.get("variations") is not None:
        _variations(model["variations"])
    if model.get("optics") is not None:
        _keys(model["optics"], "model.optics", _OPTICS)
    return model


def load(path: str | os.PathLike) -> dict:
    """Read and check a camera model file (JSON). Raises ModelError or OSError."""
    with open(path, encoding="utf-8") as file:
        try:
            model = json.load(file)
        except json.JSONDecodeError as error:
            raise ModelError(f"{os.fspath(path)}: not valid JSON ({error})") from error
    return check(model)


def summary(model: dict) -> dict[str, Any]:
    """Key figures of a checked model, for ``obdeect camera check``."""
    pixels = model["pixels"]
    electronics = model["electronics"]
    trigger = model["trigger"]
    return {
        "name": model["name"],
        "telescope": model["provenance"]["telescope"],
        "model_version": model["provenance"]["model_version"],
        "pixels": len(pixels["x"]),
        "enabled_pixels": sum(1 for e in pixels["enabled"] if e),
        "pixel_shape": model["pixel_shape"],
        "gains": len(electronics["gains"]),
        "sampling_rate_ghz": electronics["sampling_rate"],
        "n_samples": electronics["n_samples"],
        "trigger": trigger["kind"],
        "trigger_groups": len(trigger["groups"]),
        "threshold": trigger["threshold"],
        "ignored_settings": [entry["name"] for entry in model["provenance"].get("ignored", [])],
    }
