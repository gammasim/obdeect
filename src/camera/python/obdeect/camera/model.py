"""Camera models (``docs/camera/model.md``): reading, key checks and summaries.

A model file is JSON written by simtools. :func:`load` checks the schema name and version and
rejects missing or unknown keys; the native core (``_core.validate_model``) then checks the
values. :func:`check` returns the model unchanged: no default is written into it here. The
defaults of optional keys are applied by the native loader (``cpp/bindings/core.cpp``); they are
listed in the defaults table of ``docs/camera/model.md``.
"""

import json
import math
import os
from typing import Any

SCHEMA = "obdeect.camera.model"
SCHEMA_VERSION = "1.0.0"

PIXEL_SHAPES = ("circle", "hexagon", "square")
PIXEL_FRAMES = ("sim_telarray", "T")
MIRROR_CLASSES = (1, 2)
TRIGGER_KINDS = ("analog_sum", "majority", "digital_sum")
FILTER_ANGLES = ("pixel_normal", "camera_axis")
ZERO_CLIPPING = ("none", "after_shaping", "after_presummation")
GAIN_NAMES = ("high_gain", "low_gain")
DETECTOR_TYPES = ("pmt", "sipm")
WINDOW_TYPES = ("traced", "filter")

_CURVE = {"x", "y"}
_TABLE = {"u", "v", "values"}
_LAYOUT_REQUIRED = {
    "id",
    "module",
    "enabled",
    "x",
    "y",
    "z",
    "nx",
    "ny",
    "nz",
    "relative_qe",
    "relative_gain",
    "nsb_rate",
    "time_offset",
}
_TOP = {"schema", "schema_version", "name", "camera", "conditions", "run", "provenance"}
_TOP_OPTIONAL = frozenset({"optics"})
_CAMERA = {"pixels", "entrance", "photodetector", "signal_chain", "digitiser", "readout", "trigger"}
_PIXELS = {"shape", "size", "rotation", "frame", "mirror_class", "layout", "light_guide"}
_PIXELS_OPTIONAL = frozenset({"light_guide", "frame", "mirror_class"})
_ENTRANCE = {"window", "transmission"}
_ENTRANCE_OPTIONAL = frozenset({"transmission"})
_PHOTODETECTOR = {
    "type",
    "detection_efficiency",
    "collection_efficiency",
    "gain",
    "sipm",
    "pmt",
    "timing",
    "single_pe_response",
    "equalisation",
}
_PHOTODETECTOR_OPTIONAL = frozenset({"sipm", "pmt"})
_DETECTION_EFFICIENCY_OPTIONAL = frozenset({"relative_sigma"})
_GAIN_OPTIONAL = frozenset({"relative_sigma"})
_SIPM = {"cell_count"}
_PMT = {
    "transit_time",
    "transit_time_first_dynode",
    "first_dynode_fraction",
    "gain_index",
    "relative_sigma",
}
_PMT_OPTIONAL = frozenset({"relative_sigma"})
_TIMING = {"measurement_error", "photon_jitter", "event_sigma"}
_TIMING_OPTIONAL = frozenset({"measurement_error", "event_sigma"})
_SPE = {"amplitude_pdf", "amplitude_pdf_nsb"}
_SPE_OPTIONAL = frozenset({"amplitude_pdf_nsb"})
_EQUALISATION = {"flatfielding"}
_SIGNAL_CHAIN = {"coupling", "gain_channels"}
_SIGNAL_CHAIN_OPTIONAL = frozenset({
    "photon_delay",
    "sensitivity_shared_between_gains",
    "transit_time_compensation",
})
_TTC = {"step", "error"}
_GAIN_CHANNEL = {"name", "pulse_shape", "amplitude", "pedestal", "noise", "saturation"}
_GAIN_CHANNEL_OPTIONAL = frozenset({
    "intensity_templates",
    "pedestal_sigma",
    "pedestal_event_sigma",
    "pedestal_calibration_sigma",
    "sensitivity_relative_sigma",
})
_INTENSITY_TEMPLATE = {"intensity", "pulse_shape"}
_DIGITISER = {"sampling_rate"}
_READOUT = {"window"}
_READOUT_WINDOW = {"bins", "offset"}
_TRIGGER = {"algorithm", "groups", "delay_compensation", "time_step"}
_TRIGGER_OPTIONAL = frozenset({
    "current_limit",
    "pixel_signal",
    "analog_sum",
    "majority",
    "digital_sum",
    "sector_output",
})
_CURRENT_LIMIT = {"limit", "spe_norm", "elementary_charge_c"}
_PIXEL_SIGNAL = {"amplitude", "coupling", "pulse_shape"}
_ANALOG_SUM = {"threshold", "clipping", "offset"}
_MAJORITY = {
    "threshold",
    "threshold_scaling",
    "gate_length",
    "gate_strict",
    "hysteresis",
    "signal_integral_threshold",
    "output_amplitude",
    "rise_time",
    "fall_time",
    "time_over_threshold",
}
_MAJORITY_OPTIONAL = frozenset({
    "threshold_sigma",
    "gate_length_sigma",
    "time_over_threshold_sigma",
    "output_amplitude_sigma_percent",
    "multiplicity_offset",
})
_DIGITAL_SUM = {
    "threshold",
    "clipping",
    "input_threshold",
    "offset",
    "pedestal_subtraction",
    "pre_clipping",
    "shaping",
    "shaping_centre",
    "prescale",
    "presummation_limit",
    "presummation_shift",
    "zero_clipping",
}
_PRESCALE = {"multiplier", "divisor"}
_SECTOR_OUTPUT = {"minimum_time", "minimum_signal_sum"}
_GROUP = {"id", "pixels", "required", "multiplicity"}
_GROUP_OPTIONAL = frozenset({"presum_from"})
_CONDITIONS = {"night_sky"}
_NIGHT_SKY = {"airmass_scaling"}
_AIRMASS = {"airglow_fraction", "extinction_coefficient"}
_OPTICS = {"focal_length", "effective_focal_length"}
_RUN = {"analog_step", "trace_start", "trace_length"}
_RUN_OPTIONAL = frozenset({
    "trigger_path_offset",
    "trigger_length",
    "min_photons",
    "min_photoelectrons",
    "store_photoelectrons",
})
_PROVENANCE = {"model_version", "telescope", "parameters"}
_PROVENANCE_OPTIONAL = frozenset({"ignored", "applied_upstream"})


class ModelError(ValueError):
    """A camera model that does not follow the schema."""


def _keys(section: Any, where: str, required: set[str], optional: frozenset = frozenset()):
    if not isinstance(section, dict):
        raise ModelError(f"{where}: expected an object")
    missing = sorted(required - optional - section.keys())
    if missing:
        raise ModelError(f"{where}: missing {', '.join(missing)}")
    unknown = sorted(section.keys() - required - optional)
    if unknown:
        raise ModelError(f"{where}: unknown {', '.join(unknown)}")


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _curve(value: Any, where: str):
    _keys(value, where, _CURVE)


def _intensity_templates(value: Any, where: str):
    """Check the optional intensity-dependent templates of a gain (at least two, intensity in
    photoelectrons >= 1, strictly increasing; docs/camera/model.md)."""
    name = f"{where}.intensity_templates"
    if not isinstance(value, list) or len(value) < 2:
        raise ModelError(f"{name}: expected a list of at least two templates")
    previous = None
    for j, template in enumerate(value):
        _keys(template, f"{name}[{j}]", _INTENSITY_TEMPLATE)
        intensity = template["intensity"]
        if not _is_number(intensity):
            raise ModelError(f"{name}[{j}].intensity: expected a number")
        if not math.isfinite(intensity) or intensity < 1.0:
            raise ModelError(f"{name}[{j}].intensity: expected a finite value >= 1 p.e.")
        if previous is not None and not intensity > previous:
            raise ModelError(f"{name}[{j}].intensity: intensities must be strictly increasing")
        previous = intensity
        _curve(template["pulse_shape"], f"{name}[{j}].pulse_shape")


def _layout(layout: Any):
    """Check the per-pixel columns: one value per pixel, unique pixel ids."""
    _keys(layout, "model.camera.pixels.layout", _LAYOUT_REQUIRED)
    count = len(layout["id"])
    if count == 0:
        raise ModelError("model.camera.pixels.layout: no pixels")
    for key in _LAYOUT_REQUIRED:
        if len(layout[key]) != count:
            raise ModelError(f"model.camera.pixels.layout.{key}: expected {count} values")
    if len(set(layout["id"])) != count:
        raise ModelError("model.camera.pixels.layout.id: pixel ids must be unique")
    return count


def _window(value: Any):
    if value is None:
        return
    if not isinstance(value, dict) or value.get("type") not in WINDOW_TYPES:
        raise ModelError(
            f"model.camera.entrance.window: expected null or a type of {', '.join(WINDOW_TYPES)}"
        )
    if value["type"] == "traced":
        _keys(value, "model.camera.entrance.window", {"type"})
        return
    _keys(value, "model.camera.entrance.window", {"type", "filter"})
    table = value["filter"]
    _keys(table, "model.camera.entrance.window.filter", _TABLE | {"angle"})
    if table["angle"] not in FILTER_ANGLES:
        raise ModelError(
            f"model.camera.entrance.window.filter.angle: expected one of {', '.join(FILTER_ANGLES)}"
        )


def _photodetector(pd: Any):
    _keys(pd, "model.camera.photodetector", _PHOTODETECTOR, _PHOTODETECTOR_OPTIONAL)
    if pd["type"] not in DETECTOR_TYPES:
        raise ModelError(
            f"model.camera.photodetector.type: expected one of {', '.join(DETECTOR_TYPES)}"
        )
    _keys(
        pd["detection_efficiency"],
        "model.camera.photodetector.detection_efficiency",
        _CURVE | _DETECTION_EFFICIENCY_OPTIONAL,
        _DETECTION_EFFICIENCY_OPTIONAL,
    )
    _keys(pd["gain"], "model.camera.photodetector.gain", {"value"} | _GAIN_OPTIONAL, _GAIN_OPTIONAL)
    if pd.get("sipm") is not None:
        _keys(pd["sipm"], "model.camera.photodetector.sipm", _SIPM)
    if pd.get("pmt") is not None:
        _keys(pd["pmt"], "model.camera.photodetector.pmt", _PMT, _PMT_OPTIONAL)
    _keys(pd["timing"], "model.camera.photodetector.timing", _TIMING, _TIMING_OPTIONAL)
    _keys(
        pd["single_pe_response"],
        "model.camera.photodetector.single_pe_response",
        _SPE,
        _SPE_OPTIONAL,
    )
    _curve(
        pd["single_pe_response"]["amplitude_pdf"],
        "model.camera.photodetector.single_pe_response.amplitude_pdf",
    )
    if pd["single_pe_response"].get("amplitude_pdf_nsb") is not None:
        _curve(
            pd["single_pe_response"]["amplitude_pdf_nsb"],
            "model.camera.photodetector.single_pe_response.amplitude_pdf_nsb",
        )
    _keys(pd["equalisation"], "model.camera.photodetector.equalisation", _EQUALISATION)


def _signal_chain(chain: Any):
    _keys(chain, "model.camera.signal_chain", _SIGNAL_CHAIN, _SIGNAL_CHAIN_OPTIONAL)
    gains = chain["gain_channels"]
    if not isinstance(gains, list) or not gains:
        raise ModelError("model.camera.signal_chain.gain_channels: expected a non-empty list")
    names = [gain.get("name") if isinstance(gain, dict) else None for gain in gains]
    if names != list(GAIN_NAMES[: len(gains)]):
        raise ModelError(
            "model.camera.signal_chain.gain_channels: names must be high_gain, then low_gain"
        )
    for i, gain in enumerate(gains):
        where = f"model.camera.signal_chain.gain_channels[{i}]"
        _keys(gain, where, _GAIN_CHANNEL | _GAIN_CHANNEL_OPTIONAL, _GAIN_CHANNEL_OPTIONAL)
        _curve(gain["pulse_shape"], f"{where}.pulse_shape")
        if "intensity_templates" in gain:
            _intensity_templates(gain["intensity_templates"], where)
    if "transit_time_compensation" in chain:
        _keys(
            chain["transit_time_compensation"],
            "model.camera.signal_chain.transit_time_compensation",
            _TTC,
        )


def _pixel_signal(value: Any):
    if value is None:
        return
    _keys(value, "model.camera.trigger.pixel_signal", _PIXEL_SIGNAL)
    _curve(value["pulse_shape"], "model.camera.trigger.pixel_signal.pulse_shape")


def _current_limit(value: Any):
    if value is not None:
        _keys(value, "model.camera.trigger.pixel.current_limit", _CURRENT_LIMIT)


def _majority(value: Any):
    if value is None:
        return
    _keys(
        value, "model.camera.trigger.majority", _MAJORITY | _MAJORITY_OPTIONAL, _MAJORITY_OPTIONAL
    )


def _digital_sum(value: Any):
    if value is None:
        return
    _keys(value, "model.camera.trigger.digital_sum", _DIGITAL_SUM)
    _keys(value["prescale"], "model.camera.trigger.digital_sum.prescale", _PRESCALE)


def _trigger(trigger: Any, pixel_ids: set[int]):
    _keys(trigger, "model.camera.trigger", _TRIGGER | _TRIGGER_OPTIONAL, _TRIGGER_OPTIONAL)
    kind = trigger["algorithm"]
    if kind not in TRIGGER_KINDS:
        raise ModelError(
            f"model.camera.trigger.algorithm: expected one of {', '.join(TRIGGER_KINDS)}"
        )
    used = {"analog_sum": "analog_sum", "majority": "majority", "digital_sum": "digital_sum"}
    for key in ("analog_sum", "majority", "digital_sum"):
        if (trigger.get(key) is not None) != (key == used[kind]):
            raise ModelError(f"model.camera.trigger.{key}: must be given for {kind} only")
    if kind == "digital_sum":
        if trigger.get("pixel_signal") is not None:
            raise ModelError("model.camera.trigger.pixel_signal: not used by a digital sum")
    else:
        if trigger.get("pixel_signal") is None:
            raise ModelError(f"model.camera.trigger.pixel_signal: required for {kind}")
        _pixel_signal(trigger["pixel_signal"])
    _current_limit(trigger.get("current_limit"))
    if trigger.get("analog_sum") is not None:
        _keys(trigger["analog_sum"], "model.camera.trigger.analog_sum", _ANALOG_SUM)
    _majority(trigger.get("majority"))
    _digital_sum(trigger.get("digital_sum"))
    if trigger.get("sector_output") is not None:
        _keys(trigger["sector_output"], "model.camera.trigger.sector_output", _SECTOR_OUTPUT)
    groups = trigger["groups"]
    if not isinstance(groups, list) or not groups:
        raise ModelError("model.camera.trigger.group.definition: expected a non-empty list")
    for i, group in enumerate(groups):
        where = f"model.camera.trigger.group.definition[{i}]"
        _keys(group, where, _GROUP | _GROUP_OPTIONAL, _GROUP_OPTIONAL)
        multiplicity = group["multiplicity"]
        if isinstance(multiplicity, bool) or not isinstance(multiplicity, int) or multiplicity < 1:
            raise ModelError(
                f"{where}.multiplicity: expected an integer >= 1, found {multiplicity!r}"
            )
        unknown = [pixel for pixel in group["pixels"] if pixel not in pixel_ids]
        if unknown:
            raise ModelError(f"{where}.pixels: unknown pixel ids {unknown}")
        if len(group["required"]) != len(group["pixels"]):
            raise ModelError(f"{where}.required: expected one value per member")
        if "presum_from" in group:
            if kind == "analog_sum":
                raise ModelError(f"{where}.presum_from: not allowed for analog sums")
            if len(group["presum_from"]) != len(group["pixels"]):
                raise ModelError(f"{where}.presum_from: expected one list per member")


def _optional_airmass(value: Any):
    if value is not None:
        _keys(value, "model.conditions.night_sky.airmass_scaling", _AIRMASS)


def _check_pixel_frame(pixels: dict):
    """Optional frame (absent or null = sim_telarray) and mirror_class (1 or 2).

    mirror_class is required if and only if frame is "T"; any other combination is an
    error, as is any other value. With "T" the sign of every pixel nz must follow the mirror class
    (light along +z for class 1, along -z for class 2; the normal points along the light).
    Mirrors the rules of CameraModel::validate in the native core.
    """
    frame = pixels.get("frame")
    if frame is not None and frame not in PIXEL_FRAMES:
        raise ModelError(
            f"model.camera.pixels.frame: expected one of {', '.join(PIXEL_FRAMES)}, not {frame!r}"
        )
    mirror = pixels.get("mirror_class")
    if frame == "T" and mirror is None:
        raise ModelError('model.camera.pixels.frame "T" needs mirror_class (1 or 2)')
    if frame in (None, "sim_telarray") and mirror is not None:
        raise ModelError(
            'model.camera.pixels.mirror_class is given with frame "sim_telarray" (only "T")'
        )
    if mirror is not None and (
        not isinstance(mirror, int) or isinstance(mirror, bool) or mirror not in MIRROR_CLASSES
    ):
        raise ModelError(f"model.camera.pixels.mirror_class: expected 1 or 2, not {mirror!r}")
    if frame == "T":
        dual = mirror == 2
        for index, nz in enumerate(pixels["layout"]["nz"]):
            if not (nz < 0.0 if dual else nz > 0.0):
                raise ModelError(
                    f"model.camera.pixels.layout.nz[{index}]: frame 'T' with mirror_class "
                    f"{mirror} needs "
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
    camera = model["camera"]
    _keys(camera, "model.camera", _CAMERA)
    pixels = camera["pixels"]
    _keys(pixels, "model.camera.pixels", _PIXELS, _PIXELS_OPTIONAL)
    if pixels["shape"] not in PIXEL_SHAPES:
        raise ModelError(f"model.camera.pixels.shape: expected one of {', '.join(PIXEL_SHAPES)}")
    _layout(pixels["layout"])
    _check_pixel_frame(pixels)
    pixel_ids = set(pixels["layout"]["id"])
    if pixels.get("light_guide") is not None:
        _curve(pixels["light_guide"], "model.camera.pixels.light_guide")
    _keys(camera["entrance"], "model.camera.entrance", _ENTRANCE, _ENTRANCE_OPTIONAL)
    _window(camera["entrance"]["window"])
    _photodetector(camera["photodetector"])
    _signal_chain(camera["signal_chain"])
    _keys(camera["digitiser"], "model.camera.digitiser", _DIGITISER)
    _keys(camera["readout"], "model.camera.readout", _READOUT)
    _keys(camera["readout"]["window"], "model.camera.readout.window", _READOUT_WINDOW)
    _trigger(camera["trigger"], pixel_ids)
    conditions = model["conditions"]
    _keys(conditions, "model.conditions", _CONDITIONS)
    _keys(conditions["night_sky"], "model.conditions.night_sky", _NIGHT_SKY)
    _optional_airmass(conditions["night_sky"]["airmass_scaling"])
    _keys(model["run"], "model.run", _RUN | _RUN_OPTIONAL, _RUN_OPTIONAL)
    _keys(model["provenance"], "model.provenance", _PROVENANCE, _PROVENANCE_OPTIONAL)
    for i, entry in enumerate(model["provenance"].get("applied_upstream", [])):
        _keys(entry, f"model.provenance.applied_upstream[{i}]", {"name", "applied_by", "value"})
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
    camera = model["camera"]
    layout = camera["pixels"]["layout"]
    trigger = camera["trigger"]
    return {
        "name": model["name"],
        "telescope": model["provenance"]["telescope"],
        "model_version": model["provenance"]["model_version"],
        "pixels": len(layout["id"]),
        "enabled_pixels": sum(1 for e in layout["enabled"] if e),
        "pixel_shape": camera["pixels"]["shape"],
        "gains": len(camera["signal_chain"]["gain_channels"]),
        "sampling_rate_ghz": camera["digitiser"]["sampling_rate"],
        "n_samples": camera["readout"]["window"]["bins"],
        "trigger": trigger["algorithm"],
        "trigger_groups": len(trigger["groups"]),
        "ignored_settings": [entry["name"] for entry in model["provenance"].get("ignored", [])],
    }
