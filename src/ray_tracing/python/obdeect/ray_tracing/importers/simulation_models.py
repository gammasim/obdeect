"""simulation-models importer: compile telescope parameter records into an optical model.

The only core-facing module that knows simulation-models parameter names, the OBS-<site>
observation records and the sim_telarray file conventions. Nothing else depends on them."""

from __future__ import annotations

import functools
import hashlib
import json
import math
import random
import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from statistics import NormalDist
from typing import Any

from obdeect.ray_tracing.bounds import optics_top_z_m
from obdeect.ray_tracing.errors import ModelError
from obdeect.ray_tracing.hashing import model_hash
from obdeect.ray_tracing.importers.hull import convex_hull
from obdeect.ray_tracing.importers.sim_telarray import (
    SHAPES,
    components,
    evaluate,
    length_m,
    length_unit_m,
    lengths_m,
    number,
    read_mirror_list,
    read_response,
    read_segmentation,
    read_spatial_map,
    read_structure_table,
    secondary_segment_frame,
    segmentation_from_record,
    signed_length_m,
)
from obdeect.ray_tracing.propagation import ambient_refractive_index

MODEL_SCHEMA = "obdeect.optical-model"
MODEL_SCHEMA_VERSION = "0.1.0"
# Structure table (masts, quadrupods, dish frame); see
# docs/ray-tracing/optical-models.md#telescope-structure.
STRUCTURE_PARAMETER = "telescope_structure"
ALL_LEGS = ["incoming", "after_primary", "after_secondary"]
REFRACTIVE_INDEX_RANGE = (1.0, 3.0)  # Plausible bounds for a window material.


class _Parameters:
    """Parameter records; remembers which ones the compiler used."""

    def __init__(self, records: Mapping[str, dict[str, Any]], read_file: Callable[[str], str]):
        self._records = records
        self._read_file = read_file
        self.used: set[str] = set()
        self.files: dict[str, str] = {}

    def __contains__(self, name: str) -> bool:
        return name in self._records

    def record(self, name: str) -> dict[str, Any]:
        if name not in self._records:
            raise ModelError(f"missing parameter {name}")
        self.used.add(name)
        return self._records[name]

    def value(self, name: str, default: Any = None) -> Any:
        return self.record(name).get("value") if name in self else default

    def require(self, name: str) -> Any:
        """The value of a parameter the compiler cannot do without (no default)."""
        return self.record(name).get("value")

    def file(self, name: str) -> tuple[str, str]:
        """Contents of the parameter's file and its RPOL options (``file#rpol:options``)."""
        value = self.value(name)
        if not isinstance(value, str) or not value or value.lower() == "none":
            raise ModelError(f"parameter {name} names no file")
        contents = self._read_file(name)
        self.files[name] = hashlib.sha256(contents.encode()).hexdigest()
        return contents, value.partition("#rpol:")[2]

    def has_file(self, name: str) -> bool:
        value = self.value(name) if name in self else None
        return isinstance(value, str) and bool(value) and value.lower() != "none"


# Keys the compiler writes to the provenance block; the caller's provenance must not use them.
PROVENANCE_KEYS = (
    "configuration_seed",
    "zenith_deg",
    "structure",
    "parameters",
    "files_sha256",
    "camera_window",
)
# How a camera window given by its records is treated: "flat" does not trace it (the flat-window
# approximation: camera_filter holds the window transmission downstream); "sphere" traces
# its geometry, timing and transmission. There is no default: a model with
# window records must choose.
CAMERA_WINDOW_MODES = ("flat", "sphere")


def compile_model(
    records: Mapping[str, dict[str, Any]],
    read_file: Callable[[str], str],
    *,
    configuration_seed: int,
    propagation_group_index: float,
    zenith_deg: float | None = None,
    provenance: dict[str, Any] | None = None,
    camera_window: str | None = None,
) -> dict[str, Any]:
    """Return the optical model as a JSON-serialisable dictionary.

    Parameters
    ----------
    records
        simulation-models parameter records by name (``value``, ``unit``, ...).
    read_file
        Returns the text of the file named by a parameter (its ``value``).
    configuration_seed
        Seed of the one-time random mirror errors (focal lengths, placement,
        alignment). The realised geometry is stored in the model.
    zenith_deg
        Telescope zenith angle for zenith-dependent focus and alignment errors;
        None uses the reference angle of each parameter.
    propagation_group_index
        Group refractive index of air at the telescope, for arrival times. Required: the
        compiler has no default (the simulation-models site gives it, see `compile_telescope`).
    provenance
        Identity of the model (name, version, site), stored unchanged. Its keys must not be
        one of PROVENANCE_KEYS, which the compiler writes.
    camera_window
        Treatment of a camera window given by its records (see CAMERA_WINDOW_MODES): "flat"
        (not traced) or "sphere" (trace refraction, delay and transmission). A traced window
        requires camera_filter to be none to avoid counting its transmission twice.
        Required when the records contain a camera window, which is recorded in the provenance.
    """
    if isinstance(configuration_seed, bool) or not isinstance(configuration_seed, int):
        raise ModelError("configuration seed must be an integer")
    if not 0 <= configuration_seed < 2**64:
        raise ModelError("configuration seed must fit in 64 bits")
    reserved = sorted(set(provenance or {}) & set(PROVENANCE_KEYS))
    if reserved:
        raise ModelError(f"provenance keys {', '.join(reserved)} are written by the compiler")
    p = _Parameters(records, read_file)
    notes: list[str] = []
    mirror_class = p.require("mirror_class")
    window_present = _check_camera_window_records(p, camera_window)
    trace_window = window_present and camera_window == "sphere"
    if window_present and not trace_window:
        p.used.update(name for name in CAMERA_WINDOW_NAMES if name in p)
        _camera_window_tables(p)
        notes.append(
            "camera window not traced (camera_window 'flat', the flat-window approximation): "
            "camera_filter holds its transmission"
        )
    if mirror_class == 0:
        optics = _segmented_telescope(p, configuration_seed, zenith_deg, trace_window=trace_window)
    elif mirror_class == 2:
        optics = _dual_mirror_telescope(p, zenith_deg, trace_window=trace_window)
    else:
        raise ModelError(f"mirror_class {mirror_class} is not supported")

    next_id = 1 + max(
        _surface_ids(optics)
    )  # Obscurers follow the optical surfaces in the id space.
    obscurers = optics.pop("obscurers")
    structure = _structure(p, next_id + len(obscurers))
    obscurers += structure
    for index, obscurer in enumerate(obscurers[: len(obscurers) - len(structure)]):
        obscurer["id"] = next_id + index
    optics["obscurers"] = obscurers

    transmission = None
    if "telescope_transmission" in p:
        if structure:
            p.used.add("telescope_transmission")
            notes.append(
                "telescope_transmission is not applied: "
                "the model's structure geometry shadows instead"
            )
        else:
            transmission = _telescope_transmission(p, dual=mirror_class == 2)
    optics["telescope_transmission"] = transmission
    camera = _camera_transmission(p)
    if camera is not None:
        optics["camera_transmission"] = camera
        notes.append("camera_transmission is applied by the trace (efficiency status applied)")
    if not propagation_group_index >= 1.0:
        raise ModelError("propagation group index must be >= 1")
    optics["propagation_group_index"] = propagation_group_index
    axes_offset = _axes_offset_m(p, zenith_deg)
    if any(axes_offset):
        optics["axes_offset_m"] = axes_offset
    model = {
        "schema": MODEL_SCHEMA,
        "schema_version": MODEL_SCHEMA_VERSION,
        "sampling": _sampling(p, optics),
        "provenance": {
            **(provenance or {}),
            "configuration_seed": configuration_seed,
            "zenith_deg": zenith_deg,
            "structure": bool(structure),
            "parameters": {name: records[name].get("parameter_version") for name in sorted(p.used)},
            "files_sha256": dict(sorted(p.files.items())),
            **({"camera_window": camera_window} if window_present else {}),
        },
        "notes": notes,
        "optics": optics,
    }
    model["sha256"] = model_hash(model)
    return model


def _axes_offset_m(p: _Parameters, zenith_deg: float | None) -> list[float]:
    """Offset of the optical origin from the telescope sphere centre, telescope frame [m].

    The ``axes_offsets`` record (sim_telarray ``axes_offset``) holds the horizontal offset
    between the azimuth and altitude axes followed by the altitude-to-optical-axis offset.
    The first component transforms to (along*cos(theta), 0, along*sin(theta)); the second is
    subtracted along telescope-frame x. Zero when the record is absent or zero; a non-zero
    offset needs the zenith angle.
    """
    if "axes_offsets" not in p:
        return [0.0, 0.0, 0.0]
    values, units = components(p.record("axes_offsets"), "axes_offsets")
    if len(values) > 2:
        raise ModelError("axes_offsets has more than two components")
    along = number(values[0], "axes_offsets") * length_unit_m(units[0], "axes_offsets")
    transverse = (
        number(values[1], "axes_offsets") * length_unit_m(units[1], "axes_offsets")
        if len(values) == 2
        else 0.0
    )
    if along == 0.0 and transverse == 0.0:
        return [0.0, 0.0, 0.0]
    if zenith_deg is None:
        raise ModelError("axes_offsets needs the telescope zenith angle")
    theta = math.radians(zenith_deg)
    return [along * math.cos(theta) - transverse, 0.0, along * math.sin(theta)]


def _sampling(p: _Parameters, optics: dict[str, Any]) -> dict[str, float]:
    """Sample a disk of 1.2 times the dish radius, perpendicular to the optical axis at the dish
    reference height. Star photons start 1 m above the highest point of the optics.

    The height is the larger of two bounds: the highest vertex, facet centre, focal plane and
    obscurer point (the heights used before the asphere rims and the obscurer walls were
    bounded), and `bounds.optics_top_z_m`, which includes both. Models whose heights already
    cover the optics keep their start height. The asphere interpolation margin is left out: it
    is far below the 1 m offset.
    """
    overall = (
        signed_length_m(p.record("mirror_offset"), "mirror_offset") if "mirror_offset" in p else 0.0
    )
    primary = optics["primary"]
    if "facets" in primary:
        dish = max(
            math.hypot(*f["centre_m"][:2]) + 0.5 * f["diameter_m"] for f in primary["facets"]
        )
    else:
        dish = primary["asphere"]["outer_radius_m"]
    heights = [optics["focal_surface"].get("plane_z_m", 0.0)]
    for role in ("primary", "secondary"):
        mirror = optics.get(role) or {}
        heights += [f["centre_m"][2] for f in mirror.get("facets", [])]
        if "asphere" in mirror:
            heights.append(mirror["asphere"]["vertex_z_m"])
    if "asphere" in optics["focal_surface"]:
        heights.append(optics["focal_surface"]["asphere"]["vertex_z_m"])
    if "camera_window" in optics:
        window = optics["camera_window"]
        heights.append(window["outer_apex_z_m"])
        if window["shape"] == "flat":
            direction = 1 if window.get("axis_direction", "positive_z") == "positive_z" else -1
            heights.append(window["outer_apex_z_m"] + direction * window["thickness_m"])
        else:
            radius = window["radius_of_curvature_m"]
            # With a flat rim the spherical shell ends at the aperture; the flat ring lies at
            # the height of the cap edge.
            edge_radius = (
                window["aperture_radius_m"] if window.get("flat_rim") else window["outer_radius_m"]
            )
            direction = 1 if window.get("axis_direction", "positive_z") == "positive_z" else -1
            centre_z = window["outer_apex_z_m"] + direction * radius
            heights.append(centre_z - direction * math.sqrt(radius**2 - edge_radius**2))
            inner_radius = radius - window["thickness_m"]
            heights.append(centre_z - direction * math.sqrt(inner_radius**2 - edge_radius**2))
    for obscurer in optics["obscurers"]:
        for key in ("start_m", "end_m", "centre_m"):
            if key in obscurer:
                heights.append(obscurer[key][2])
        heights += [v[2] for v in obscurer.get("vertices_m", [])]
    heights.append(optics_top_z_m(optics, margin=False))
    return {
        "disk_radius_m": 1.2 * dish,
        "disk_z_m": -overall,
        "start_z_m": max(heights) + 1.0,
    }


def _surface_ids(optics: dict[str, Any]) -> list[int]:
    ids = [optics["focal_surface"]["id"]]
    if "camera_window" in optics:
        ids.append(optics["camera_window"]["id"])
    for role in ("primary", "secondary"):
        mirror = optics.get(role)
        if not mirror:
            continue
        ids += [f["id"] for f in mirror.get("facets", [])]
        ids += [s["id"] for s in mirror.get("segments", [])]
        if "asphere_id" in mirror:
            ids.append(mirror["asphere_id"])
    return ids


# --- Segmented single-mirror telescopes ---


def _segmented_telescope(
    p: _Parameters, seed: int, zenith_deg: float | None, *, trace_window: bool
) -> dict[str, Any]:
    focal_length = length_m(p.record("focal_length"), "focal_length")
    overall_offset = (
        signed_length_m(p.record("mirror_offset"), "mirror_offset") if "mirror_offset" in p else 0.0
    )
    facets = read_mirror_list(p.file("mirror_list")[0])
    fallback = (
        length_m(p.record("mirror_focal_length"), "mirror_focal_length", allow_zero=True)
        if ("mirror_focal_length" in p)
        else 0.0
    )
    for facet in facets:
        facet["focal_length_m"] = abs(facet["catalogue_focal_length_m"]) or fallback
    _panel_prescription(facets, p, seed)
    _nominal_placement(facets, p, focal_length, overall_offset)
    _panel_alignment(facets, p, seed, zenith_deg)
    primary: dict[str, Any] = {
        "facets": [
            {
                "id": f["id"],
                "centre_m": f["centre_m"],
                "normal": f["normal"],
                "tangent": f["tangent"],
                "map_tangent": f["map_tangent"],
                "shape": f["shape"],
                "diameter_m": f["diameter_m"],
                "radius_of_curvature_m": 2.0 * f["focal_length_m"],
            }
            for f in facets
        ],
        # Dish vertex on the optical axis: z = -mirror_offset (the facet sphere vertex is at 0).
        "vertex_z_m": -overall_offset + 0.0,  # + 0.0: no -0.0 in the file
    }
    _mirror_response(p, primary, "mirror_reflectivity", "mirror_degraded_reflection")
    _scatter(p, primary, surface_slopes=False)
    for name in ("primary_mirror_degraded_map", "primary_degraded_map"):
        if p.has_file(name):
            contents, filename, options = _file_args(p, name)
            primary["degradation"] = read_spatial_map(contents, filename, filename_options=options)
    focus = _focus_offset(p, zenith_deg)
    focal_plane_z = focal_length + focus - overall_offset
    camera_window = (
        _camera_window(
            p,
            surface_id=len(facets) + 1,
            focal_plane_z_m=focal_plane_z,
            nearest_mirror_z_m=max(f["centre_m"][2] for f in facets),
        )
        if trace_window
        else None
    )
    obscurers = _camera_body(p, focal_length - overall_offset, after_primary=False)
    optics = {
        "primary": primary,
        "secondary": None,
        "secondary_blocks_incoming": False,
        "focal_surface": {"id": len(facets), "plane_z_m": focal_plane_z},
        "obscurers": obscurers,
    }
    if camera_window is not None:
        optics["camera_window"] = camera_window
    return optics


CAMERA_WINDOW_NAMES = (
    "camera_window_parameters",
    "camera_window_refractive_index",
    "camera_window_transmittance",
)


def _check_camera_window_records(p: _Parameters, camera_window: str | None) -> bool:
    """Check the camera-window records against the chosen treatment; True if a window is given.

    Window records are never ignored silently: they need an explicit treatment, and a traced
    window must not be counted twice through camera_filter.
    """
    if camera_window is not None and camera_window not in CAMERA_WINDOW_MODES:
        raise ModelError(
            f"camera_window must be one of {', '.join(CAMERA_WINDOW_MODES)}, not {camera_window!r}"
        )
    if "camera_filter" in p:
        p.value("camera_filter")
    tables = [name for name in CAMERA_WINDOW_NAMES[1:] if name in p]
    if tables and "camera_window_parameters" not in p:
        raise ModelError(
            f"{', '.join(tables)} without camera_window_parameters (no window geometry)"
        )
    present = "camera_window_parameters" in p
    if not present:
        if camera_window == "sphere":
            raise ModelError("camera_window 'sphere' needs camera_window_parameters")
        return False
    if camera_window is None:
        raise ModelError(
            "the model has a camera window (camera_window_parameters): choose its treatment, "
            "camera_window 'flat' (not traced; camera_filter applies) or 'sphere' (traced)"
        )
    if camera_window == "sphere" and "camera_filter" in p:
        filter_value = p.value("camera_filter")
        if isinstance(filter_value, str) and filter_value.strip().lower() not in ("", "none"):
            raise ModelError(
                "camera window transmission would be counted twice through camera_filter"
            )
    return True


def _camera_window(
    p: _Parameters,
    *,
    surface_id: int,
    focal_plane_z_m: float,
    nearest_mirror_z_m: float,
    axis_direction: int = 1,
) -> dict[str, Any] | None:
    """Compile optional camera-window parameters and optical response tables."""
    name = "camera_window_parameters"
    if name not in p:
        return None
    parameters = p.value(name)
    if not isinstance(parameters, dict):
        raise ModelError(f"{name} must be a mapping")
    p.used.add(name)

    shape = parameters.get("shape")
    if shape not in ("flat", "sphere"):
        raise ModelError(f"{name}: unsupported shape {shape!r}")

    def length(key: str, *, allow_zero: bool = False) -> float:
        """Return the length parameter `key`, given as {"value": ..., "unit": ...}, in metres."""
        record = parameters.get(key)
        if not isinstance(record, dict) or set(record) != {"value", "unit"}:
            raise ModelError(f"{name}.{key} requires value and unit")
        return length_m(record, f"{name}.{key}", allow_zero=allow_zero)

    thickness_m = length("thickness")
    aperture_diameter_m = length("aperture_diameter")
    outer_diameter_m = length("outer_diameter")
    flange_offset_m = length("flange_offset", allow_zero=True)
    aperture_radius_m = aperture_diameter_m / 2.0
    outer_radius_m = outer_diameter_m / 2.0
    if aperture_diameter_m > outer_diameter_m:
        raise ModelError(f"{name}: aperture diameter exceeds outer diameter")

    flat_rim = parameters.get("flat_rim", False)
    if not isinstance(flat_rim, bool):
        raise ModelError(f"{name}.flat_rim must be a boolean")
    if flat_rim and shape != "sphere":
        raise ModelError(f"{name}.flat_rim requires shape 'sphere'")
    # A flat rim is a transparent plate, so the rim is not opaque unless stated (and then it
    # is an error).
    opaque_rim = parameters.get("opaque_rim", not flat_rim)
    if not isinstance(opaque_rim, bool):
        raise ModelError(f"{name}.opaque_rim must be a boolean")
    if flat_rim and opaque_rim:
        raise ModelError(f"{name}: flat_rim excludes opaque_rim")

    window: dict[str, Any] = {
        "opaque_rim": opaque_rim,
        "id": surface_id,
        "shape": shape,
        "axis_direction": "positive_z" if axis_direction > 0 else "negative_z",
        "thickness_m": thickness_m,
        "aperture_radius_m": aperture_radius_m,
        "outer_radius_m": outer_radius_m,
    }
    if flat_rim:
        window["flat_rim"] = True
    sag_m = 0.0
    inner_sag_m = 0.0
    if shape == "sphere":
        if parameters.get("radius_of_curvature") is None:
            raise ModelError(f"{name}: sphere requires radius_of_curvature")
        radius_m = length("radius_of_curvature")
        # The spheres reach out to the aperture for a flat rim (the ring beyond is a plane),
        # otherwise out to the outer radius. That edge also sets the flange plane.
        edge_radius_m = aperture_radius_m if flat_rim else outer_radius_m
        if edge_radius_m > radius_m:
            raise ModelError(f"{name}: invalid radius of curvature")
        if edge_radius_m > radius_m - thickness_m:
            what = "aperture" if flat_rim else "outer"
            raise ModelError(f"{name}: {what} diameter exceeds the inner surface radius")
        sag_m = radius_m - math.sqrt(radius_m * radius_m - edge_radius_m * edge_radius_m)
        inner_radius_m = radius_m - thickness_m
        inner_sag_m = inner_radius_m - math.sqrt(
            inner_radius_m * inner_radius_m - edge_radius_m * edge_radius_m
        )
        window["radius_of_curvature_m"] = radius_m
    distance_budget_m = axis_direction * (focal_plane_z_m - nearest_mirror_z_m) - flange_offset_m
    if sag_m >= distance_budget_m:
        raise ModelError(f"{name}: sag must be less than the available distance budget")
    # Both faces of a flat rim meet the cap's faces at the aperture (see flat_rim_inner_depth),
    # so the inner face of the whole window is at thickness + inner_sag from the apex.
    if flange_offset_m + sag_m <= thickness_m + inner_sag_m:
        raise ModelError(f"{name}: window would cross the focal surface")
    window["outer_apex_z_m"] = focal_plane_z_m - axis_direction * (flange_offset_m + sag_m)

    window["refractive_index"], window["internal_transmittance"] = _camera_window_tables(p)
    return window


def _camera_window_tables(p: _Parameters) -> tuple[dict[str, Any], dict[str, Any]]:
    """Validate and record the window's response tables in either camera mode."""
    name = "camera_window_parameters"
    refractive_name = "camera_window_refractive_index"
    transmittance_name = "camera_window_transmittance"
    if not p.has_file(refractive_name):
        raise ModelError(f"{name} requires {refractive_name} table")
    if not p.has_file(transmittance_name):
        raise ModelError(f"{name} requires {transmittance_name} table")
    refractive_contents, refractive_options = p.file(refractive_name)
    refractive_table = read_response(
        refractive_contents,
        refractive_name,
        "refractive_index",
        filename_options=refractive_options,
        value_range=REFRACTIVE_INDEX_RANGE,
        allow_constant=True,
    )
    transmittance_contents, transmittance_options = p.file(transmittance_name)
    transmittance_table = read_response(
        transmittance_contents,
        transmittance_name,
        "transmittance",
        filename_options=transmittance_options,
    )
    # The tracer reads both tables at normal incidence; an angular table would be ignored.
    for table_name, table in (
        (refractive_name, refractive_table),
        (transmittance_name, transmittance_table),
    ):
        if table["y"]:
            raise ModelError(
                f"{table_name} must not vary with incidence angle: "
                "the camera window uses wavelength-only tables"
            )
    refractive = response_grid(refractive_table, value_range=REFRACTIVE_INDEX_RANGE)
    transmittance = response_grid(transmittance_table)
    return refractive, transmittance


def _file_args(p: _Parameters, name: str) -> tuple[str, str, str]:
    contents, options = p.file(name)
    return contents, name, options


def _panel_prescription(facets: list[dict[str, Any]], p: _Parameters, seed: int) -> None:
    """Focal lengths and distances to the focus, with random errors."""
    if p.value("flip_mirrors", False) not in (False, True, 0, 1):
        raise ModelError("flip_mirrors must be boolean")
    if p.value("flip_mirrors", False):
        for facet in facets:
            facet["centre_m"][:2] = facet["centre_m"][:2][::-1]
            facet["shape"] = {
                "hexagon_flat_x": "hexagon_flat_y",
                "hexagon_flat_y": "hexagon_flat_x",
            }.get(facet["shape"], facet["shape"])
    focal = length_m(p.record("focal_length"), "focal_length")
    dish = length_m(p.record("dish_shape_length"), "dish_shape_length")
    parabolic = p.value("parabolic_dish")
    if not isinstance(parabolic, bool):
        raise ModelError("parabolic_dish must be boolean")
    radii = [math.hypot(*f["centre_m"][:2]) for f in facets]
    smallest, largest = min(radii), max(radii)
    grading = (
        signed_length_m(p.record("grading_of_focal_length"), "grading_of_focal_length")
        if "grading_of_focal_length" in p
        else 0.0
    )
    distance_sigma = (
        length_m(
            p.record("mirror_align_random_distance"),
            "mirror_align_random_distance",
            allow_zero=True,
        )
        if "mirror_align_random_distance" in p
        else 0.0
    )
    sigma, limit = (
        lengths_m(p.record("random_focal_length"), "random_focal_length", 2)
        if "random_focal_length" in p
        else (0.0, 0.0)
    )
    if sigma < 0 or limit < 0:
        raise ModelError("random_focal_length widths must be non-negative")
    scales = p.value("mirror_f_scale", [1.0] * len(facets))
    if not isinstance(scales, list):
        scales = [scales] * len(facets)
    if len(scales) != len(facets) or any(number(v, "mirror_f_scale") <= 0 for v in scales):
        raise ModelError("mirror_f_scale needs one positive scale per mirror")
    # mirror_f_scale multiplies the focal length of every mirror facet, whatever the source of
    # that focal length (mirror list value > 0 or < 0, or the fallback for 0). This deliberately
    # differs from sim_telarray (common/sim_config.c, near "mirror_flen_scale[i] > 0"), which
    # ignores the scale for mirrors that come from a mirror list.
    opt = [number(v, "mirror_opt") for v in p.value("mirror_opt", [0.0, 0.0, 0.0])]
    if len(opt) != 3:
        raise ModelError("mirror_opt needs three coefficients")
    # Focal length rules of sim_telarray (common/sim_config.c, mirror list read; and
    # tel_setup_primary in common/sim_imaging.c): a list value > 0 is used without random error; a
    # value < 0 is the focal length |f| with the random error but without the grading; 0 takes
    # mirror_focal_length (or the distance to the focus) with the grading and the random error.
    # The mirror_f_scale of each facet then multiplies the nominal focal length (before the
    # random error, which is absolute).
    for facet, radius, scale in zip(facets, radii, scales, strict=True):
        # Mirror-list z (see _nominal_placement): z > 0 fixes the height; z < 0 gives its magnitude
        # and a random distance error; z = 0 is the automatic prescription.
        z_file = facet["centre_m"][2]
        if z_file > 0:
            height = z_file
        elif z_file < 0:
            height = -z_file
        elif parabolic:
            height = radius**2 / (4 * dish)
        else:
            if radius > dish:
                raise ModelError("a mirror lies outside the dish sphere")
            height = dish - math.sqrt(dish * dish - radius * radius)
        nominal_distance = math.hypot(focal - height, radius)
        distance = nominal_distance * (1 + opt[2] + opt[1] * radius**2 / focal**2)
        rng = random.Random(f"obdeect-panel-distance-v1:{seed}:{facet['id']}")
        if z_file <= 0 and distance_sigma:
            distance += _gauss(rng) * distance_sigma
        if not distance > radius:
            raise ModelError("a mirror's distance to the focus must exceed its radial offset")
        facet["distance_m"] = distance
        catalogue = facet["catalogue_focal_length_m"]
        if catalogue > 0:
            facet["focal_length_m"] = catalogue * scale
            continue
        nominal = abs(catalogue) if catalogue < 0 else facet["focal_length_m"] or nominal_distance
        if catalogue == 0 and largest > smallest:
            nominal += grading * (radius - 0.5 * (smallest + largest)) / (largest - smallest)
        rng = random.Random(f"obdeect-panel-focal-v1:{seed}:{facet['id']}")
        # A limit above 100 sigma is taken as a uniform width (the reference compiler's rule for
        # wide limits, kept as it is): the Gaussian is then not sampled.
        if limit > 100 * sigma:
            error = limit * (rng.random() - 0.5)
        elif sigma:
            # Sample a clipped Gaussian by inverse CDF.
            lo = NormalDist().cdf(-limit / sigma) if limit else 0.0
            hi = NormalDist().cdf(limit / sigma) if limit else 1.0
            u = min(max(lo + (hi - lo) * rng.random(), 1e-300), 1 - 1e-16)
            error = sigma * NormalDist().inv_cdf(u)
        else:
            error = 0.0
        # The scale applies to the nominal focal length; the random error is absolute.
        facet["focal_length_m"] = nominal * scale + error
        if not facet["focal_length_m"] > 0:
            raise ModelError("a mirror's focal length must be positive")


def _gauss(rng: random.Random) -> float:
    """Standard normal deviate from uniforms only (stable across Python versions)."""
    return math.sqrt(-2.0 * math.log(1.0 - rng.random())) * math.cos(2.0 * math.pi * rng.random())


def _nominal_placement(
    facets: list[dict[str, Any]], p: _Parameters, focal: float, overall: float
) -> None:
    """Place mirror centres on the dish."""
    opt = [number(v, "mirror_opt") for v in p.value("mirror_opt", [0.0, 0.0, 0.0])]
    for facet in facets:
        x, y, z_file = facet["centre_m"]
        radius = math.hypot(x, y)
        distance = facet["distance_m"]
        z = z_file if z_file > 0 else focal - math.sqrt(distance * distance - radius * radius)
        facet["centre_m"] = [x, y, z - overall]
        facet["inclination"] = (
            0.5 * math.asin(radius / distance) * (1 + opt[0] * radius**2 / focal**2)
        )


def _panel_alignment(
    facets: list[dict[str, Any]], p: _Parameters, seed: int, zenith_deg: float | None
) -> None:
    """Apply random mirror tilts and compute the mirror frame."""
    widths = []
    for name in ("mirror_align_random_horizontal", "mirror_align_random_vertical"):
        if name not in p:
            widths.append(0.0)
            continue
        values, units = components(p.record(name), name, 4)
        if units[:2] != ["deg", "deg"]:
            raise ModelError(f"{name}: the first two components must be in degrees")
        rms, reference, cosine, sine = (math.radians(number(v, name)) for v in values)
        theta = math.radians(zenith_deg) if zenith_deg is not None else reference
        widths.append(
            math.sqrt(
                rms**2
                + cosine**2 * (math.cos(theta) - math.cos(reference)) ** 2
                + sine**2 * (math.sin(theta) - math.sin(reference)) ** 2
            )
        )
    for facet in facets:
        x, y, _ = facet["centre_m"]
        phi = math.atan2(y, x)
        rng = random.Random(f"obdeect-panel-alignment-v1:{seed}:{facet['id']}")
        horizontal, vertical = (_gauss(rng) * width for width in widths)
        inclination = (
            facet.pop("inclination") - horizontal * math.sin(phi) + vertical * math.cos(phi)
        )
        gamma = horizontal * math.cos(phi) + vertical * math.sin(phi)
        c, t = math.cos(phi), math.sin(phi)
        ci, si, cg, sg = (
            math.cos(inclination),
            math.sin(inclination),
            math.cos(gamma),
            math.sin(gamma),
        )
        facet["normal"] = [-c * si * cg - t * sg, -t * si * cg + c * sg, ci * cg]
        u = [c * ci, t * ci, si]
        v = [-t * cg + c * si * sg, c * cg + t * si * sg, -ci * sg]
        # Rotate the aperture frame by the mirror azimuth.
        facet["tangent"] = [c * a - t * b for a, b in zip(u, v, strict=True)]
        facet["map_tangent"] = u


def _focus_offset(p: _Parameters, zenith_deg: float | None) -> float:
    """Camera focus offset; zenith terms apply only when both are non-zero."""
    if "focus_offset" not in p:
        return 0.0
    values, units = components(p.record("focus_offset"), "focus_offset", 4)
    unit = length_unit_m(units[0], "focus_offset")
    base = number(values[0], "focus_offset") * unit
    if not values[2] and not values[3]:
        return base
    if not (values[2] and values[3]):
        raise ModelError("focus_offset: a zenith-dependent term needs both components (or none)")
    if zenith_deg is None:
        raise ModelError("a zenith-dependent focus offset needs the telescope zenith angle")
    theta, reference = math.radians(zenith_deg), math.radians(number(values[1], "focus_offset"))
    return base + unit * (
        number(values[2], "focus_offset") * (math.cos(theta) - math.cos(reference))
        + number(values[3], "focus_offset") * (math.sin(theta) - math.sin(reference))
    )


def _camera_body(p: _Parameters, front_z: float, *, after_primary: bool) -> list[dict[str, Any]]:
    """Construct camera body obscurers.

    Single-mirror telescopes test the projection of the incoming ray onto the
    camera front plane and, with a camera depth, onto its back plane. Dual-mirror
    telescopes test the rays between the mirrors against the camera back plane
    and an open circular side wall.
    """
    if "camera_body_diameter" not in p:
        return []
    diameter = length_m(p.record("camera_body_diameter"), "camera_body_diameter", allow_zero=True)
    if diameter == 0:
        return []
    shape = SHAPES.get(p.require("camera_body_shape"))
    if shape is None:
        raise ModelError("unsupported camera_body_shape")
    depth = (
        length_m(p.record("camera_depth"), "camera_depth", allow_zero=True)
        if "camera_depth" in p
        else 0.0
    )

    def plate(name: str, z: float, legs: list[str]) -> dict[str, Any]:
        return {
            "name": name,
            "group": "camera",
            "legs": legs,
            "shape": "plate",
            "centre_m": [0.0, 0.0, z],
            "normal": [0.0, 0.0, 1.0],
            "tangent": [1.0, 0.0, 0.0],
            "aperture": shape,
            "diameter_m": diameter,
        }

    if not after_primary:
        planes = [plate("camera-front", front_z, ["incoming"])]
        if depth > 0:
            planes.append(plate("camera-back", front_z + depth, ["incoming"]))
        return planes
    back = front_z - depth
    bodies = [plate("camera-back", back, ["after_primary"])]
    if depth > 0:
        bodies.append({
            "name": "camera-side-wall",
            "group": "camera",
            "legs": ["after_primary"],
            "shape": "frustum",
            "start_m": [0.0, 0.0, back],
            "end_m": [0.0, 0.0, front_z],
            "start_radius_m": 0.5 * diameter,
            "end_radius_m": 0.5 * diameter,
            "thickness_m": 0.0,
            "solid": False,
        })
    return bodies


def _mirror_response(
    p: _Parameters, mirror: dict[str, Any], table: str, degraded: str, same_as: str | None = None
) -> None:
    """Reflectivity resampled on a 1 nm grid, times the degradation factor.

    A secondary mirror without its own table (value "same" or no parameter)
    uses the primary reflectivity.
    """
    if same_as and (table not in p or str(p.value(table)).lower() == "same"):
        table = same_as
    if not p.has_file(table):
        return
    contents, options = p.file(table)
    factor = number(p.value(degraded, 1.0), degraded) if degraded in p else 1.0
    if not 0 <= factor <= 1:
        raise ModelError(f"{degraded} must be a fraction")
    mirror["reflectivity"] = json.loads(_response_json(contents, table, options, factor))


@functools.lru_cache(maxsize=16)
def _response_json(contents: str, name: str, options: str, factor: float) -> str:
    """Resampled response, cached: models differing only in mirror errors share it."""
    return json.dumps(
        response_grid(read_response(contents, name, filename_options=options), factor)
    )


def response_grid(
    table: dict[str, Any],
    factor: float = 1.0,
    *,
    value_range: tuple[float, float] = (0.0, 1.0),
) -> dict[str, Any]:
    """Resample a response table onto a 1 nm wavelength grid, within ``value_range``.

    1-D tables use their declared RPOL interpolation; 2-D tables are bilinear.
    """
    x, y, values = table["x"], table["y"], table["values"]
    start, stop = math.floor(x[0]), math.ceil(x[-1])
    # A one-row table is a constant; two grid nodes keep the grid valid for the tracer.
    stop = max(stop, start + 1)
    grid = [float(w) for w in range(start, stop + 1)]
    if not y:
        rows = [[factor * evaluate(x, values, table["interpolation"], w)] for w in grid]
    else:
        ny = len(y)
        columns = [[values[i * ny + j] for i in range(len(x))] for j in range(ny)]
        linear = {"boundary": "clamp", "scheme": 1}
        rows = [[factor * evaluate(x, column, linear, w) for column in columns] for w in grid]
    return {
        "wavelength_min_nm": grid[0],
        "wavelength_step_nm": 1.0,
        "incidence_deg": list(y) or [0.0],
        "values": [[_in_range(v, value_range) for v in row] for row in rows],
    }


def _in_range(value: float, value_range: tuple[float, float] = (0.0, 1.0)) -> float:
    """An interpolated response: rounding may take it just outside ``value_range``, which is
    clamped; a larger overshoot (a spline between tabulated values) is an error."""
    low, high = value_range
    if not low - 1e-9 <= value <= high + 1e-9:
        raise ModelError(f"interpolated response {value:.6g} lies outside [{low:g}, {high:g}]")
    return min(high, max(low, value))


def _scatter(p: _Parameters, mirror: dict[str, Any], *, surface_slopes: bool) -> None:
    if "mirror_reflection_random_angle" not in p:
        return
    name = "mirror_reflection_random_angle"
    values, units = components(p.record(name), name, 3)
    if units[0] != "deg" or units[2] not in ("deg", None):
        raise ModelError(f"{name}: the scattering angles must be in degrees")
    first, fraction, second = (number(v, "mirror_reflection_random_angle") for v in values)
    if not (0 <= first < 90 and 0 <= second < 90 and 0 <= fraction < 1):
        raise ModelError("invalid mirror_reflection_random_angle")
    mirror["scatter"] = {
        "sigma1_rad": math.radians(first),
        "fraction2": fraction,
        "sigma2_rad": math.radians(second),
        "method": "surface_slopes" if surface_slopes else "outgoing_angles",
    }


def _camera_transmission(p: _Parameters) -> float | None:
    """Constant camera transmission (sim_telarray camera_transmission) applied by the trace, or
    None when it is absent or 1. A factor of 1 is not written: a stream that names it applied
    would be refused by `obdeect stream to-simtel` in the frames where sim_telarray applies
    the factor again, although the factor has no effect."""
    if "camera_transmission" not in p:
        return None
    value = number(p.value("camera_transmission"), "camera_transmission")
    if not 0 < value <= 1:
        raise ModelError(f"camera_transmission {value:g} is outside (0, 1]")
    return None if value == 1 else value


def _telescope_transmission(p: _Parameters, *, dual: bool) -> dict[str, float]:
    """Method 1 enables the angular term; a zero scale
    means the camera half-angle."""
    values = p.value("telescope_transmission")
    values = values if isinstance(values, list) else [values]
    if not 1 <= len(values) <= 6:
        raise ModelError("telescope_transmission requires 1 to 6 components")
    t0, method, amplitude, scale, power, outer = [
        number(v, "telescope_transmission") for v in values
    ] + [0.0] * (6 - len(values))
    if not 0 <= t0 <= 1 or method not in (0, 1) or amplitude < 0:
        raise ModelError("invalid telescope_transmission")
    # Method 0 has no angular term: its amplitude must be zero, not silently dropped.
    if method == 0 and amplitude:
        raise ModelError("telescope_transmission method 0 has no amplitude; use method 1")
    if amplitude and not power > 0:
        raise ModelError("an angular telescope_transmission needs a positive power")
    # The dual-mirror tracer has no outer power: 0 (default) or 1 are the only values it can use.
    if dual and outer not in (0.0, 1.0):
        raise ModelError("telescope_transmission outer power is not supported for dual mirrors")
    if not scale:
        body = (
            length_m(p.record("camera_body_diameter"), "camera_body_diameter", allow_zero=True)
            if "camera_body_diameter" in p
            else 0.0
        )
        scale_rad = 0.5 * body / length_m(p.record("focal_length"), "focal_length")
    else:
        scale_rad = math.radians(scale)
    if amplitude and not scale_rad > 0:
        raise ModelError("an angular telescope_transmission needs a positive scale")
    return {
        "on_axis": t0,
        "amplitude": amplitude,
        "angular_scale_rad": scale_rad or 1.0,
        "power": power or 2.0,
        # The dual-mirror tracer uses the original form without outer power (see the check above).
        # Outer power 0 is the sim_telarray default for "not given", i.e. 1.
        "outer_power": 1.0 if dual else (outer or 1.0),
    }


# --- Dual-mirror telescopes ---


def _dual_mirror_telescope(
    p: _Parameters, zenith_deg: float | None, *, trace_window: bool
) -> dict[str, Any]:
    overall = (
        signed_length_m(p.record("mirror_offset"), "mirror_offset") if "mirror_offset" in p else 0.0
    )
    primary_surface = _asphere(p, "primary_mirror")
    secondary_surface = _asphere(p, "secondary_mirror")
    focal_surface = _asphere(p, "focal_surface", aperture=False)
    # Rotate the secondary frame by pi about y; its sag changes sign. As sim_telarray
    # (common/sim_config.c, "Secondary must always be in front of primary mirror"): a secondary
    # offset below the primary offset is mirrored, so the secondary is always in front of it.
    coefficients = secondary_surface["coefficients_m"]
    if coefficients[0] < primary_surface["coefficients_m"][0]:
        coefficients[0] = -coefficients[0]
    coefficients[1:] = [-c for c in coefficients[1:]]
    for surface in (primary_surface, secondary_surface, focal_surface):
        surface["coefficients_m"][0] -= overall
    camera_front = focal_surface["coefficients_m"][0]
    focal_surface["coefficients_m"][0] -= _focus_offset(p, zenith_deg)
    focal_surface["outer_radius_m"] = secondary_surface["outer_radius_m"]

    primary = {"asphere_id": 0, "asphere": _vertex_form(primary_surface), "segments": []}
    secondary = {"asphere_id": 1, "asphere": _vertex_form(secondary_surface), "segments": []}
    next_id = 3
    for mirror, name, transform in (
        (primary, "primary_mirror_segmentation", False),
        (secondary, "secondary_mirror_segmentation", True),
    ):
        if name not in p or p.value(name) is None:
            continue
        if p.has_file(name) and p.record(name).get("file"):
            segments = read_segmentation(p.file(name)[0])
        else:
            segments = segmentation_from_record(p.record(name))
        if transform:
            segments = secondary_segment_frame(segments)
        for segment in segments:
            segment["id"] = next_id
            next_id += 1
        mirror["segments"] = segments
    _mirror_response(p, primary, "mirror_reflectivity", "mirror_degraded_reflection")
    _mirror_response(
        p,
        secondary,
        "secondary_mirror_reflectivity",
        "secondary_mirror_degraded_reflection",
        same_as="mirror_reflectivity",
    )
    _scatter(p, primary, surface_slopes=True)
    _scatter(p, secondary, surface_slopes=True)
    for mirror, names, flip in (
        (primary, ("primary_mirror_degraded_map", "primary_degraded_map"), False),
        (secondary, ("secondary_mirror_degraded_map", "secondary_degraded_map"), True),
    ):
        for name in names:
            if p.has_file(name):
                contents, filename, options = _file_args(p, name)
                degradation = read_spatial_map(contents, filename, filename_options=options)
                mirror["degradation"] = _flip_x(degradation) if flip else degradation

    obscurers = _camera_body(p, camera_front, after_primary=True)
    blocks_incoming = True
    shadow = ("secondary_mirror_shadow_diameter", "secondary_mirror_shadow_offset")
    if all(name in p for name in shadow):
        diameter = signed_length_m(p.record(shadow[0]), shadow[0])
        if diameter < 0:
            diameter = 2 * secondary_surface["outer_radius_m"]
        offset = signed_length_m(p.record(shadow[1]), shadow[1])
        if offset < 0:
            raise ModelError(f"{shadow[1]} must not be negative (0 selects the automatic position)")
        if offset == 0:
            # Concave secondary: shadow plane at its rim; otherwise at its vertex.
            offset = secondary_surface["coefficients_m"][0]
            if secondary_surface["coefficients_m"][1] < 0:
                rho = 0.5 * diameter / secondary_surface["radial_scale_m"]
                offset = sum(
                    c * rho ** (2 * i) for i, c in enumerate(secondary_surface["coefficients_m"])
                )
        else:
            offset -= overall
        if diameter > 0:
            blocks_incoming = False
            obscurers.insert(
                0,
                {
                    "name": "secondary-shadow",
                    "group": "secondary",
                    "legs": ["incoming"],
                    "shape": "plate",
                    "centre_m": [0.0, 0.0, offset],
                    "normal": [0.0, 0.0, 1.0],
                    "tangent": [1.0, 0.0, 0.0],
                    "aperture": "circle",
                    "diameter_m": diameter,
                },
            )
    if "secondary_mirror_baffle" in p:
        baffle = _baffle(p.record("secondary_mirror_baffle"), overall)
        if baffle:
            obscurers.append(baffle)
    optics = {
        "primary": primary,
        "secondary": secondary,
        "secondary_blocks_incoming": blocks_incoming,
        "focal_surface": {"id": 2, "asphere": _vertex_form(focal_surface)},
        "obscurers": obscurers,
    }
    if trace_window:
        camera_window = _camera_window(
            p,
            surface_id=next_id,
            focal_plane_z_m=focal_surface["coefficients_m"][0],
            nearest_mirror_z_m=secondary_surface["coefficients_m"][0],
            axis_direction=-1,
        )
        if camera_window is not None:
            optics["camera_window"] = camera_window
    return optics


def _flip_x(table: dict[str, Any]) -> dict[str, Any]:
    """Map in the secondary's own frame -> telescope frame (x -> -x)."""
    return {
        **table,
        "x_m": [-v for v in reversed(table["x_m"])],
        "values": list(reversed(table["values"])),
    }


def _vertex_form(surface: dict[str, Any]) -> dict[str, Any]:
    coefficients = list(surface["coefficients_m"])
    vertex = coefficients[0]
    coefficients[0] = 0.0
    while len(coefficients) > 1 and coefficients[-1] == 0.0:
        coefficients.pop()
    return {
        "vertex_z_m": vertex,
        "inner_radius_m": surface["inner_radius_m"],
        "outer_radius_m": surface["outer_radius_m"],
        "radial_scale_m": surface["radial_scale_m"],
        "coefficients_m": coefficients,
    }


def _asphere(p: _Parameters, prefix: str, *, aperture: bool = True) -> dict[str, Any]:
    """Even polynomial z(r) in metres.

    Without a reference radius the coefficients are physical-centimetre powers;
    with one, z = R sum a_i (r/R)^(2i).
    """
    values, units = components(p.record(f"{prefix}_parameters"), f"{prefix}_parameters")
    if any(u != "cm" for u in units):
        raise ModelError(f"{prefix}_parameters must be in centimetres")
    if f"{prefix}_ref_radius" in p:
        scale = length_m(p.record(f"{prefix}_ref_radius"), f"{prefix}_ref_radius")
        coefficients = [number(v, prefix) * scale for v in values]
    else:
        scale = 1.0
        coefficients = [number(v, prefix) * 0.01 ** (1 - 2 * i) for i, v in enumerate(values)]
    surface = {
        "coefficients_m": coefficients,
        "radial_scale_m": scale,
        "inner_radius_m": 0.0,
        "outer_radius_m": 1.0,
    }
    if aperture:
        surface["outer_radius_m"] = 0.5 * length_m(
            p.record(f"{prefix}_diameter"), f"{prefix}_diameter"
        )
        surface["inner_radius_m"] = 0.5 * length_m(
            p.record(f"{prefix}_hole_diameter"), f"{prefix}_hole_diameter", allow_zero=True
        )
        if surface["inner_radius_m"] >= surface["outer_radius_m"]:
            raise ModelError(f"{prefix} hole must be smaller than the mirror")
    return surface


def _baffle(record: dict[str, Any], overall: float) -> dict[str, Any] | None:
    """Secondary baffle: an open cone wall.

    The values are z1, z2, R1, the wall thickness and R2 (zero: R2 = R1).
    A thickness not below R1 is the outer radius at z1.
    """
    values = record.get("value")
    if not isinstance(values, list) or not 3 <= len(values) <= 5:
        raise ModelError("secondary_mirror_baffle requires 3 to 5 lengths")
    z1, z2, r1, thickness, r2 = (
        lengths_m(record, "secondary_mirror_baffle", len(values)) + [0.0, 0.0]
    )[:5]
    if r1 == 0:
        return None
    r2 = r2 or r1
    if thickness >= r1 > 0:
        thickness -= r1
    if r1 < 0 or r2 < 0 or thickness < 0 or z1 == z2:
        raise ModelError("invalid secondary_mirror_baffle")
    return {
        "name": "secondary-baffle",
        "group": "secondary",
        "legs": ["incoming", "after_primary"],
        "shape": "frustum",
        "start_m": [0.0, 0.0, z1 - overall],
        "end_m": [0.0, 0.0, z2 - overall],
        "start_radius_m": r1,
        "end_radius_m": r2,
        "thickness_m": thickness,
        "solid": False,
    }


# --- Telescope structure: masts, quadrupods, dish frame ---


def _structure(p: _Parameters, first_id: int) -> list[dict[str, Any]]:
    """Opaque structure in the dish frame (z = 0 at the dish vertex).

    One row per element, by its ``shape``: ``cylinder`` (axis end points 1 and
    2, ``diameter``) or ``convex_polyhedron`` (the convex hull of its corner
    points 1, 2, ...). Columns a row does not use are nan.
    """
    if not p.has_file(STRUCTURE_PARAMETER):
        return []
    name = STRUCTURE_PARAMETER
    table = read_structure_table(p.file(name)[0], name)
    if table["frame"] != "primary_mirror_frame":
        raise ModelError(f"{name}: unsupported coordinate_frame {table['frame']}")
    if not {"id", "shape", "diameter", "x1", "x2"} <= set(table["columns"]):
        raise ModelError(f"{name} needs the columns id, shape, diameter and x1, y1, z1, ...")
    corners = sum(1 for column in table["columns"] if column[0] == "x" and column[1:].isdigit())
    missing = [
        f"{a}{i}" for i in range(1, corners + 1) for a in "xyz" if f"{a}{i}" not in table["columns"]
    ]
    if missing:
        raise ModelError(f"{name} lacks the columns {', '.join(missing)}")
    overall = (
        signed_length_m(p.record("mirror_offset"), "mirror_offset") if "mirror_offset" in p else 0.0
    )
    obscurers: list[dict[str, Any]] = []
    for row in table["rows"]:
        where = f"{name} {row['id']}"
        points = [[row[f"{a}{i}"] for a in "xyz"] for i in range(1, corners + 1)]
        if any(math.isnan(v) != math.isnan(point[0]) for point in points for v in point):
            raise ModelError(f"{where}: a point has nan and numeric coordinates")
        used = [[x, y, z - overall] for x, y, z in points if not math.isnan(x)]
        if any(math.isnan(point[0]) for point in points[: len(used)]):
            raise ModelError(f"{where}: unused points must come last")
        base = {
            "id": first_id + len(obscurers),
            "name": row["id"],
            "group": row.get("group", "structure"),
            "legs": ALL_LEGS,
        }
        if row["shape"] == "cylinder":
            if len(used) != 2 or not row["diameter"] > 0.0:
                raise ModelError(f"{where}: a cylinder needs two end points and a diameter")
            obscurers.append({
                **base,
                "shape": "cylinder",
                "start_m": used[0],
                "end_m": used[1],
                "diameter_m": row["diameter"],
            })
        elif row["shape"] == "convex_polyhedron":
            if not math.isnan(row["diameter"]):
                raise ModelError(f"{where}: a convex_polyhedron has no diameter")
            obscurers.append({
                **base,
                "shape": "polyhedron",
                "vertices_m": used,
                "planes": convex_hull(used),
            })
        else:
            raise ModelError(f"{where}: unsupported shape {row['shape']}")
    return obscurers


@dataclass(frozen=True)
class TelescopeRecords:
    """Parameter records of one telescope model and the files they name."""

    model: str
    version: str
    site: str | None
    records: dict[str, dict[str, Any]]
    files: dict[str, Path]
    propagation_group_index: float | None

    def read_file(self, name: str) -> str:
        """Text of the file named by parameter `name`."""
        if name not in self.files:
            raise ModelError(f"parameter {name} has no file in the simulation-models checkout")
        return self.files[name].read_text(encoding="utf-8")

    @property
    def provenance(self) -> dict[str, Any]:
        return {"model": self.model, "model_version": self.version, "site": self.site}


def _component(text: object) -> str:
    if not isinstance(text, str) or text in ("", ".", "..") or any(c in text for c in "/\\\0"):
        raise ModelError(f"invalid name in simulation-models: {text!r}")
    return text


def _load(path: Path) -> dict[str, Any]:
    try:
        content = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ModelError(f"cannot read {path}: {error}") from error
    if not isinstance(content, dict):
        raise ModelError(f"{path}: expected a JSON object")
    return content


def _parameter_path(root: Path, instrument: str, name: str, version: str) -> Path:
    return root / "model_parameters" / instrument / name / f"{name}-{version}.json"


def _production_versions(root: Path, version: str) -> list[str]:
    """The production and, for a patch production, the productions it patches
    (its model_version_history), oldest first."""
    versions = {version}
    info = root / "productions" / version / "info.yml"
    text = info.read_text(encoding="utf-8") if info.is_file() else ""
    if re.search(r"^model_update:\s*[\"']?patch_update", text, re.MULTILINE):
        history = re.search(
            r"^model_version_history:(.*?)(?=^\S|\Z)", text, re.MULTILINE | re.DOTALL
        )
        versions |= set(re.findall(r"\d+\.\d+\.\d+", history[1] if history else ""))
    return sorted(versions, key=lambda v: tuple(int(part) for part in v.split(".")))


def _production_table(
    root: Path, versions: list[str], instrument: str
) -> tuple[dict[str, str], str | None]:
    """Parameter versions and design model of `instrument`, merged over `versions`."""
    table: dict[str, str] = {}
    parent = None
    deprecated: list[str] = []
    found = False
    for version in versions:
        path = root / "productions" / version / f"{instrument}.json"
        if not path.is_file():
            continue
        manifest = _load(path)
        parameters = manifest.get("parameters", {}).get(instrument)
        if manifest.get("model_version") != version or not isinstance(parameters, dict):
            raise ModelError(f"invalid production table {instrument} {version}")
        found = True
        table |= parameters
        parent = manifest.get("design_model", {}).get(instrument, parent)
        deprecated = manifest.get("deprecated_parameters", deprecated)
    if not found:
        raise ModelError(f"no production table {instrument} in {versions[-1]}")
    return {k: v for k, v in table.items() if k not in deprecated}, parent


def read_telescope(root: Path, model: str, version: str) -> TelescopeRecords:
    """Records of `model` in production `version` (a full or a patch
    production), following design-model inheritance, plus the site's air
    group index at the observation level."""
    root = Path(root).resolve()
    if (
        not (root / "productions").is_dir()
        and (root / "simulation-models" / "productions").is_dir()
    ):
        root = root / "simulation-models"
    versions = _production_versions(root, _component(version))
    chosen: dict[str, tuple[str, str]] = {}

    def inherit(instrument: str, chain: tuple[str, ...] = ()) -> None:
        if _component(instrument) in chain:
            raise ModelError("cyclic design-model inheritance")
        table, parent = _production_table(root, versions, instrument)
        if parent is not None:
            inherit(parent, (*chain, instrument))
        for name, parameter_version in table.items():
            chosen[_component(name)] = (instrument, _component(parameter_version))

    inherit(model)
    records: dict[str, dict[str, Any]] = {}
    files: dict[str, Path] = {}
    sites = set()
    for name, (instrument, parameter_version) in sorted(chosen.items()):
        path = _parameter_path(root, instrument, name, parameter_version)
        record = _load(path)
        if record.get("parameter") != name or record.get("parameter_version") != parameter_version:
            raise ModelError(f"{path}: identity does not match the production table")
        records[name] = record
        if isinstance(record.get("site"), str):
            sites.add(record["site"])
        value = record.get("value")
        if record.get("file") and isinstance(value, str) and value.lower() != "none":
            filename = _component(value.partition("#rpol:")[0])
            for candidate in (
                path.parent / filename,
                root / "model_parameters" / "Files" / filename,
            ):
                if candidate.is_file():
                    files[name] = candidate
                    break
    if len(sites) > 1:
        raise ModelError(f"{model}: parameters disagree on the site")
    site = next(iter(sites), None)
    return TelescopeRecords(
        model, version, site, records, files, _group_index(root, versions, site)
    )


def _group_index(root: Path, versions: list[str], site: str | None) -> float | None:
    """Air group index at the observation level, from the site's atmosphere (None without a
    site)."""
    if site is None:
        return None
    instrument = f"OBS-{_component(site)}"
    table = _production_table(root, versions, instrument)[0]
    profile = _load(
        _parameter_path(root, instrument, "atmospheric_profile", table["atmospheric_profile"])
    )
    level = _load(
        _parameter_path(
            root, instrument, "corsika_observation_level", table["corsika_observation_level"]
        )
    )
    if level.get("unit") != "m":
        raise ModelError("corsika_observation_level must be in metres")
    path = (
        root
        / "model_parameters"
        / instrument
        / "atmospheric_profile"
        / _component(profile["value"])
    )
    return ambient_refractive_index(path.read_text(encoding="utf-8"), float(level["value"]))


def compile_telescope(
    root: Path,
    model: str,
    version: str,
    *,
    configuration_seed: int,
    zenith_deg: float | None = None,
    propagation_group_index: float | None = None,
    camera_window: str | None = None,
) -> dict[str, Any]:
    """Compile a telescope model of a simulation-models checkout into an optical model document.

    The propagation group index is the site's air index at the observation level, unless
    `propagation_group_index` is given. A telescope without a site needs it given.
    """
    telescope = read_telescope(Path(root), model, version)
    if propagation_group_index is None:
        if telescope.propagation_group_index is None:
            raise ModelError(f"{model} has no site in its parameters: give propagation_group_index")
        propagation_group_index = telescope.propagation_group_index
    return compile_model(
        telescope.records,
        telescope.read_file,
        configuration_seed=configuration_seed,
        zenith_deg=zenith_deg,
        propagation_group_index=propagation_group_index,
        provenance=telescope.provenance,
        camera_window=camera_window,
    )
