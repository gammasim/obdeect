"""Compile an optical model from resolved simulation-model bundles.

A bundle is ``model.json`` plus the ECSV assets it names (``ctao.simulation-model.resolved``,
read by ``obdeect.stream.model_bundle``). This module reads canonical parameter paths only.
Every quantity carries its unit; tables are read by column name and their declared units. The
compiler is the only code that knows how canonical quantities map to the optical model; the core
model does not depend on it.

Conventions of the canonical model:

- A segmented dish (``telescope.optics.primary.segmented``) is a single mirror; the aspheric
  primary of ``telescope.optics.primary.type`` ``aspheric`` is a dual mirror.
- ``telescope.optics.primary.segmented.facets`` lists one row per facet in source order. Facet
  ids are row numbers: the focal surface id is their count, and the canonical ``facet_id`` (the
  panel label) is not an id of the optical model.
- Ids of the focal surface and the obscurers follow those of the optical surfaces.
"""

from __future__ import annotations

import math
import random
import re
from collections.abc import Mapping
from pathlib import Path
from statistics import NormalDist
from typing import Any

from obdeect.ray_tracing.bounds import optics_top_z_m
from obdeect.ray_tracing.errors import ModelError
from obdeect.ray_tracing.hashing import model_hash
from obdeect.ray_tracing.importers.hull import convex_hull
from obdeect.ray_tracing.importers.tables import (
    STRUCTURE_FRAME,
    interpolate_linear,
    read_structure_rows,
)
from obdeect.ray_tracing.propagation import ambient_group_index
from obdeect.stream.model_bundle import BundleError, ModelBundle, Table, convert

MODEL_FORMAT = "obdeect.optical-model.v2"
SITES = ("OBS-North", "OBS-South")
ALL_LEGS = ["incoming", "after_primary", "after_secondary"]
REFERENCE_RADIUS_NAME = "reference_radius"
POLYNOMIAL_TERMS = 20
_PLAIN_NAME = re.compile(r"[A-Za-z0-9._-]+")

_HEXAGON_BY_ROTATION = {0.0: "hexagon_flat_y", 30.0: "hexagon_flat_x"}

PATH = {
    "optics_type": "telescope.optics.type",
    "primary_type": "telescope.optics.primary.type",
    "focal_surface": "telescope.optics.focal_surface",
    "dish": "telescope.optics.primary.segmented.dish",
    "facets": "telescope.optics.primary.segmented.facets",
    "facet_focal_length": "telescope.optics.primary.segmented.facet_focal_length",
    "alignment_distance": "telescope.optics.primary.segmented.alignment_distance",
    "focal_variation": "telescope.optics.primary.segmented.focal_length_variation",
    "orientation": "telescope.optics.primary.segmented.facet_orientation",
    "primary_reflectivity": "telescope.optics.primary.reflectivity",
    "primary_degradation": "telescope.optics.primary.degradation",
    "secondary_reflectivity": "telescope.optics.secondary.reflectivity",
    "secondary_degradation": "telescope.optics.secondary.degradation",
    "scattering": "telescope.optics.primary.surface_scattering",
    "primary_surface": "telescope.optics.primary.aspheric.surface",
    "dual_vertex_offset": "telescope.optics.primary.aspheric.vertex_offset",
    "primary_diameter": "telescope.optics.primary.aspheric.diameter",
    "primary_hole": "telescope.optics.primary.aspheric.hole_diameter",
    "secondary_surface": "telescope.optics.secondary.surface",
    "secondary_diameter": "telescope.optics.secondary.diameter",
    "secondary_hole": "telescope.optics.secondary.hole_diameter",
    "primary_segmentation": "telescope.optics.primary.segmentation",
    "secondary_segmentation": "telescope.optics.secondary.segmentation",
    "secondary_shadow": "telescope.optics.secondary.shadow",
    "secondary_baffle": "telescope.optics.secondary.baffle",
    "obscuration_type": "telescope.optics.obscuration.type",
    "transmission": "telescope.optics.obscuration.parametrised.transmission",
    "structure": "telescope.optics.obscuration.structure.geometry",
    "pose_offsets": "telescope.optics.pose_offsets",
    "body": "telescope.camera.body",
    "camera_transmission": "telescope.camera.entrance.transmission",
    "window_prefix": "telescope.camera.entrance.window.",
    "window_type": "telescope.camera.entrance.window.type",
    "window_geometry": "telescope.camera.entrance.window.traced.geometry",
    "window_refractive_index": "telescope.camera.entrance.window.traced.refractive_index",
    "window_transmittance": "telescope.camera.entrance.window.traced.internal_transmittance",
    "axes_offsets": "telescope.positioner.axes_offsets",
    "site_profile": "conditions.atmosphere.profile",
    "site_location": "array.location",
}


class Bundle(ModelBundle):
    """A bundle read by the compiler: records the SHA-256 of each table it uses, by path."""

    def __init__(self, directory: Path) -> None:
        super().__init__(directory)
        if not _PLAIN_NAME.fullmatch(self.instrument) or not _PLAIN_NAME.fullmatch(
            self.model_version
        ):
            raise ModelError(f"{self.directory}: instrument and model_version must be plain names")
        self.file_hashes: dict[str, str] = {}

    def table(self, reference: Any) -> Table:
        """The ECSV table of a parameter path; records its hash by path."""
        if not isinstance(reference, str):
            raise ModelError(f"{reference!r} is not a parameter path")
        table = super().table(reference)
        self.file_hashes[reference] = table.sha256
        return table


def compile_telescope_bundle(
    telescope_bundle_dir: Path,
    site_bundle_dir: Path | None = None,
    *,
    configuration_seed: int,
    zenith_deg: float | None = None,
    propagation_group_index: float | None = None,
) -> dict[str, Any]:
    """Compile a telescope bundle into an optical model document (``obdeect.optical-model.v2``).

    Parameters
    ----------
    telescope_bundle_dir
        Resolved bundle of the telescope (``telescope.*`` parameters).
    site_bundle_dir
        Resolved bundle of its site (``OBS-North`` or ``OBS-South``). It gives the air group
        index at the observation level, unless ``propagation_group_index`` is given.
    configuration_seed
        Seed of the one-time random mirror errors (focal lengths, placement and alignment).
    zenith_deg
        Telescope zenith angle for the zenith-dependent focus and alignment terms. ``None`` is
        allowed only when those terms are zero.
    propagation_group_index
        Group index of the air inside the telescope (>= 1); overrides the site's.
    The camera window is read from the bundle: a traced window (``window.type`` ``traced``)
    is part of the optical model; a filter window is not (the camera applies its transmission).
    """
    try:
        return _compile_telescope_bundle(
            telescope_bundle_dir,
            site_bundle_dir,
            configuration_seed=configuration_seed,
            zenith_deg=zenith_deg,
            propagation_group_index=propagation_group_index,
        )
    except BundleError as error:
        raise ModelError(str(error)) from error


def _compile_telescope_bundle(
    telescope_bundle_dir: Path,
    site_bundle_dir: Path | None = None,
    *,
    configuration_seed: int,
    zenith_deg: float | None = None,
    propagation_group_index: float | None = None,
) -> dict[str, Any]:
    """Compile a telescope bundle; shared-reader errors propagate (see compile_telescope_bundle)."""
    _check_seed(configuration_seed)
    telescope = Bundle(telescope_bundle_dir)
    site = None if site_bundle_dir is None else Bundle(site_bundle_dir)
    if site is not None and site.instrument not in SITES:
        raise ModelError(f"site bundle {site.instrument} is not one of {', '.join(SITES)}")
    if propagation_group_index is None:
        if site is None:
            raise ModelError(
                f"{telescope.instrument}: no site bundle; give propagation_group_index"
            )
        propagation_group_index = _site_group_index(site)
    if not propagation_group_index >= 1.0:
        raise ModelError("propagation group index must be >= 1")

    optics, overall, notes = _optics(telescope, configuration_seed, zenith_deg)
    structure = optics.pop("structure")
    next_id = 1 + max(_surface_ids(optics))
    obscurers = optics.pop("obscurers")
    structure_elements = (
        _structure(telescope, next_id + len(obscurers), overall) if structure else []
    )
    obscurers += structure_elements
    for index, obscurer in enumerate(obscurers[: len(obscurers) - len(structure_elements)]):
        obscurer["id"] = next_id + index
    optics["obscurers"] = obscurers

    optics["telescope_transmission"] = None
    if structure:
        notes.append(
            "telescope_transmission is not applied: the model's structure geometry shadows instead"
        )
    elif telescope.has(PATH["obscuration_type"]):
        optics["telescope_transmission"] = _transmission(
            telescope,
            dual=optics["secondary"] is not None,
            focal_length=_length(
                _field(telescope.value(PATH["focal_surface"]), "focal_length"), "focal_length"
            ),
            body_diameter=_body_diameter(telescope),
        )
    camera = _camera_transmission(telescope)
    if camera is not None:
        optics["camera_transmission"] = camera
        notes.append("camera_transmission is applied by the trace (efficiency status applied)")
    optics["propagation_group_index"] = float(propagation_group_index)
    axes_offset = _axes_offset_m(telescope, zenith_deg)
    if any(axes_offset):
        optics["axes_offset_m"] = axes_offset

    model: dict[str, Any] = {
        "format": MODEL_FORMAT,
        "sampling": _sampling(overall, optics),
        "provenance": {
            "instrument": telescope.instrument,
            "model_version": telescope.model_version,
            "design": telescope.design,
            "site": None if site is None else site.instrument,
            "configuration_seed": configuration_seed,
            "zenith_deg": zenith_deg,
            "structure": bool(structure),
            "parameters": telescope.provenance(),
            "files_sha256": dict(sorted(telescope.file_hashes.items())),
            "site_parameters": {} if site is None else site.provenance(),
            "site_files_sha256": {} if site is None else dict(sorted(site.file_hashes.items())),
        },
        "notes": notes,
        "optics": optics,
    }
    model["sha256"] = model_hash(model)
    return model


def _check_seed(seed: object) -> None:
    if isinstance(seed, bool) or not isinstance(seed, int):
        raise ModelError("configuration seed must be an integer")
    if not 0 <= seed < 2**64:
        raise ModelError("configuration seed must fit in 64 bits")


def _site_group_index(site: Bundle) -> float:
    """Air group index at the observation level, from the site's atmospheric profile."""
    profile = site.table(PATH["site_profile"])
    level = _length(
        _field(site.value(PATH["site_location"]), "observation_level"), "observation_level"
    )
    return ambient_group_index(
        profile.values("altitude", "km"),
        profile.values("refractive_index"),
        level,
    )


def _optics(b: Bundle, seed: int, zenith: float | None) -> tuple[dict[str, Any], float, list[str]]:
    """Optical surfaces, focal surface and camera body; returns the optics, the dish offset
    (telescope frame origin) and the notes. The structure is returned under ``structure``."""
    _check_pose(b)
    notes: list[str] = []
    kind = _selected(b, PATH["optics_type"], ("single_mirror", "dual_mirror"))
    traced = _window_kind(b) == "traced"
    structure = False
    if kind == "single_mirror":
        _selected(b, PATH["primary_type"], ("segmented",))
        optics, overall = _segmented(b, seed, zenith, traced)
    else:
        _selected(b, PATH["primary_type"], ("aspheric",))
        optics, overall = _dual(b, zenith, traced)
    if b.has(PATH["obscuration_type"]):
        structure = (
            _selected(b, PATH["obscuration_type"], ("parametrised", "structure")) == "structure"
        )
    optics["structure"] = structure
    return optics, overall, notes


def _window_kind(b: Bundle) -> str | None:
    """The camera window of the telescope: "traced", "filter" (not traced) or None (no window).

    The window is described once: ``window.type`` selects its branch, and the branch that is not
    selected must be absent (the camera applies a filter transmission, the tracer a traced window).
    """
    if not b.paths(PATH["window_prefix"]):
        return None
    selected = _selected(b, PATH["window_type"], ("filter", "traced"))
    other = "filter" if selected == "traced" else "traced"
    leftover = b.paths(f"{PATH['window_prefix']}{other}.")
    if leftover:
        raise ModelError(
            f"{PATH['window_type']} selects {selected!r}; {', '.join(leftover)} must not be given"
        )
    return selected


def _selected(b: Bundle, path: str, choices: tuple[str, ...]) -> str:
    value = b.value(path)
    selected = value.get("selected") if isinstance(value, dict) else None
    if selected not in choices:
        raise ModelError(f"{path}: selected {selected!r} is not one of {', '.join(choices)}")
    return selected


def _check_pose(b: Bundle) -> None:
    """Rigid-body offsets are not applied yet: the canonical pivot is the element vertex, the
    optical model pivots mirrors about the telescope origin. Non-zero offsets are rejected."""
    if not b.has(PATH["pose_offsets"]):
        return
    pose = b.value(PATH["pose_offsets"])
    if (
        pose.get("frame") != "telescope"
        or pose.get("pivot") != "element_vertex"
        or pose.get("rotation_convention") != "active_xyz"
    ):
        raise ModelError("pose_offsets: unsupported frame, pivot or rotation convention")
    for element, offsets in pose.get("elements", {}).items():
        for quantity in ("translation", "rotation"):
            for axis, entry in offsets.get(quantity, {}).items():
                if _number(entry.get("value"), f"pose {element} {quantity} {axis}") != 0.0:
                    raise ModelError(
                        f"pose_offsets: non-zero {element} {quantity} is not supported: the "
                        "canonical pivot is the element vertex, the optical model pivots about "
                        "the telescope origin"
                    )


# --- Single mirror: segmented dish ---


def _segmented(
    b: Bundle, seed: int, zenith: float | None, traced: bool
) -> tuple[dict[str, Any], float]:
    focal = b.value(PATH["focal_surface"])
    focal_length = _length(_field(focal, "focal_length"), "focal_length")
    dish = b.value(PATH["dish"])
    if dish.get("frame") != "telescope":
        raise ModelError("segmented dish: frame must be telescope")
    shape = dish.get("shape")
    if shape not in ("parabolic", "spherical"):
        raise ModelError(f"segmented dish: unsupported shape {shape!r}")
    dish_length = _length(_field(dish, "shape_length"), "shape_length")
    overall = _length(_field(dish, "vertex_offset"), "vertex_offset", signed=True)
    fallback = _length(b.value(PATH["facet_focal_length"]), "facet_focal_length", allow_zero=True)
    facets = _read_facets(b.table(PATH["facets"]), PATH["facets"])
    for facet in facets:
        facet["focal_length_m"] = abs(facet["catalogue_focal_length_m"]) or fallback
    _panel_prescription(facets, b, seed, focal_length, dish_length, shape == "parabolic")
    _nominal_placement(facets, focal_length, overall)
    _panel_alignment(facets, b, seed, zenith)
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
        # Dish vertex on the optical axis (the facet sphere vertex is at 0).
        "vertex_z_m": -overall + 0.0,  # + 0.0 avoids -0.0 in the output
    }
    _reflectivity(b, primary, PATH["primary_reflectivity"], PATH["primary_degradation"])
    _scatter(b, primary, surface_slopes=False)
    focal_plane_z = focal_length + _focus_offset(focal, zenith) - overall
    obscurers = _camera_body(b, focal_length - overall, after_primary=False)
    optics = {
        "primary": primary,
        "secondary": None,
        "secondary_blocks_incoming": False,
        "focal_surface": {"id": len(facets), "plane_z_m": focal_plane_z},
        "obscurers": obscurers,
    }
    if traced:
        optics["camera_window"] = _traced_window(
            b,
            surface_id=len(facets) + 1,
            focal_plane_z_m=focal_plane_z,
            nearest_mirror_z_m=max(f["centre_m"][2] for f in facets),
            axis_direction=1,
        )
    return optics, overall


def _panel_prescription(
    facets: list[dict[str, Any]],
    b: Bundle,
    seed: int,
    focal: float,
    dish: float,
    parabolic: bool,
) -> None:
    """Focal lengths and distances to the focus, with random errors.

    Canonical records carry no grading, focal-length scale or optical-error terms, so those
    terms are zero.
    """
    radii = [math.hypot(*f["centre_m"][:2]) for f in facets]
    distance_sigma = _length(
        b.value(PATH["alignment_distance"]), "alignment_distance", allow_zero=True
    )
    variation = b.value(PATH["focal_variation"])
    sigma = _length(_field(variation, "gaussian_sigma"), "gaussian_sigma", allow_zero=True)
    limit = _length(_field(variation, "top_hat_width"), "top_hat_width", allow_zero=True)
    for facet, radius in zip(facets, radii, strict=True):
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
        distance = nominal_distance
        rng = random.Random(f"obdeect-panel-distance-v1:{seed}:{facet['id']}")
        if z_file <= 0 and distance_sigma:
            distance += _gauss(rng) * distance_sigma
        if not distance > radius:
            raise ModelError("a mirror's distance to the focus must exceed its radial offset")
        facet["distance_m"] = distance
        catalogue = facet["catalogue_focal_length_m"]
        if catalogue > 0:
            facet["focal_length_m"] = catalogue
            continue
        nominal = facet["focal_length_m"] or nominal_distance
        rng = random.Random(f"obdeect-panel-focal-v1:{seed}:{facet['id']}")
        # A limit above 100 sigma is a uniform width (the Gaussian is then not sampled).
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
        facet["focal_length_m"] = nominal + error
        if not facet["focal_length_m"] > 0:
            raise ModelError("a mirror's focal length must be positive")


def _gauss(rng: random.Random) -> float:
    """Standard normal deviate from uniforms only (stable across Python versions)."""
    return math.sqrt(-2.0 * math.log(1.0 - rng.random())) * math.cos(2.0 * math.pi * rng.random())


def _nominal_placement(facets: list[dict[str, Any]], focal: float, overall: float) -> None:
    """Place mirror centres on the dish (the canonical model has no mirror-list opt terms)."""
    for facet in facets:
        x, y, z_file = facet["centre_m"]
        radius = math.hypot(x, y)
        distance = facet["distance_m"]
        z = z_file if z_file > 0 else focal - math.sqrt(distance * distance - radius * radius)
        facet["centre_m"] = [x, y, z - overall]
        facet["inclination"] = 0.5 * math.asin(radius / distance)


def _panel_alignment(
    facets: list[dict[str, Any]], b: Bundle, seed: int, zenith: float | None
) -> None:
    """Apply random mirror tilts and compute the mirror frame.

    The cosine and sine scales of each axis are angles in degrees.
    """
    widths = []
    orientation = b.value(PATH["orientation"]) if b.has(PATH["orientation"]) else {}
    for axis in ("horizontal", "vertical"):
        if axis not in orientation:
            widths.append(0.0)
            continue
        entry = orientation[axis]
        rms = math.radians(_angle(_field(entry, "sigma"), "sigma"))
        reference = math.radians(_angle(_field(entry, "reference_zenith_angle"), "reference"))
        cosine = math.radians(_angle(_field(entry, "cosine_scale"), "cosine_scale"))
        sine = math.radians(_angle(_field(entry, "sine_scale"), "sine_scale"))
        theta = math.radians(zenith) if zenith is not None else reference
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


def _focus_offset(focal: Mapping[str, Any], zenith: float | None) -> float:
    """Camera focus offset; zenith terms apply only when both are non-zero.

    The cosine and sine scales are lengths, in the unit of the axial offset.
    """
    if "focus_offset" not in focal:
        return 0.0
    focus = focal["focus_offset"]
    base = _length(_field(focus, "axial_offset"), "axial_offset", signed=True)
    cosine = _length(_field(focus, "cosine_scale"), "cosine_scale", allow_zero=True, signed=True)
    sine = _length(_field(focus, "sine_scale"), "sine_scale", allow_zero=True, signed=True)
    if not cosine and not sine:
        return base
    if not (cosine and sine):
        raise ModelError("focus_offset: a zenith-dependent term needs both components (or none)")
    if zenith is None:
        raise ModelError("a zenith-dependent focus offset needs the telescope zenith angle")
    theta = math.radians(zenith)
    reference = math.radians(
        _angle(_field(focus, "reference_zenith_angle"), "reference_zenith_angle")
    )
    return base + (
        cosine * (math.cos(theta) - math.cos(reference))
        + sine * (math.sin(theta) - math.sin(reference))
    )


def _camera_body(b: Bundle, front_z: float, *, after_primary: bool) -> list[dict[str, Any]]:
    """Construct camera body obscurers.

    Single-mirror telescopes test the projection of the incoming ray onto the
    camera front plane and, with a camera depth, onto its back plane. Dual-mirror
    telescopes test the rays between the mirrors against the camera back plane
    and an open circular side wall.
    """
    if not b.has(PATH["body"]):
        return []
    body = b.value(PATH["body"])
    diameter = _length(body["diameter"], "camera body diameter", allow_zero=True)
    if diameter == 0:
        return []
    shape = _aperture_of(body["shape"], "camera body shape")
    depth = _length(body["depth"], "camera depth", allow_zero=True)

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


def _body_diameter(b: Bundle) -> float:
    if not b.has(PATH["body"]):
        return 0.0
    return _length(b.value(PATH["body"])["diameter"], "camera body diameter", allow_zero=True)


def _reflectivity(b: Bundle, mirror: dict[str, Any], table: str, degradation: str) -> None:
    """Reflectivity resampled on a 1 nm grid, times the degradation factor."""
    if not b.has(table):
        return
    mirror["reflectivity"] = response_grid(
        _response(b.table(table), table, "reflectivity"), _degradation(b, degradation)
    )


def response_grid(
    table: dict[str, Any],
    factor: float = 1.0,
    *,
    value_range: tuple[float, float] = (0.0, 1.0),
) -> dict[str, Any]:
    """Resample a response table onto a 1 nm wavelength grid, within ``value_range``.

    Tables are linear in wavelength and bilinear in incidence angle (1-D tables clamp at their
    ends, as the tracer requires). A 1-D table with a single row is constant at all wavelengths.
    """
    x, y, values = table["x"], table["y"], table["values"]
    start, stop = math.floor(x[0]), math.ceil(x[-1])
    # A one-row table is a constant; two grid nodes keep the grid valid for the tracer.
    stop = max(stop, start + 1)
    grid = [float(w) for w in range(start, stop + 1)]
    if not y and len(x) == 1:
        rows = [[factor * values[0]] for _ in grid]
    elif not y:
        rows = [[factor * interpolate_linear(x, values, w)] for w in grid]
    else:
        ny = len(y)
        columns = [[values[i * ny + j] for i in range(len(x))] for j in range(ny)]
        rows = [[factor * interpolate_linear(x, column, w) for column in columns] for w in grid]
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


def _scatter(b: Bundle, mirror: dict[str, Any], *, surface_slopes: bool) -> None:
    if not b.has(PATH["scattering"]):
        return
    value = b.value(PATH["scattering"])
    if value.get("type") != "two_component_gaussian":
        raise ModelError("surface_scattering: only two_component_gaussian is supported")
    first = _angle(_field(value, "sigma_1"), "sigma_1")
    fraction = _scalar(_field(value, "fraction_2"), "fraction_2")
    second = _angle(_field(value, "sigma_2"), "sigma_2")
    if not (0 <= first < 90 and 0 <= second < 90 and 0 <= fraction < 1):
        raise ModelError("invalid surface_scattering")
    mirror["scatter"] = {
        "sigma1_rad": math.radians(first),
        "fraction2": fraction,
        "sigma2_rad": math.radians(second),
        "method": "surface_slopes" if surface_slopes else "outgoing_angles",
    }


def _degradation(b: Bundle, path: str) -> float:
    """Degradation factor of a mirror (1 when absent); spatial maps are not supported yet."""
    if not b.has(path):
        return 1.0
    group = b.value(path)
    if group.get("map", {}).get("value") is not None:
        raise ModelError(f"{path}: spatial degradation maps are not read from bundles yet")
    factor = _scalar(group["factor"], "degradation factor") if "factor" in group else 1.0
    if not 0 <= factor <= 1:
        raise ModelError(f"{path}: the degradation factor must be a fraction")
    return factor


def _transmission(
    b: Bundle, *, dual: bool, focal_length: float, body_diameter: float
) -> dict[str, float]:
    """Parametrised telescope transmission (constant, or angular with an optional scale).

    Without an angular scale the scale is the camera half-angle.
    stores it; the constant function has no angular term.
    """
    t = b.value(PATH["transmission"])
    function = t.get("function")
    if "reference_radius" in t or function not in ("constant", "angular"):
        raise ModelError(f"telescope transmission function {function!r} is not supported")
    t0 = _scalar(_field(t, "on_axis"), "on_axis")
    if not 0 <= t0 <= 1:
        raise ModelError("invalid telescope transmission: on_axis must be in [0, 1]")
    amplitude, power, outer, scale_deg = 0.0, 0.0, 0.0, 0.0
    if function == "angular":
        amplitude = _scalar(_field(t, "amplitude"), "amplitude")
        power = _scalar(_field(t, "power"), "power")
        outer = _scalar(_field(t, "outer_power"), "outer_power")
        if "angular_scale" in t:
            scale_deg = _angle(t["angular_scale"], "angular_scale")
    if amplitude < 0:
        raise ModelError("invalid telescope transmission: amplitude must be non-negative")
    if amplitude and not power > 0:
        raise ModelError("an angular telescope transmission needs a positive power")
    # The dual-mirror tracer has no outer power: 0 (default) or 1 are the only values it can use.
    if dual and outer not in (0.0, 1.0):
        raise ModelError("telescope transmission outer power is not supported for dual mirrors")
    if not scale_deg:
        scale_rad = 0.5 * body_diameter / focal_length
    else:
        scale_rad = math.radians(scale_deg)
    if amplitude and not scale_rad > 0:
        raise ModelError("an angular telescope transmission needs a positive scale")
    return {
        "on_axis": t0,
        "amplitude": amplitude,
        "angular_scale_rad": scale_rad or 1.0,
        "power": power or 2.0,
        # The dual-mirror tracer has no outer power term: its outer power is 1.
        "outer_power": 1.0 if dual else (outer or 1.0),
    }


def _camera_transmission(b: Bundle) -> float | None:
    """Constant camera transmission applied by the trace, or None when absent or 1."""
    if not b.has(PATH["camera_transmission"]):
        return None
    value = _scalar(b.value(PATH["camera_transmission"]), "camera transmission")
    if not 0 < value <= 1:
        raise ModelError(f"camera transmission {value:g} is outside (0, 1]")
    return None if value == 1 else value


def _axes_offset_m(b: Bundle, zenith: float | None) -> list[float]:
    """Offset of the optical origin from the telescope sphere centre, telescope frame [m].

    The azimuth-to-elevation offset is along the horizontal axis; the elevation-to-optical
    offset is transverse. The first component transforms to
    (along*cos(theta), 0, along*sin(theta)); the second is subtracted along telescope-frame x.
    """
    if not b.has(PATH["axes_offsets"]):
        return [0.0, 0.0, 0.0]
    axes = b.value(PATH["axes_offsets"])
    along = _length(
        _field(axes, "azimuth_to_elevation"), "azimuth_to_elevation", allow_zero=True, signed=True
    )
    transverse = _length(
        _field(axes, "elevation_to_optical"), "elevation_to_optical", allow_zero=True, signed=True
    )
    if along == 0.0 and transverse == 0.0:
        return [0.0, 0.0, 0.0]
    if zenith is None:
        raise ModelError("axes_offsets needs the telescope zenith angle")
    theta = math.radians(zenith)
    return [along * math.cos(theta) - transverse, 0.0, along * math.sin(theta)]


# --- Dual-mirror telescopes ---


def _dual(b: Bundle, zenith: float | None, traced: bool) -> tuple[dict[str, Any], float]:
    # Overall optics offset, common to every
    # mirror class; for dual mirrors it is the vertex offset of the aspheric primary.
    overall = _length(b.value(PATH["dual_vertex_offset"]), "aspheric vertex_offset", signed=True)
    primary_surface = _asphere(
        b, PATH["primary_surface"], PATH["primary_diameter"], PATH["primary_hole"]
    )
    secondary_surface = _asphere(
        b, PATH["secondary_surface"], PATH["secondary_diameter"], PATH["secondary_hole"]
    )
    focal = b.value(PATH["focal_surface"])
    focal_surface = _polynomial(_field(focal, "shape"), "focal_surface shape")
    # Rotate the secondary frame by pi about y; its sag changes sign.
    coefficients = secondary_surface["coefficients_m"]
    if coefficients[0] < primary_surface["coefficients_m"][0]:
        coefficients[0] = -coefficients[0]
    coefficients[1:] = [-c for c in coefficients[1:]]
    for surface in (primary_surface, secondary_surface, focal_surface):
        surface["coefficients_m"][0] -= overall
    camera_front = focal_surface["coefficients_m"][0]
    focal_surface["coefficients_m"][0] -= _focus_offset(focal, zenith)
    focal_surface["outer_radius_m"] = secondary_surface["outer_radius_m"]

    primary = {"asphere_id": 0, "asphere": _vertex_form(primary_surface), "segments": []}
    secondary = {"asphere_id": 1, "asphere": _vertex_form(secondary_surface), "segments": []}
    next_id = 3
    for mirror, path, transform in (
        (primary, PATH["primary_segmentation"], False),
        (secondary, PATH["secondary_segmentation"], True),
    ):
        if not b.has(path):
            continue
        groups = _field(b.value(path), "value", path)
        if groups is None:
            continue
        segments = _ring_segments(groups, path)
        if transform:
            segments = _secondary_segment_frame(segments)
        for segment in segments:
            segment["id"] = next_id
            next_id += 1
        mirror["segments"] = segments
    _reflectivity(b, primary, PATH["primary_reflectivity"], PATH["primary_degradation"])
    secondary_table = (
        PATH["secondary_reflectivity"]
        if b.has(PATH["secondary_reflectivity"])
        else PATH["primary_reflectivity"]
    )
    _reflectivity(b, secondary, secondary_table, PATH["secondary_degradation"])
    _scatter(b, primary, surface_slopes=True)
    _scatter(b, secondary, surface_slopes=True)

    obscurers = _camera_body(b, camera_front, after_primary=True)
    blocks_incoming = True
    if b.has(PATH["secondary_shadow"]):
        shadow = b.value(PATH["secondary_shadow"])
        diameter = _length(
            _field(shadow, "diameter"), "shadow diameter", allow_zero=True, signed=True
        )
        offset = _length(_field(shadow, "offset"), "shadow offset", allow_zero=True, signed=True)
        if offset < 0:
            raise ModelError(
                "secondary shadow offset must not be negative (0 selects the automatic position)"
            )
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
    if b.has(PATH["secondary_baffle"]):
        baffle = _baffle(b.value(PATH["secondary_baffle"]), overall)
        if baffle:
            obscurers.append(baffle)
    optics = {
        "primary": primary,
        "secondary": secondary,
        "secondary_blocks_incoming": blocks_incoming,
        "focal_surface": {"id": 2, "asphere": _vertex_form(focal_surface)},
        "obscurers": obscurers,
    }
    if traced:
        optics["camera_window"] = _traced_window(
            b,
            surface_id=next_id,
            focal_plane_z_m=focal_surface["coefficients_m"][0],
            nearest_mirror_z_m=secondary_surface["coefficients_m"][0],
            axis_direction=-1,
        )
    return optics, overall


def _traced_window(
    b: Bundle,
    *,
    surface_id: int,
    focal_plane_z_m: float,
    nearest_mirror_z_m: float,
    axis_direction: int,
) -> dict[str, Any]:
    """Camera window traced in front of the focal plane (``camera_window`` of the optical model).

    The geometry is a flat plate or a sphere (convex towards the mirror; radius of curvature of
    its outer surface), of uniform thickness, with a clear aperture and an outer diameter; the
    flange lies ``flange_offset`` in front of the focal plane. The optional boolean
    ``opaque_rim`` states whether the rim between the aperture and the outer diameter blocks
    photons (absent: the tracer's opaque rim, or transparent with ``flat_rim``). The optional
    boolean ``flat_rim`` (sphere only) makes that rim a transparent flat ring, which excludes an
    opaque rim. The tables are read at normal incidence only; the
    refractive index may have a single row (a constant index), the internal transmittance needs
    at least two wavelengths. Lengths are metres in the canonical model.
    """
    name = PATH["window_geometry"]
    geometry = b.value(PATH["window_geometry"])
    shape = geometry.get("shape") if isinstance(geometry, dict) else None
    if shape not in ("flat", "sphere"):
        raise ModelError(f"{name}: shape {shape!r} is not 'flat' or 'sphere'")
    required = {"shape", "thickness", "aperture_diameter", "outer_diameter", "flange_offset"}
    allowed = required | ({"radius_of_curvature"} if shape == "sphere" else set())
    if set(geometry) - {"opaque_rim", "flat_rim"} != allowed:
        raise ModelError(
            f"{name}: a {shape} window needs exactly {', '.join(sorted(allowed))}"
            " (and optionally opaque_rim, flat_rim)"
        )
    thickness_m = _length(geometry["thickness"], f"{name} thickness")
    aperture_radius_m = 0.5 * _length(geometry["aperture_diameter"], f"{name} aperture_diameter")
    outer_radius_m = 0.5 * _length(geometry["outer_diameter"], f"{name} outer_diameter")
    flange_offset_m = _length(geometry["flange_offset"], f"{name} flange_offset", allow_zero=True)
    if aperture_radius_m > outer_radius_m:
        raise ModelError(f"{name}: aperture diameter exceeds outer diameter")
    window: dict[str, Any] = {
        "id": surface_id,
        "shape": shape,
        "axis_direction": "positive_z" if axis_direction > 0 else "negative_z",
        "thickness_m": thickness_m,
        "aperture_radius_m": aperture_radius_m,
        "outer_radius_m": outer_radius_m,
    }
    if "opaque_rim" in geometry:
        if not isinstance(geometry["opaque_rim"], bool):
            raise ModelError(f"{name}: opaque_rim must be a boolean")
        window["opaque_rim"] = geometry["opaque_rim"]
    flat_rim = geometry.get("flat_rim", False)
    if not isinstance(flat_rim, bool):
        raise ModelError(f"{name}: flat_rim must be a boolean")
    if flat_rim:
        if shape != "sphere":
            raise ModelError(f"{name}: flat_rim requires shape 'sphere'")
        # A flat rim is a transparent plate: the rim is not opaque unless stated (an error).
        if window.get("opaque_rim"):
            raise ModelError(f"{name}: flat_rim excludes opaque_rim")
        window["opaque_rim"] = False
        window["flat_rim"] = True
    sag_m = 0.0
    inner_sag_m = 0.0
    if shape == "sphere":
        radius_m = _length(geometry["radius_of_curvature"], f"{name} radius_of_curvature")
        # The sphere reaches out to the aperture for a flat rim (the ring beyond is a plane),
        # otherwise out to the outer radius. That edge also sets the flange plane.
        edge_radius_m = aperture_radius_m if flat_rim else outer_radius_m
        if edge_radius_m > radius_m:
            raise ModelError(f"{name}: outer diameter exceeds the radius of curvature")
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
    if flange_offset_m + sag_m <= thickness_m + inner_sag_m:
        raise ModelError(f"{name}: window would cross the focal surface")
    window["outer_apex_z_m"] = focal_plane_z_m - axis_direction * (flange_offset_m + sag_m)
    # Refractive index: 1-D, values in (1, 3] (the tracer requires n >= 1); transmittance in [0, 1].
    refractive = _wavelength_table(
        b, PATH["window_refractive_index"], "refractive_index", (1.0, 3.0), allow_constant=True
    )
    transmittance = _wavelength_table(b, PATH["window_transmittance"], "transmittance", (0.0, 1.0))
    window["refractive_index"] = response_grid(refractive, value_range=(1.0, 3.0))
    window["internal_transmittance"] = response_grid(transmittance)
    return window


def _wavelength_table(
    b: Bundle,
    path: str,
    column: str,
    value_range: tuple[float, float],
    *,
    allow_constant: bool = False,
) -> dict[str, Any]:
    """A response table versus wavelength only (an incidence-angle column is rejected).

    With ``allow_constant`` a single row is accepted: a constant value at all wavelengths."""
    table = _response(b.table(path), path, column, value_range, allow_constant=allow_constant)
    if table["y"]:
        raise ModelError(f"{path} must not vary with incidence angle")
    return table


def _polynomial(shape: Mapping[str, Any], name: str) -> dict[str, Any]:
    """Normalised even polynomial z = R sum_i p_i (r / R)^(2 i), as surface coefficients in
    metres: a_i = p_i R."""
    if shape.get("type") != "normalised_even_polynomial":
        raise ModelError(f"{name}: unsupported surface type {shape.get('type')!r}")
    coefficients = _field(shape, "coefficients")
    radius = _length(_field(shape, REFERENCE_RADIUS_NAME), f"{name} reference radius")
    values = [
        _scalar(_field(coefficients, f"p{i}"), f"{name} p{i}") for i in range(POLYNOMIAL_TERMS)
    ]
    return {
        "coefficients_m": [v * radius for v in values],
        "radial_scale_m": radius,
        "inner_radius_m": 0.0,
        "outer_radius_m": 1.0,
    }


def _asphere(b: Bundle, surface_path: str, diameter_path: str, hole_path: str) -> dict[str, Any]:
    """Even polynomial surface of a mirror, with its aperture (outer radius, hole radius)."""
    surface = _polynomial(b.value(surface_path), surface_path)
    surface["outer_radius_m"] = 0.5 * _length(b.value(diameter_path), diameter_path)
    surface["inner_radius_m"] = 0.5 * _length(b.value(hole_path), hole_path, allow_zero=True)
    if surface["inner_radius_m"] >= surface["outer_radius_m"]:
        raise ModelError(f"{surface_path} hole must be smaller than the mirror")
    return surface


def _baffle(record: Mapping[str, Any], overall: float) -> dict[str, Any] | None:
    """Secondary baffle: an open cone wall between two planes, measured from the dish offset."""
    if not record.get("enabled", True):
        return None
    z1 = _length(_field(record, "start"), "baffle start", signed=True) - overall
    z2 = _length(_field(record, "end"), "baffle end", signed=True) - overall
    r1 = _length(_field(record, "start_radius"), "baffle start radius", allow_zero=True)
    r2 = _length(_field(record, "end_radius"), "baffle end radius", allow_zero=True) or r1
    thickness = _length(_field(record, "wall_thickness"), "baffle wall thickness", allow_zero=True)
    if r1 <= 0 or z1 == z2:
        raise ModelError("invalid secondary baffle")
    return {
        "name": "secondary-baffle",
        "group": "secondary",
        "legs": ["incoming", "after_primary"],
        "shape": "frustum",
        "start_m": [0.0, 0.0, z1],
        "end_m": [0.0, 0.0, z2],
        "start_radius_m": r1,
        "end_radius_m": r2,
        "thickness_m": thickness,
        "solid": False,
    }


def _ring_segments(groups: Any, name: str) -> list[dict[str, Any]]:
    """Annular-sector segments of ring groups (count, r_min, r_max, dphi, phi0, gap)."""
    if not isinstance(groups, list) or not groups:
        raise ModelError(f"{name} must list ring groups")
    segments: list[dict[str, Any]] = []
    for group in groups:
        count = group.get("count")
        if isinstance(count, bool) or not isinstance(count, int) or count < 1:
            raise ModelError(f"{name}: a group needs a positive integer count")
        if group.get("kind") == "hex":
            segments.extend(_hex_segment(group, len(segments), name))
            continue
        if group.get("kind") != "ring":
            raise ModelError(f"{name}: segment kind {group.get('kind')!r} is not supported")
        inner = _length(_field(group, "r_min"), "r_min", allow_zero=True)
        outer = _length(_field(group, "r_max"), "r_max")
        span = _angle(_field(group, "dphi"), "dphi")
        start = _angle(_field(group, "phi0"), "phi0")
        gap = _length(_field(group, "gap"), "gap", allow_zero=True)
        if outer <= inner or span <= 0 or count * span > 360 + 1e-9:
            raise ModelError(f"{name}: invalid ring segments")
        first = len(segments)
        segments.extend(
            {
                "id": first + i,
                "shape": "annular_sector",
                "inner_radius_m": inner,
                "outer_radius_m": outer,
                "start_deg": start + i * span,
                "span_deg": span,
                "gap_m": gap,
                "gap_at_start": False,
            }
            for i in range(count)
        )
    return segments


def _hex_segment(group: Mapping[str, Any], first_id: int, name: str) -> list[dict[str, Any]]:
    """One hexagonal segment: centre (x, y), diameter and rotation (degrees)."""
    if group.get("count") != 1:
        raise ModelError(f"{name}: a hex segment group has count 1")
    x = _length(_field(group, "x"), "hex x", signed=True)
    y = _length(_field(group, "y"), "hex y", signed=True)
    diameter = _length(_field(group, "diameter"), "hex diameter")
    rotation = _angle(_field(group, "rotation"), "hex rotation")
    return [
        {
            "id": first_id,
            "shape": "hexagon",
            "centre_xy_m": [x, y],
            "diameter_m": diameter,
            "rotation_deg": rotation,
        }
    ]


def _secondary_segment_frame(segments: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Rotate the secondary mirror frame by pi about y."""
    result = []
    for segment in segments:
        if segment["shape"] == "hexagon":
            x, y = segment["centre_xy_m"]
            result.append({
                **segment,
                "centre_xy_m": [-x, y],
                "rotation_deg": 180 - segment["rotation_deg"],
            })
            continue
        start = 180 - segment["start_deg"] - segment["span_deg"]
        result.append({**segment, "start_deg": start, "gap_at_start": True})
    return result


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


# --- Telescope structure: masts, quadrupods, dish frame ---


def _structure(b: Bundle, first_id: int, overall: float) -> list[dict[str, Any]]:
    """Opaque structure in the dish frame (z = 0 at the dish vertex).

    One row per element, by its ``shape``: ``cylinder`` (axis end points 1 and
    2, ``diameter``) or ``convex_polyhedron`` (the convex hull of its corner
    points 1, 2, ...). Columns a row does not use are nan.
    """
    name = PATH["structure"]
    table = read_structure_rows(b.table(name), name)
    if table["frame"] != STRUCTURE_FRAME:
        raise ModelError(f"{name}: unsupported coordinate_frame {table['frame']}")
    if not {"id", "shape", "diameter", "x1", "x2"} <= set(table["columns"]):
        raise ModelError(f"{name} needs the columns id, shape, diameter and x1, y1, z1, ...")
    corners = sum(1 for column in table["columns"] if column[0] == "x" and column[1:].isdigit())
    missing = [
        f"{a}{i}" for i in range(1, corners + 1) for a in "xyz" if f"{a}{i}" not in table["columns"]
    ]
    if missing:
        raise ModelError(f"{name} lacks the columns {', '.join(missing)}")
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


def _sampling(overall: float, optics: dict[str, Any]) -> dict[str, float]:
    """Sample a disk of 1.2 times the dish radius, perpendicular to the optical axis at the dish
    reference height. Star photons start 1 m above the highest point of the optics.

    The height is the larger of two bounds: the highest vertex, facet centre, focal plane and
    obscurer point, and `bounds.optics_top_z_m`, which includes both.
    """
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


# --- Canonical records: scalars, quantities and aperture shapes ---


def _number(value: object, name: str) -> float:
    """Return a finite number or raise."""
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ModelError(f"{name} must be a finite number")
    return float(value)


def _scalar(quantity: object, name: str) -> float:
    """A dimensionless value: a mapping with ``value`` (no unit) or a bare number."""
    if isinstance(quantity, dict):
        if set(quantity) != {"value"}:
            raise ModelError(f"{name} must be dimensionless")
        quantity = quantity["value"]
    return _number(quantity, name)


def _field(group: object, key: str, name: str | None = None) -> Any:
    if not isinstance(group, dict) or key not in group:
        raise ModelError(f"{name or key} is missing")
    return group[key]


def _length(
    quantity: object, name: str, *, allow_zero: bool = False, signed: bool = False
) -> float:
    """A length in metres from a canonical quantity ``{"value", "unit"}``."""
    if not isinstance(quantity, dict) or set(quantity) != {"value", "unit"}:
        raise ModelError(f"{name} must be a quantity with value and unit")
    metres = _quantity(quantity, name, "m")
    if not signed and (metres < 0.0 or (metres == 0.0 and not allow_zero)):
        raise ModelError(f"{name} must be {'non-negative' if allow_zero else 'positive'}")
    return metres


def _angle(quantity: object, name: str) -> float:
    """An angle in degrees from a canonical quantity ``{"value", "unit"}``."""
    if not isinstance(quantity, dict) or set(quantity) != {"value", "unit"}:
        raise ModelError(f"{name} must be an angle with value and unit")
    return _quantity(quantity, name, "deg")


def _quantity(quantity: dict[str, Any], name: str, target: str) -> float:
    """The value of a quantity converted to ``target`` (units of the shared reader)."""
    try:
        return convert(_number(quantity["value"], name), quantity["unit"], target)
    except BundleError as error:
        raise ModelError(f"{name}: {error}") from error


def _aperture_of(shape: object, name: str) -> str:
    """Aperture name of a canonical shape ``{"type", "rotation"}`` (rotation: degrees)."""
    if not isinstance(shape, dict):
        raise ModelError(f"{name} must be a mapping")
    rotation = _angle(shape["rotation"], f"{name} rotation") if "rotation" in shape else 0.0
    return _aperture(shape.get("type"), rotation, name)


def _aperture(kind: object, rotation: float, name: str) -> str:
    """Aperture of a mirror or camera body: circle, square, or a hexagon with two vertices on
    the x axis at rotation 0 (flat_y) or rotated by 30 degrees (flat_x)."""
    if kind in ("circle", "square"):
        if rotation != 0.0:
            raise ModelError(f"{name}: a {kind} has no rotation")
        return str(kind)
    if kind == "hexagon":
        if rotation not in _HEXAGON_BY_ROTATION:
            raise ModelError(f"{name}: hexagon rotation {rotation:g} is not 0 or 30 degrees")
        return _HEXAGON_BY_ROTATION[rotation]
    raise ModelError(f"{name}: unsupported shape {kind!r}")


# Geometry codes of the mirror list (sim_telarray shape code, simtools model/mirrors.py):
# 0 circle, 1 hexagon with vertices at 30 deg, 2 square, 3 hexagon with vertices at 0 deg.
_SHAPE_CODES = {0: ("circle", 0.0), 1: ("hexagon", 30.0), 2: ("square", 0.0), 3: ("hexagon", 0.0)}


def _shape_of_code(code: float, name: str, row_number: int) -> tuple[str, float]:
    """Aperture kind and rotation (deg) of a mirror-list shape code."""
    if code != int(code) or int(code) not in _SHAPE_CODES:
        raise ModelError(f"{name} row {row_number}: unknown mirror shape code {code:g}")
    return _SHAPE_CODES[int(code)]


def _read_facets(table: Table, name: str) -> list[dict[str, Any]]:
    """Facets of a mirror list: centres, diameters and focal lengths in metres.

    Columns: ``mirror_x``, ``mirror_y``, ``mirror_diameter``, ``focal_length``, ``mirror_z``
    (lengths, each with a declared unit), ``shape_type`` (geometry code, see `_SHAPE_CODES`) and
    ``mirror_panel_id`` (the mirror number of the original list: integers, unique). A focal
    length of zero asks for the automatic prescription; a negative one fixes its magnitude but
    asks for a random manufacturing error. A z of zero asks for the automatic height, a positive
    z fixes the height and a negative z gives its magnitude (see `_panel_prescription`).
    """
    lengths = ("mirror_x", "mirror_y", "mirror_diameter", "focal_length", "mirror_z")
    missing = [c for c in (*lengths, "shape_type", "mirror_panel_id") if not table.has_column(c)]
    if missing:
        raise ModelError(f"{name} lacks the columns {', '.join(missing)}")
    raw = {c: [_number(float(item), name) for item in table.column(c)] for c in lengths}
    codes = [_number(float(item), name) for item in table.column("shape_type")]
    panel_ids = [int(_number(float(item), name)) for item in table.column("mirror_panel_id")]
    if len(set(panel_ids)) != len(panel_ids):
        raise ModelError(f"{name}: mirror_panel_id values must be unique")
    metres = {}
    for c in lengths:
        try:
            metres[c] = [convert(value, table.unit(c), "m") for value in raw[c]]
        except BundleError as error:
            raise ModelError(f"{name}: every length column needs a declared length unit") from error
    facets: list[dict[str, Any]] = []
    for row_number, code in enumerate(codes):
        where = f"{name} row {row_number}"
        kind, rotation = _shape_of_code(code, name, row_number)
        shape = _aperture(kind, rotation, where)
        if raw["mirror_diameter"][row_number] <= 0.0:
            raise ModelError(f"{where}: invalid diameter")
        facets.append({
            "id": len(facets),
            "centre_m": [
                metres["mirror_x"][row_number],
                metres["mirror_y"][row_number],
                metres["mirror_z"][row_number],
            ],
            "shape": shape,
            "diameter_m": metres["mirror_diameter"][row_number],
            "catalogue_focal_length_m": metres["focal_length"][row_number],
        })
    if not facets:
        raise ModelError("mirror list contains no mirrors")
    return facets


def _response(
    table: Table,
    name: str,
    value_column: str,
    value_range: tuple[float, float] = (0.0, 1.0),
    *,
    allow_constant: bool = False,
) -> dict[str, Any]:
    """A response table versus wavelength (nm), optionally versus incidence angle (deg).

    Values must lie in ``value_range`` (fractions by default). Repeated measurements of one
    wavelength are averaged. With ``allow_constant`` a wavelength-only table with a single
    wavelength is accepted (a constant response); otherwise two wavelengths are required.
    """
    if not table.has_column("wavelength") or not table.has_column(value_column):
        raise ModelError(f"{name} lacks the columns wavelength and {value_column}")
    if table.unit("wavelength") != "nm":
        raise ModelError(f"{name}: wavelength must be in nm")
    angular = table.has_column("incidence_angle")
    if angular and table.unit("incidence_angle") != "deg":
        raise ModelError(f"{name}: incidence_angle must be in degrees")
    wavelengths = [_number(float(item), name) for item in table.column("wavelength")]
    angles = (
        [_number(float(item), name) for item in table.column("incidence_angle")]
        if angular
        else [0.0] * len(table)
    )
    responses = [_number(float(item), name) for item in table.column(value_column)]
    samples: dict[tuple[float, float], list[float]] = {}
    for key, response in zip(zip(wavelengths, angles, strict=True), responses, strict=True):
        samples.setdefault(key, []).append(response)
    x = sorted({k[0] for k in samples})
    y = sorted({k[1] for k in samples}) if angular else []
    if len(samples) != len(x) * max(1, len(y)):
        raise ModelError(f"{name} requires a complete wavelength-angle grid")
    values = [sum(samples[xx, yy]) / len(samples[xx, yy]) for xx in x for yy in (y or [0.0])]
    low, high = value_range
    minimum_rows = 1 if allow_constant and not y else 2
    if len(x) < minimum_rows or any(not low <= v <= high for v in values):
        wavelengths = "one wavelength" if minimum_rows == 1 else "two wavelengths"
        raise ModelError(f"{name} needs at least {wavelengths} and values in [{low:g}, {high:g}]")
    return {"x": x, "y": y, "values": values}
