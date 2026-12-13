"""Synthetic canonical telescope bundles for the propagation tests (not CTAO models).

The geometry is written as canonical parameters: lengths in metres, and each mirror's on-axis
height is a constant normalised polynomial (see ``polynomial``). ``write_bundle`` puts the
parameters and ECSV assets into a resolved model bundle (``ctao.simulation-model.resolved``
1.0.0), which ``optical_model_from_bundle`` compiles.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from obdeect.ray_tracing.compile import optical_model_from_bundle

INSTRUMENT = "TEST-design"

# Three circular 1 m mirrors on the axis plane (z = 0: automatic height), positions in cm.
MIRROR_LIST = """# %ECSV 1.0
# ---
# datatype:
# - {name: mirror_x, unit: cm, datatype: float64}
# - {name: mirror_y, unit: cm, datatype: float64}
# - {name: mirror_diameter, unit: cm, datatype: float64}
# - {name: focal_length, unit: cm, datatype: float64}
# - {name: shape_type, datatype: float64, description: Mirror shape code}
# - {name: mirror_z, unit: cm, datatype: float64}
# - {name: mirror_panel_id, datatype: int64, description: Mirror number in original list}
# schema: astropy-2.0
mirror_x mirror_y mirror_diameter focal_length shape_type mirror_z mirror_panel_id
0.0 0.0 100.0 0.0 0 0.0 1
125.0 0.0 100.0 0.0 0 0.0 2
-125.0 0.0 100.0 0.0 0 0.0 3
"""


def m(value: float) -> dict:
    return {"value": value, "unit": "m"}


def deg(value: float) -> dict:
    return {"value": value, "unit": "deg"}


def number(value: float) -> dict:
    return {"value": value}


# No obscuration: the parametrised transmission is 1 everywhere (on-axis 1, amplitude 0).
NO_OBSCURATION = {
    "telescope.optics.obscuration.type": {"selected": "parametrised"},
    "telescope.optics.obscuration.parametrised.transmission": {
        "function": "angular",
        "on_axis": number(1.0),
        "amplitude": number(0.0),
        "angular_scale": deg(5.0),
        "power": number(2.0),
        "outer_power": number(1.0),
    },
}


def polynomial(coefficients_cm: list[float]) -> dict:
    """Canonical normalised polynomial equal to the centimetre powers ``coefficients_cm``
    (reference radius 1 m): p_i = c_i * 0.01 ** (1 - 2 i), padded to 20 terms."""
    values = [c * 0.01 ** (1 - 2 * i) for i, c in enumerate(coefficients_cm)]
    values += [0.0] * (20 - len(values))
    return {
        "type": "normalised_even_polynomial",
        "coefficients": {f"p{i}": number(v) for i, v in enumerate(values)},
        "reference_radius": m(1.0),
    }


class Telescope:
    """Canonical parameter records and their ECSV assets, keyed by canonical path."""

    def __init__(self, values: dict[str, Any], assets: dict[str, str] | None = None):
        self.values = values
        self.assets = assets or {}


def segmented(*, mirror_offset_m: float = 0.0) -> Telescope:
    """Single mirror with facets: focal length 8 m, dish radius 8 m, no mirror offset stored."""
    values: dict[str, Any] = {
        "telescope.optics.type": {"selected": "single_mirror"},
        "telescope.optics.primary.type": {"selected": "segmented"},
        "telescope.optics.focal_surface": {
            "frame": "telescope",
            "focal_length": m(8.0),
            "focus_offset": {
                "axial_offset": m(0.0),
                "reference_zenith_angle": deg(20.0),
                "cosine_scale": m(0.0),
                "sine_scale": m(0.0),
            },
        },
        "telescope.optics.primary.segmented.dish": {
            "frame": "telescope",
            "shape": "spherical",
            "shape_length": m(8.0),
            "vertex_offset": m(mirror_offset_m),
        },
        "telescope.optics.primary.segmented.facet_focal_length": m(0.0),
        "telescope.optics.primary.segmented.alignment_distance": m(0.0),
        "telescope.optics.primary.segmented.focal_length_variation": {
            "gaussian_sigma": m(0.0),
            "top_hat_width": m(0.0),
        },
        "telescope.optics.primary.segmented.facets": {
            "table": f"assets/{INSTRUMENT}/telescope.optics.primary.segmented.facets/"
            "mirror_list-1.0.0.ecsv"
        },
        "telescope.camera.body": {
            "diameter": m(0.6),
            "depth": m(0.0),
            "shape": {"type": "square", "rotation": deg(0.0)},
        },
        **NO_OBSCURATION,
    }
    assets = {
        "telescope.optics.primary.segmented.facets": MIRROR_LIST,
    }
    return Telescope(values, assets)


def dual(*, mirror_offset_m: float = 0.0) -> Telescope:
    """Dual mirror: primary vertex at 0 (shifted by the mirror offset), secondary at 3.0 m,
    focal surface at 2.5 m before the offset. All surfaces are planes (constant polynomials)."""
    values: dict[str, Any] = {
        "telescope.optics.type": {"selected": "dual_mirror"},
        "telescope.optics.primary.type": {"selected": "aspheric"},
        "telescope.optics.focal_surface": {
            "frame": "telescope",
            "focal_length": m(2.5),
            "focus_offset": {
                "axial_offset": m(0.0),
                "reference_zenith_angle": deg(0.0),
                "cosine_scale": m(0.0),
                "sine_scale": m(0.0),
            },
            "shape": polynomial([250.0]),
        },
        "telescope.optics.primary.aspheric.surface": polynomial([0.0]),
        "telescope.optics.primary.aspheric.diameter": m(4.0),
        "telescope.optics.primary.aspheric.hole_diameter": m(0.0),
        "telescope.optics.primary.aspheric.vertex_offset": m(mirror_offset_m),
        "telescope.optics.secondary.surface": polynomial([300.0]),
        "telescope.optics.secondary.diameter": m(1.0),
        "telescope.optics.secondary.hole_diameter": m(0.0),
        "telescope.camera.body": {
            "diameter": m(0.5),
            "depth": m(0.0),
            "shape": {"type": "square", "rotation": deg(0.0)},
        },
        **NO_OBSCURATION,
    }
    return Telescope(values)


def write_bundle(root: Path, telescope: Telescope) -> Path:
    """Write a resolved telescope bundle (model.json and its assets) under ``root``."""
    root.mkdir(parents=True, exist_ok=True)
    parameters = {
        path: {
            "value": value,
            "parameter_version": "1.0.0",
            "owner": INSTRUMENT,
            "schema_version": "1.0.0",
        }
        for path, value in telescope.values.items()
    }
    document = {
        "format": "ctao.simulation-model.resolved",
        "format_version": "1.0.0",
        "model_version": "9.9.9",
        "instrument": INSTRUMENT,
        "design": INSTRUMENT,
        "parameters": parameters,
        "absent": [],
    }
    (root / "model.json").write_text(json.dumps(document, indent=2, sort_keys=True) + "\n")
    for path, text in telescope.assets.items():
        name = Path(telescope.values[path]["table"]).name
        target = root / "assets" / INSTRUMENT / path / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text)
    return root


def compile_telescope(telescope: Telescope, bundle_dir: Path):
    """Compile a synthetic telescope bundle into an OpticalModel."""
    root = write_bundle(bundle_dir, telescope)
    return optical_model_from_bundle(root, configuration_seed=1, propagation_group_index=1.0)
