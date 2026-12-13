"""Synthetic canonical telescope bundles for tests (not CTAO models).

`segmented()` and `dual()` return a `Telescope`: canonical parameter records and ECSV assets
that `write_bundle` puts in a resolved model bundle. The dual-mirror prescription reuses the
published SST design polynomials as a realistic numerical test case; nothing here is used
outside the tests.
"""

from __future__ import annotations

import json
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from obdeect.ray_tracing.compile import optical_model_from_bundle

INSTRUMENT = "TEST-design"


def m(value: float) -> dict:
    return {"value": value, "unit": "m"}


def cm(value: float) -> dict:
    return {"value": value, "unit": "cm"}


def deg(value: float) -> dict:
    return {"value": value, "unit": "deg"}


def number(value: float) -> dict:
    return {"value": value}


@dataclass(frozen=True)
class Asset:
    """ECSV text stored as a bundle asset; the parameter value becomes its table reference."""

    text: str
    name: str


# Seven circular 1 m mirrors on a Davies-Cotton dish (positions in cm, as the source table).
# shape_type is the sim_telarray geometry code (0 circle); mirror_panel_id numbers the list.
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
62.5 108.3 100.0 0.0 0 0.0 4
-62.5 108.3 100.0 0.0 0 0.0 5
62.5 -108.3 100.0 0.0 0 0.0 6
-62.5 -108.3 100.0 0.0 0 0.0 7
"""

STRUCTURE = """# %ECSV 1.0
# ---
# datatype:
# - {name: id, datatype: string}
# - {name: group, datatype: string}
# - {name: shape, datatype: string}
# - {name: diameter, unit: m, datatype: float64}
# - {name: x1, unit: m, datatype: float64}
# - {name: y1, unit: m, datatype: float64}
# - {name: z1, unit: m, datatype: float64}
# - {name: x2, unit: m, datatype: float64}
# - {name: y2, unit: m, datatype: float64}
# - {name: z2, unit: m, datatype: float64}
# - {name: x3, unit: m, datatype: float64}
# - {name: y3, unit: m, datatype: float64}
# - {name: z3, unit: m, datatype: float64}
# - {name: x4, unit: m, datatype: float64}
# - {name: y4, unit: m, datatype: float64}
# - {name: z4, unit: m, datatype: float64}
# meta:
#   coordinate_frame: primary_mirror_frame
# schema: astropy-2.0
id group shape diameter x1 y1 z1 x2 y2 z2 x3 y3 z3 x4 y4 z4
mast-0 camera_support cylinder 0.1 0.0 1.6 0.1 0.0 0.5 7.9 nan nan nan nan nan nan
plate-0 dish_structure convex_polyhedron nan 1.0 -1.0 3.0 1.2 -1.0 3.0 1.0 -0.8 3.0 1.0 -1.0 3.2
"""


# Changes that remove the parametrised telescope transmission (no obscuration).
NO_TRANSMISSION = {
    "telescope.optics.obscuration.type": None,
    "telescope.optics.obscuration.parametrised.transmission": None,
}


# A camera body without extent (no camera obscuration).
NO_BODY = {
    "diameter": {"value": 0.0, "unit": "m"},
    "depth": {"value": 0.0, "unit": "m"},
    "shape": {"type": "circle"},
}


def polynomial(coefficients_cm: list[float]) -> dict:
    """A canonical normalised polynomial equal to the centimetre powers (R = 1 m):
    p_i = c_i * 0.01 ** (1 - 2 i), padded to 20 terms."""
    values = [c * 0.01 ** (1 - 2 * i) for i, c in enumerate(coefficients_cm)]
    values += [0.0] * (20 - len(values))
    return {
        "type": "normalised_even_polynomial",
        "coefficients": {f"p{i}": number(v) for i, v in enumerate(values)},
        "reference_radius": m(1.0),
    }


@dataclass
class Telescope:
    """Canonical parameter records (path -> record value) and their assets."""

    values: dict[str, Any]
    assets: dict[str, str] = field(default_factory=dict)

    def with_changes(self, changes: dict[str, Any] | None) -> Telescope:
        """A copy with changed parameters; None removes a parameter."""
        values = dict(self.values)
        assets = dict(self.assets)
        for path, value in (changes or {}).items():
            if value is None:
                values.pop(path, None)
                assets.pop(path, None)
            elif isinstance(value, Asset):
                values[path] = {"table": f"assets/{INSTRUMENT}/{path}/{value.name}"}
                assets[path] = value.text
            else:
                values[path] = value
                assets.pop(path, None)
        return Telescope(values, assets)


def segmented(changes: dict[str, Any] | None = None) -> Telescope:
    """A small single-mirror telescope with f = 8 m."""
    base = Telescope(
        {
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
                "vertex_offset": m(-0.5),
            },
            "telescope.optics.primary.segmented.facet_focal_length": m(0.0),
            "telescope.optics.primary.segmented.alignment_distance": m(0.0),
            "telescope.optics.primary.segmented.focal_length_variation": {
                "gaussian_sigma": m(0.0),
                "top_hat_width": m(0.0),
            },
            "telescope.optics.obscuration.type": {"selected": "parametrised"},
            "telescope.optics.obscuration.parametrised.transmission": {
                "function": "angular",
                "on_axis": number(0.9),
                "amplitude": number(0.1),
                "angular_scale": deg(5.0),
                "power": number(2.0),
                "outer_power": number(1.0),
            },
            "telescope.camera.body": {
                "diameter": m(0.6),
                "depth": m(0.0),
                "shape": {"type": "square", "rotation": deg(0.0)},
            },
        },
        {},
    )
    base = base.with_changes({
        "telescope.optics.primary.segmented.facets": Asset(MIRROR_LIST, "mirror_list-1.0.0.ecsv")
    })
    return base.with_changes(changes)


def dual(changes: dict[str, Any] | None = None) -> Telescope:
    """An SST-like Schwarzschild-Couder telescope (published SST design polynomials)."""
    base = Telescope(
        {
            "telescope.optics.type": {"selected": "dual_mirror"},
            "telescope.optics.primary.type": {"selected": "aspheric"},
            "telescope.optics.focal_surface": {
                "frame": "telescope",
                "focal_length": m(2.15),
                "focus_offset": {
                    "axial_offset": m(0.0),
                    "reference_zenith_angle": deg(0.0),
                    "cosine_scale": m(0.0),
                    "sine_scale": m(0.0),
                },
                "shape": polynomial([
                    258.88,
                    -0.00471698,
                    -1.04952e-07,
                    -4.67036e-12,
                    -2.59788e-16,
                    -1.61847e-20,
                    -1.08033e-24,
                    -7.55454e-29,
                    -5.46285e-33,
                    -4.0516e-37,
                    -3.06502e-41,
                ]),
            },
            "telescope.optics.primary.aspheric.surface": polynomial([
                0.0,
                0.000608051,
                -7.36248e-10,
                5.82125e-15,
                -6.76447e-20,
                -3.89542e-24,
                -5.28036e-29,
                2.99107e-34,
                4.39153e-38,
                6.17433e-43,
                -2.73586e-47,
            ]),
            "telescope.optics.primary.aspheric.diameter": m(4.241),
            "telescope.optics.primary.aspheric.hole_diameter": m(0.0),
            "telescope.optics.primary.aspheric.vertex_offset": m(0.0),
            "telescope.optics.secondary.surface": polynomial([
                310.84,
                0.00229358,
                2.8273e-08,
                -2.7689e-12,
                8.80066e-17,
                3.37315e-21,
                -1.02973e-25,
                -6.72882e-30,
                -3.06437e-34,
                3.1718e-38,
                -3.71217e-43,
            ]),
            "telescope.optics.secondary.diameter": m(1.8),
            "telescope.optics.secondary.hole_diameter": m(0.0),
            "telescope.optics.secondary.shadow": {"diameter": m(2.14), "offset": m(0.0)},
            "telescope.optics.secondary.baffle": {
                "enabled": True,
                "start": m(2.948),
                "end": m(2.736),
                "start_radius": m(0.97),
                "end_radius": m(0.0),
                "wall_thickness": m(0.1),
                "frame": "primary_centre_optical_axis",
            },
            "telescope.optics.obscuration.type": {"selected": "parametrised"},
            "telescope.optics.obscuration.parametrised.transmission": {
                "function": "angular",
                "on_axis": number(0.96),
                "amplitude": number(0.0368),
                "angular_scale": deg(6.795),
                "power": number(0.45),
                "outer_power": number(1.0),
            },
            "telescope.camera.body": {
                "diameter": m(0.57),
                "depth": m(0.5),
                "shape": {"type": "square", "rotation": deg(0.0)},
            },
        },
        {},
    )
    return base.with_changes(changes)


def write_bundle(root: Path, telescope: Telescope, *, instrument: str = INSTRUMENT) -> Path:
    """Write a resolved telescope bundle (model.json and its assets) under `root`."""
    root.mkdir(parents=True, exist_ok=True)
    parameters = {
        path: {
            "value": value,
            "parameter_version": "1.0.0",
            "owner": instrument,
            "schema_version": "1.0.0",
        }
        for path, value in telescope.values.items()
    }
    document = {
        "format": "ctao.simulation-model.resolved",
        "format_version": "1.0.0",
        "model_version": "9.9.9",
        "instrument": instrument,
        "design": instrument,
        "parameters": parameters,
        "absent": [],
    }
    (root / "model.json").write_text(json.dumps(document, indent=2, sort_keys=True) + "\n")
    for path, text in telescope.assets.items():
        name = Path(telescope.values[path]["table"]).name
        target = root / "assets" / instrument / path / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text)
    return root


def compile_telescope(
    telescope: Telescope,
    *,
    seed: int = 1,
    zenith_deg=None,
    propagation_group_index: float = 1.0,
    **options,
):
    """Compile a synthetic telescope into an OpticalModel (through a temporary bundle)."""
    with tempfile.TemporaryDirectory() as directory:
        root = write_bundle(Path(directory) / "bundle", telescope)
        return optical_model_from_bundle(
            root,
            configuration_seed=seed,
            zenith_deg=zenith_deg,
            propagation_group_index=propagation_group_index,
            **options,
        )


def with_structure(structure: str = STRUCTURE) -> dict[str, Any]:
    """Changes that replace the parametrised transmission by a structure table."""
    return {
        "telescope.optics.obscuration.type": {"selected": "structure"},
        "telescope.optics.obscuration.parametrised.transmission": None,
        "telescope.optics.obscuration.structure.geometry": Asset(
            structure, "telescope_structure-1.0.0.ecsv"
        ),
    }


def reflectivity(rows: str) -> Asset:
    """A mirror reflectivity table; `rows` holds a header line and the values."""
    text = (
        "# %ECSV 1.0\n# ---\n# datatype:\n"
        "# - {name: wavelength, unit: nm, datatype: float64}\n"
        "# - {name: reflectivity, datatype: float64}\n# schema: astropy-2.0\n" + rows
    )
    return Asset(text, "mirror_reflectivity-1.0.0.ecsv")


WINDOW_REFRACTIVE_INDEX = """# %ECSV 1.0
# ---
# datatype:
# - {name: wavelength, unit: nm, datatype: float64}
# - {name: refractive_index, datatype: float64}
# schema: astropy-2.0
wavelength refractive_index
300.0 1.52
400.0 1.50
500.0 1.49
600.0 1.48
700.0 1.47
"""

WINDOW_TRANSMITTANCE = """# %ECSV 1.0
# ---
# datatype:
# - {name: wavelength, unit: nm, datatype: float64}
# - {name: transmittance, datatype: float64}
# schema: astropy-2.0
wavelength transmittance
300.0 0.0
400.0 0.6
500.0 0.9
600.0 0.95
700.0 0.97
"""

WINDOW_FILTER = """# %ECSV 1.0
# ---
# datatype:
# - {name: wavelength, unit: nm, datatype: float64}
# - {name: transmission, datatype: float64}
# schema: astropy-2.0
wavelength transmission
300.0 0.5
400.0 0.6
500.0 0.7
600.0 0.8
700.0 0.9
"""


def traced_window(shape: str = "sphere", **geometry: Any) -> dict[str, Any]:
    """Changes that trace a camera window (a 5 mm PMMA-like plate, 2.3 m aperture by default).

    `geometry` replaces geometry fields; None removes one."""
    fields: dict[str, Any] = {
        "shape": shape,
        "thickness": m(0.005),
        "aperture_diameter": m(1.2),
        "outer_diameter": m(1.3),
        "flange_offset": m(0.02),
    }
    if shape == "sphere":
        fields["radius_of_curvature"] = m(3.5)
    for key, value in geometry.items():
        if value is None:
            fields.pop(key, None)
        else:
            fields[key] = value
    return {
        "telescope.camera.entrance.window.type": {"selected": "traced"},
        "telescope.camera.entrance.window.traced.geometry": fields,
        "telescope.camera.entrance.window.traced.refractive_index": Asset(
            WINDOW_REFRACTIVE_INDEX, "camera_window_refractive_index-1.0.0.ecsv"
        ),
        "telescope.camera.entrance.window.traced.internal_transmittance": Asset(
            WINDOW_TRANSMITTANCE, "camera_window_internal_transmittance-1.0.0.ecsv"
        ),
    }


def filter_window() -> dict[str, Any]:
    """Changes that describe the window by a filter transmission table (not traced)."""
    return {
        "telescope.camera.entrance.window.type": {"selected": "filter"},
        "telescope.camera.entrance.window.filter.transmission": Asset(
            WINDOW_FILTER, "camera_filter-1.0.0.ecsv"
        ),
    }
