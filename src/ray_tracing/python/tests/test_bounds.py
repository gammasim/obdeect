import pathlib
import re

import numpy as np
from obdeect.ray_tracing.bounds import ASPHERE_SAMPLES, asphere_support, mirror_support


def test_mirror_alignment_uses_a_conservative_rotated_bound():
    mirror = {
        "facets": [
            {
                "centre_m": [10.0, 0.0, 2.0],
                "shape": "circle",
                "diameter_m": 2.0,
                "radius_of_curvature_m": 0.0,
            }
        ],
        "alignment": {"translation_m": [0.0, 0.0, 20.0], "rotation_xyz_deg": [0.0, 90.0, 0.0]},
    }

    assert mirror_support(mirror, np.array([0.0, 0.0, 1.0])) >= 20.0 + np.sqrt(11**2 + 3**2)


def test_segment_alignment_expands_the_bound_about_its_pivot():
    mirror = {
        "asphere": {
            "vertex_z_m": 0.0,
            "inner_radius_m": 0.0,
            "outer_radius_m": 10.0,
            "radial_scale_m": 10.0,
            "coefficients_m": [0.0],
        },
        "segments": [
            {
                "shape": "circle",
                "centre_xy_m": [5.0, 0.0],
                "diameter_m": 2.0,
                "alignment": {
                    "translation_m": [0.0, 0.0, 1.0],
                    "rotation_xyz_deg": [45.0, 0.0, 0.0],
                },
            }
        ],
    }

    assert mirror_support(mirror, np.array([0.0, 0.0, 1.0])) > 20.0


def test_facet_figure_height_expands_direct_and_aligned_bounds():
    facet = {
        "centre_m": [0.0, 0.0, 0.0],
        "shape": "circle",
        "diameter_m": 2.0,
        "radius_of_curvature_m": 0.0,
        "zernike_noll_4_11_m": [1e-6, 0, 0, 0, 0, 0, 0, 0],
        "residual_map": {
            "x_m": [-1.0, 1.0],
            "y_m": [-1.0, 1.0],
            "values_m": [[1e-6, 1e-6], [1e-6, 1e-6]],
        },
    }
    mirror = {"facets": [facet]}
    direction = np.array([0.0, 0.0, 1.0])
    expected_margin = 8.6e-6 + 4e-6
    assert mirror_support(mirror, direction) >= 1.0 + expected_margin

    mirror["alignment"] = {
        "translation_m": [0.0, 0.0, 20.0],
        "rotation_xyz_deg": [0.0, 90.0, 0.0],
    }
    assert mirror_support(mirror, direction) >= 20.0 + np.sqrt(2.0) + expected_margin


def test_segment_figure_height_expands_direct_and_aligned_bounds():
    mirror = {
        "asphere": {
            "inner_radius_m": 0.0,
            "outer_radius_m": 1.0,
            "radial_scale_m": 1.0,
            "vertex_z_m": 0.0,
            "coefficients_m": [0.0],
        },
        "segments": [
            {
                "id": 1,
                "shape": "circle",
                "centre_xy_m": [0.0, 0.0],
                "diameter_m": 1.0,
                "rotation_deg": 0.0,
                "zernike_noll_4_11_m": [1e-6, 0, 0, 0, 0, 0, 0, 0],
                "residual_map": {
                    "x_m": [-1.0, 1.0],
                    "y_m": [-1.0, 1.0],
                    "values_m": [[1e-6, 1e-6], [1e-6, 1e-6]],
                },
            }
        ],
    }
    direction = np.array([0.0, 0.0, 1.0])
    baseline = asphere_support(mirror["asphere"], direction)
    expected_margin = 8.6e-6 + 4e-6
    assert mirror_support(mirror, direction) >= baseline + expected_margin
    mirror["segments"][0]["alignment"] = {
        "translation_m": [0.0, 0.0, 1.0],
        "rotation_xyz_deg": [0.0, 0.0, 0.0],
    }
    assert mirror_support(mirror, direction) >= baseline + 1.0 + expected_margin


def test_asphere_samples_match_the_native_constant():
    header = (
        pathlib.Path(__file__).resolve().parents[2]
        / "cpp/include/obdeect/ray_tracing/stream_trace.hpp"
    ).read_text(encoding="utf-8")
    match = re.search(r"kAsphereSamples\s*=\s*(\d+)\s*;", header)
    assert match is not None
    assert int(match.group(1)) == ASPHERE_SAMPLES
