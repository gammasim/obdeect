"""Compilation of canonical telescope bundles into optical models."""

import copy
import math

import numpy as np
import pytest
from obdeect.ray_tracing.errors import ModelError
from obdeect.ray_tracing.hashing import model_hash
from obdeect.ray_tracing.importers.bundle import response_grid
from obdeect.ray_tracing.importers.hull import convex_hull
from telescopes import (
    STRUCTURE,
    Asset,
    compile_telescope,
    deg,
    dual,
    m,
    number,
    reflectivity,
    segmented,
    with_structure,
)


def build(telescope, **options):
    options.setdefault("seed", 1)
    options.setdefault("propagation_group_index", 1.0)
    return compile_telescope(telescope, **options).document


def test_davies_cotton_chief_rays_meet_at_the_focus():
    optics = build(segmented())["optics"]
    focus = np.array([0.0, 0.0, 8.0 + 0.5])  # f - mirror_offset
    assert optics["focal_surface"]["plane_z_m"] == pytest.approx(focus[2])
    for facet in optics["primary"]["facets"]:
        centre, normal = np.array(facet["centre_m"]), np.array(facet["normal"])
        reflected = np.array([0, 0, -1.0]) - 2 * np.dot([0, 0, -1.0], normal) * normal
        to_focus = (focus - centre) / np.linalg.norm(focus - centre)
        assert np.allclose(reflected, to_focus, atol=1e-12)
        # A Davies-Cotton mirror's focal length is its distance to the focus.
        assert facet["radius_of_curvature_m"] == pytest.approx(2 * np.linalg.norm(focus - centre))
        assert abs(np.dot(facet["tangent"], normal)) < 1e-12


def test_segmented_telescope_without_mirror_offset_has_no_offset():
    changes = {"telescope.optics.mount_offset": m(0.0)}
    optics = build(segmented(changes))["optics"]
    assert optics["focal_surface"]["plane_z_m"] == pytest.approx(8.0)


def test_random_errors_follow_the_seed():
    errors = {
        "telescope.optics.primary.segmented.mirror_panel_alignment_error": {
            "frame": "primary_mirror_frame",
            "horizontal": {
                "sigma": deg(0.01),
                "reference_zenith_angle": deg(20.0),
                "cosine_scale": deg(0.0),
                "sine_scale": deg(0.0),
            },
        },
        "telescope.optics.primary.segmented.focal_length_variation": {
            "gaussian_sigma": m(0.05),
            "maximum_deviation": m(0.0),
        },
    }
    first = build(segmented(errors), seed=7)
    assert first == build(segmented(errors), seed=7)
    other = build(segmented(errors), seed=8)
    assert first["sha256"] != other["sha256"]
    normals = [f["normal"] for f in first["optics"]["primary"]["facets"]]
    assert normals != [f["normal"] for f in other["optics"]["primary"]["facets"]]
    assert first["provenance"]["configuration_seed"] == 7
    assert first["sha256"] == model_hash(first)


def test_focus_offset_zenith_terms_need_both_components():
    def plane(cosine, sine, zenith=60.0):
        focus = {
            "axial_offset": m(0.02),
            "reference_zenith_angle": deg(20.0),
            "cosine_scale": m(cosine),
            "sine_scale": m(sine),
        }
        changes = {"telescope.optics.focus_offset": focus}
        return build(segmented(changes), zenith_deg=zenith)["optics"]["focal_surface"]["plane_z_m"]

    assert plane(0.0, 0.0) == pytest.approx(8.52)
    with pytest.raises(ModelError, match="zenith"):  # Both zenith terms are required.
        plane(0.03, 0.0)
    # The scales are lengths in the unit of the axial offset (metres here: 3 cm and 4 cm).
    expected = (
        8.52
        + 0.03 * (math.cos(math.radians(60)) - math.cos(math.radians(20)))
        + 0.04 * (math.sin(math.radians(60)) - math.sin(math.radians(20)))
    )
    assert plane(0.03, 0.04) == pytest.approx(expected)
    with pytest.raises(ModelError, match="zenith"):
        plane(0.03, 0.04, zenith=None)


def test_camera_body_and_transmission():
    model = build(segmented())
    camera = model["optics"]["obscurers"]
    assert len(camera) == 1 and camera[0]["shape"] == "plate" and camera[0]["legs"] == ["incoming"]
    assert camera[0]["centre_m"][2] == pytest.approx(8.5) and camera[0]["aperture"] == "square"
    transmission = model["optics"]["telescope_transmission"]
    assert transmission == {
        "on_axis": 0.9,
        "amplitude": 0.1,
        "angular_scale_rad": math.radians(5.0),
        "power": 2.0,
        "outer_power": 1.0,
    }
    assert not model["provenance"]["structure"]


def test_camera_transmission_below_one_is_applied_by_the_trace():
    model = build(segmented({"telescope.camera.window.global_transmission": number(0.8)}))
    assert model["optics"]["camera_transmission"] == pytest.approx(0.8)
    assert any("camera_transmission is applied by the trace" in n for n in model["notes"])
    assert (
        model["provenance"]["parameters"]["telescope.camera.window.global_transmission"] == "1.0.0"
    )


def test_camera_transmission_of_one_or_absent_is_not_written():
    for telescope in (
        segmented({"telescope.camera.window.global_transmission": number(1.0)}),
        segmented(),
    ):
        model = build(telescope)
        assert "camera_transmission" not in model["optics"]
        assert not any("camera_transmission" in note for note in model["notes"])


@pytest.mark.parametrize("value", [0.0, 1.2, -0.1])
def test_camera_transmission_outside_the_unit_interval_is_rejected(value):
    with pytest.raises(ModelError, match=r"camera transmission .* outside \(0, 1\]"):
        build(segmented({"telescope.camera.window.global_transmission": number(value)}))


def test_structure_replaces_the_telescope_transmission():
    model = build(segmented(with_structure()))
    optics = model["optics"]
    assert optics["telescope_transmission"] is None
    assert model["provenance"]["structure"]
    assert any("telescope_transmission is not applied" in note for note in model["notes"])
    mast, plate = optics["obscurers"][1:]
    assert mast["name"] == "mast-0" and mast["group"] == "camera_support"
    assert mast["legs"] == ["incoming", "after_primary", "after_secondary"]
    assert mast["start_m"][2] == pytest.approx(0.1 + 0.5)  # Dish frame -> telescope frame.
    assert plate["shape"] == "polyhedron" and len(plate["planes"]) == 4
    ids = [o["id"] for o in optics["obscurers"]] + [f["id"] for f in optics["primary"]["facets"]]
    assert len(ids) == len(set(ids)) and optics["focal_surface"]["id"] not in ids


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ("cylinder 0.1", "cylinder nan", "two end points and a diameter"),
        ("0.0 0.5 7.9 nan nan nan", "nan nan nan 0.0 0.5 7.9", "unused points must come last"),
        ("0.0 0.5 7.9 nan nan nan", "0.0 0.5 7.9 1.0 nan nan", "nan and numeric"),
        ("convex_polyhedron nan", "convex_polyhedron 0.2", "has no diameter"),
        ("convex_polyhedron", "box", "unsupported shape box"),
    ],
)
def test_structure_rows_are_checked(old, new, message):
    with pytest.raises(ModelError, match=message):
        build(segmented(with_structure(STRUCTURE.replace(old, new))))


def test_convex_hull():
    cube = [[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    planes = convex_hull(cube)
    assert len(planes) == 6
    for nx, ny, nz, d in planes:
        assert max(nx * x + ny * y + nz * z for x, y, z in cube) == pytest.approx(d)
    with pytest.raises(ModelError, match="coplanar"):
        convex_hull([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])


def test_structure_hull_planes_are_the_reference_planes():
    # The model hash now includes the canonical provenance, so the hull is checked directly: its
    # planes are part of the hashed model and must keep their values and order.
    optics = build(segmented(with_structure()))["optics"]
    plate = optics["obscurers"][-1]
    assert plate["planes"] == convex_hull(plate["vertices_m"])


def test_response_grid():
    table = {"x": [300.0, 400.0], "y": [], "values": [0.5, 0.9]}
    grid = response_grid(table, factor=0.5)
    assert grid["wavelength_min_nm"] == 300.0 and len(grid["values"]) == 101
    assert grid["values"][50] == [pytest.approx(0.35)]


def test_dual_mirror_telescope():
    model = build(dual(), zenith_deg=20.0)
    optics = model["optics"]
    primary, secondary = optics["primary"]["asphere"], optics["secondary"]["asphere"]
    assert primary["vertex_z_m"] == 0.0 and secondary["vertex_z_m"] == pytest.approx(3.1084)
    # The secondary frame is rotated by pi: its curvature flips sign.
    assert secondary["coefficients_m"][1] == pytest.approx(-0.00229358 * 100)
    assert optics["focal_surface"]["asphere"]["vertex_z_m"] == pytest.approx(2.5888)
    assert not optics["secondary_blocks_incoming"]
    names = [o["name"] for o in optics["obscurers"]]
    assert names == ["secondary-shadow", "camera-back", "camera-side-wall", "secondary-baffle"]
    side = optics["obscurers"][2]
    assert side["start_m"][2] == pytest.approx(2.0888) and side["end_m"][2] == pytest.approx(2.5888)
    assert optics["telescope_transmission"]["outer_power"] == 1.0
    assert model["sampling"]["disk_radius_m"] == pytest.approx(1.2 * 2.1205)


def test_secondary_below_the_primary_is_mirrored_in_front_of_it():
    # sim_telarray (common/sim_config.c): "Secondary must always be in front of primary mirror".
    telescope = dual()
    surface = copy.deepcopy(telescope.values["telescope.optics.secondary.surface"])
    surface["coefficients"]["p0"]["value"] = -surface["coefficients"]["p0"]["value"]
    flipped = build(dual({"telescope.optics.secondary.surface": surface}), zenith_deg=20.0)
    assert (
        flipped["optics"]["secondary"] == build(telescope, zenith_deg=20.0)["optics"]["secondary"]
    )


def test_secondary_baffle_wall_and_cone():
    def baffle(**changes):
        record = {
            "enabled": True,
            "start": m(2.948),
            "end": m(2.736),
            "start_radius": m(0.97),
            "end_radius": m(0.0),
            "wall_thickness": m(0.10),
            "frame": "primary_center_optical_axis",
        }
        record.update(changes)
        return build(dual({"telescope.optics.secondary.baffle": record}))["optics"]["obscurers"][-1]

    wall = baffle()
    assert wall["thickness_m"] == pytest.approx(0.10)
    assert wall["start_radius_m"] == wall["end_radius_m"] == pytest.approx(0.97)
    cone = baffle(end_radius=m(0.90), wall_thickness=m(0.05))
    assert cone["end_radius_m"] == pytest.approx(0.90) and cone["thickness_m"] == pytest.approx(
        0.05
    )
    assert all(
        o["name"] != "secondary-baffle"
        for o in build(dual({"telescope.optics.secondary.baffle": {"enabled": False}}))["optics"][
            "obscurers"
        ]
    )


def test_secondary_baffle_frame_must_be_the_primary_center_optical_axis():
    record = {
        "enabled": True,
        "start": m(2.948),
        "end": m(2.736),
        "start_radius": m(0.97),
        "end_radius": m(0.0),
        "wall_thickness": m(0.10),
        "frame": "telescope",
    }
    with pytest.raises(ModelError, match="frame 'telescope'"):
        build(dual({"telescope.optics.secondary.baffle": record}))


def test_focal_length_error_is_a_gaussian_clipped_at_the_maximum_deviation():
    def radii(variation):
        changes = {"telescope.optics.primary.segmented.focal_length_variation": variation}
        facets = build(segmented(changes), seed=3)["optics"]["primary"]["facets"]
        return np.array([f["radius_of_curvature_m"] for f in facets]) / 2

    nominal = radii({"gaussian_sigma": m(0.0), "maximum_deviation": m(0.0)})
    free = radii({"gaussian_sigma": m(0.5), "maximum_deviation": m(0.0)})
    clipped = radii({"gaussian_sigma": m(0.5), "maximum_deviation": m(0.1)})
    assert np.max(np.abs(free - nominal)) > 0.1
    assert np.max(np.abs(clipped - nominal)) <= 0.1 + 1e-9


def test_secondary_reflects_like_the_primary_without_its_own_table():
    table = reflectivity("wavelength reflectivity\n300 0.8\n500 0.9\n")
    telescope = dual({"telescope.optics.primary.reflectivity": table})
    optics = build(telescope, zenith_deg=20.0)["optics"]
    assert optics["secondary"]["reflectivity"] == optics["primary"]["reflectivity"]
    assert optics["primary"]["reflectivity"]["values"][100] == [pytest.approx(0.85)]


def test_degradation_maps_are_rejected_until_bundles_carry_them():
    changes = {
        "telescope.optics.primary.reflectivity": reflectivity(
            "wavelength reflectivity\n300 0.8\n500 0.9\n"
        ),
        "telescope.optics.primary.degradation": {
            "factor": number(0.9),
            "map": {"value": {"table": "assets/x.ecsv"}},
        },
    }
    with pytest.raises(ModelError, match="degradation maps"):
        build(segmented(changes))


def test_rejected_models():
    with pytest.raises(ModelError, match="not one of"):
        build(segmented({"telescope.optics.design": {"selected": "hyperbolic"}}))
    with pytest.raises(ModelError, match="missing parameter telescope.optics.focal_length"):
        build(segmented({"telescope.optics.focal_length": None}))
    with pytest.raises(ModelError, match="seed"):
        build(segmented(), seed=-1)


@pytest.mark.parametrize("term", ["cosine_scale", "sine_scale"])
def test_alignment_requires_zenith_for_nonzero_scale(term):
    axis = {
        "sigma": deg(0),
        "reference_zenith_angle": deg(20),
        "cosine_scale": deg(0),
        "sine_scale": deg(0),
    }
    axis[term] = deg(0.01)
    telescope = segmented({
        "telescope.optics.primary.segmented.mirror_panel_alignment_error": {
            "frame": "primary_mirror_frame",
            "horizontal": axis,
        }
    })
    with pytest.raises(ModelError, match="zenith_deg"):
        build(telescope)
    build(telescope, zenith_deg=0.0)


def test_reflectivity_units():
    table = reflectivity("wavelength reflectivity\n300 70\n300 90\n500 90\n")

    def compile_with_unit(unit):
        asset = Asset(
            table.text.replace("name: reflectivity,", f"name: reflectivity, unit: '{unit}',"),
            table.name,
        )
        return build(dual({"telescope.optics.primary.reflectivity": asset}), zenith_deg=20.0)

    optics = compile_with_unit("%")["optics"]
    assert optics["primary"]["reflectivity"]["values"][100] == [pytest.approx(0.85)]
    with pytest.raises(ModelError, match="Cannot convert"):
        compile_with_unit("m")
