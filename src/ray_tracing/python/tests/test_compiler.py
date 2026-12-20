"""Compilation of parameter records into optical models."""

import math

import numpy as np
import pytest
from obdeect.ray_tracing.compiler import compile_model, convex_hull, response_grid
from obdeect.ray_tracing.errors import ModelError
from obdeect.ray_tracing.hashing import model_hash
from obdeect.ray_tracing.importers.simulation_models import _sampling
from telescopes import STRUCTURE, dual, quantity, record, segmented, window_records


def build(records_files, **options):
    records, files = records_files
    options.setdefault("configuration_seed", 1)
    options.setdefault("propagation_group_index", 1.0)
    return compile_model(records, files.__getitem__, **options)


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
    optics = build(segmented(mirror_offset=None))["optics"]
    assert optics["focal_surface"]["plane_z_m"] == pytest.approx(8.0)


def test_camera_window_compilation_and_surface_id():
    model = build(window_records(), camera_window="sphere")
    optics = model["optics"]
    window = optics["camera_window"]
    focal_z = optics["focal_surface"]["plane_z_m"]
    sag = 3.5 - math.sqrt(3.5**2 - 1.2517**2)
    assert window["outer_apex_z_m"] == pytest.approx(focal_z - 0.02 - sag)
    assert window["id"] == optics["focal_surface"]["id"] + 1
    assert window["opaque_rim"] is True
    assert window["thickness_m"] == pytest.approx(0.005)
    assert window["aperture_radius_m"] == pytest.approx(1.17575)
    assert window["outer_radius_m"] == pytest.approx(1.2517)
    assert window["radius_of_curvature_m"] == pytest.approx(3.5)
    assert window["refractive_index"]["values"][0] == [pytest.approx(1.5)]
    assert window["internal_transmittance"]["values"][0] == [pytest.approx(0.91)]
    assert "camera_window_transmittance" in model["provenance"]["files_sha256"]
    assert "camera_window_parameters" in model["provenance"]["parameters"]
    surface_ids = [f["id"] for f in optics["primary"]["facets"]]
    surface_ids += [optics["focal_surface"]["id"], window["id"]]
    assert len(surface_ids) == len(set(surface_ids))


@pytest.mark.parametrize(
    ("contents", "filename_options"),
    [
        ("# %ECSV 1.0\n# ---\nwavelength refractive_index\n589.3 1.49\n", ""),
        ("589.3 1.49\n", ""),
        ("#@RPOL@ 1 scheme=3\n589.3 1.49\n", "#rpol:clip=1"),
    ],
)
def test_camera_window_single_row_refractive_index_is_constant(contents, filename_options):
    records, files = window_records()
    name = "camera_window_refractive_index"
    records[name]["value"] += filename_options
    files[name] = contents
    index = build((records, files), camera_window="sphere")["optics"]["camera_window"][
        "refractive_index"
    ]
    assert len(index["values"]) >= 2
    assert all(row == [pytest.approx(1.49)] for row in index["values"])
    first = index["wavelength_min_nm"]
    last = first + index["wavelength_step_nm"] * (len(index["values"]) - 1)
    assert first <= 589.3 <= last


def test_camera_window_single_row_transmittance_is_rejected():
    records, files = window_records()
    files["camera_window_transmittance"] = (
        "# %ECSV 1.0\n# ---\nwavelength transmittance\n589.3 0.95\n"
    )
    with pytest.raises(ModelError, match="two wavelengths"):
        build((records, files), camera_window="sphere")


def test_camera_window_compiles_transparent_rim():
    records, files = window_records()
    records["camera_window_parameters"]["value"]["opaque_rim"] = False
    assert (
        build((records, files), camera_window="sphere")["optics"]["camera_window"]["opaque_rim"]
        is False
    )


def test_camera_window_compiles_flat_rim():
    records, files = window_records()
    plain = build((records, files), camera_window="sphere")["optics"]["camera_window"]
    records["camera_window_parameters"]["value"]["flat_rim"] = True
    window = build((records, files), camera_window="sphere")["optics"]["camera_window"]
    assert window["flat_rim"] is True
    assert window["opaque_rim"] is False
    # The flange plane is the cap-edge height, so the apex sits further from the focal plane
    # by the sag at the aperture radius instead of the outer radius.
    assert window["outer_apex_z_m"] != plain["outer_apex_z_m"]


def test_camera_window_flat_rim_may_extend_beyond_the_inner_sphere():
    # The spheres end at the aperture; the planar ring beyond needs no sphere to lie on.
    changes = {
        "radius_of_curvature": quantity(135.0),
        "aperture_diameter": quantity(100.0),
        "outer_diameter": quantity(269.5),
        "flange_offset": quantity(2.0),
    }
    records, files = window_records(**changes)
    with pytest.raises(ModelError, match="outer diameter exceeds the inner surface radius"):
        build((records, files), camera_window="sphere")
    records, files = window_records(flat_rim=True, **changes)
    window = build((records, files), camera_window="sphere")["optics"]["camera_window"]
    assert window["outer_radius_m"] == pytest.approx(1.3475)
    records, files = window_records(
        flat_rim=True,
        **{**changes, "aperture_diameter": quantity(270.0), "outer_diameter": quantity(280.0)},
    )
    with pytest.raises(ModelError, match="aperture diameter exceeds the inner surface radius"):
        build((records, files), camera_window="sphere")


def test_camera_window_flat_rim_keeps_the_sampling_height():
    # The flat ring lies at the cap edge; the start height must not follow the outer radius.
    records, files = window_records()
    untraced = build((records, files), camera_window="flat")["sampling"]
    records["camera_window_parameters"]["value"]["flat_rim"] = True
    traced = build((records, files), camera_window="sphere")["sampling"]
    assert traced == untraced


def test_camera_window_flat_rim_excludes_opaque_rim():
    records, files = window_records()
    records["camera_window_parameters"]["value"].update(flat_rim=True, opaque_rim=True)
    with pytest.raises(ModelError, match="flat_rim excludes opaque_rim"):
        build((records, files), camera_window="sphere")


def test_camera_window_flat_rim_requires_sphere():
    records, files = window_records(shape="flat", flat_rim=True)
    with pytest.raises(ModelError, match="flat_rim requires shape 'sphere'"):
        build((records, files), camera_window="sphere")


@pytest.mark.parametrize("value", [None, 0, 1, "false"])
def test_camera_window_rejects_nonboolean_opaque_rim(value):
    records, files = window_records()
    records["camera_window_parameters"]["value"]["opaque_rim"] = value
    with pytest.raises(ModelError, match="opaque_rim must be a boolean"):
        build((records, files), camera_window="sphere")


def test_camera_window_compiles_for_dual_mirror_focus_and_axis():
    records, files = dual()
    window, window_files = window_records()
    for name in (
        "camera_window_parameters",
        "camera_window_refractive_index",
        "camera_window_transmittance",
    ):
        records[name] = window[name]
        files.update(window_files)

    model = build((records, files), camera_window="sphere")
    optics = model["optics"]
    compiled = optics["camera_window"]
    focal_z = optics["focal_surface"]["asphere"]["vertex_z_m"]
    sag = 3.5 - math.sqrt(3.5**2 - 1.2517**2)
    assert compiled["axis_direction"] == "negative_z"
    assert compiled["outer_apex_z_m"] == pytest.approx(focal_z + 0.02 + sag)
    assert compiled["id"] > max(optics["primary"]["asphere_id"], optics["secondary"]["asphere_id"])


def test_dual_camera_window_uses_focused_surface_position():
    records, files = dual()
    window, window_files = window_records()
    records.update({name: window[name] for name in window if name.startswith("camera_window_")})
    files.update(window_files)
    focus = record("focus_offset", [2.0, 20.0, 0.0, 0.0], ["cm", "deg", "null", "null"])
    records["focus_offset"] = focus
    model = build((records, files), camera_window="sphere")
    window = model["optics"]["camera_window"]
    focal_z = model["optics"]["focal_surface"]["asphere"]["vertex_z_m"]
    sag = 3.5 - math.sqrt(3.5**2 - 1.2517**2)
    assert window["outer_apex_z_m"] == pytest.approx(focal_z + 0.02 + sag)


def test_spherical_window_sampling_bounds_include_outer_radius():
    window = build(window_records(), camera_window="sphere")["optics"]["camera_window"].copy()
    window["outer_apex_z_m"] = 0.0
    radius = window["radius_of_curvature_m"]
    inner_radius = radius - window["thickness_m"]
    outer_radius = window["outer_radius_m"]
    centre_z = radius
    inner_edge_z = centre_z - math.sqrt(inner_radius**2 - outer_radius**2)
    optics = {
        "primary": {
            "facets": [{"centre_m": [0.0, 0.0, -10.0], "shape": "circle", "diameter_m": 0.1}]
        },
        "secondary": None,
        "focal_surface": {"plane_z_m": -5.0},
        "obscurers": [],
        "camera_window": window,
    }
    assert _sampling({}, optics)["start_z_m"] == pytest.approx(inner_edge_z + 1.0)


def test_flat_camera_window_has_zero_sag_and_no_curvature_key():
    model = build(window_records(shape="flat", radius_of_curvature=None), camera_window="sphere")
    window = model["optics"]["camera_window"]
    assert window["shape"] == "flat"
    assert window["outer_apex_z_m"] == pytest.approx(
        model["optics"]["focal_surface"]["plane_z_m"] - 0.02
    )
    assert "radius_of_curvature_m" not in window


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"shape": "cylinder"}, "unsupported shape"),
        ({"radius_of_curvature": None}, "sphere requires radius_of_curvature"),
        ({"aperture_diameter": quantity(260.0)}, "exceeds outer diameter"),
        ({"outer_diameter": quantity(700.0)}, "outer diameter exceeds the inner surface radius"),
        ({"thickness": quantity(0.0)}, "camera_window_parameters.thickness must be positive"),
        ({"flange_offset": quantity(900.0)}, "distance budget"),
    ],
)
def test_camera_window_invalid_geometry_is_rejected(changes, message):
    with pytest.raises(ModelError, match=message):
        build(window_records(**changes), camera_window="sphere")


@pytest.mark.parametrize(("unit", "factor"), [("mm", 10.0), ("m", 0.01)])
def test_camera_window_lengths_in_mm_or_m_match_cm(unit, factor):
    cm_values = {
        "radius_of_curvature": 350.0,
        "thickness": 0.5,
        "aperture_diameter": 235.15,
        "outer_diameter": 250.34,
        "flange_offset": 2.0,
    }
    reference = build(window_records(), camera_window="sphere")["optics"]["camera_window"]
    changes = {key: quantity(value * factor, unit) for key, value in cm_values.items()}
    window = build(window_records(**changes), camera_window="sphere")["optics"]["camera_window"]
    for key in (
        "radius_of_curvature_m",
        "thickness_m",
        "aperture_radius_m",
        "outer_radius_m",
        "outer_apex_z_m",
    ):
        assert window[key] == pytest.approx(reference[key], rel=1e-12)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"thickness": 0.5}, "camera_window_parameters.thickness requires value and unit"),
        (
            {"flange_offset": 2.0},
            "camera_window_parameters.flange_offset requires value and unit",
        ),
        (
            {"thickness": quantity(0.5, "deg")},
            "camera_window_parameters.thickness has unsupported length unit 'deg'",
        ),
    ],
)
def test_camera_window_lengths_need_value_and_supported_unit(changes, message):
    with pytest.raises(ModelError, match=message):
        build(window_records(**changes), camera_window="sphere")


def test_camera_window_must_fit_between_mirrors_and_focal_surface():
    with pytest.raises(ModelError, match="cross the focal surface"):
        build(
            window_records(shape="flat", radius_of_curvature=None, flange_offset=quantity(0.0)),
            camera_window="sphere",
        )


@pytest.mark.parametrize("offset_cm", [0.0, 0.3])
def test_spherical_window_inner_edge_must_stay_in_front_of_focal_surface(offset_cm):
    # The outer edge is clear of the focal plane here; the inner edge (0.5 cm glass, sagging
    # further than the outer surface) would cross it.
    with pytest.raises(ModelError, match="cross the focal surface"):
        build(window_records(flange_offset=quantity(offset_cm)), camera_window="sphere")


@pytest.mark.parametrize(
    ("table", "column", "value"),
    [
        ("camera_window_refractive_index", "refractive_index", "1.5"),
        ("camera_window_transmittance", "transmittance", "0.91"),
    ],
)
def test_camera_window_tables_must_not_vary_with_incidence_angle(table, column, value):
    records, files = window_records()
    files[table] = (
        f"# %ECSV 1.0\n# ---\nwavelength incidence_angle {column}\n"
        f"400 0 {value}\n400 30 {value}\n700 0 {value}\n700 30 {value}\n"
    )
    with pytest.raises(ModelError, match="must not vary with incidence angle"):
        build((records, files), camera_window="sphere")


@pytest.mark.parametrize(
    "missing",
    ["camera_window_refractive_index", "camera_window_transmittance"],
)
def test_camera_window_requires_response_tables(missing):
    records, files = window_records()
    records.pop(missing)
    files.pop(missing)
    with pytest.raises(ModelError, match=f"requires {missing} table"):
        build((records, files), camera_window="sphere")


def test_camera_window_is_supported_for_dual_mirror_telescopes():
    window, files = window_records()
    window_changes = {name: window[name] for name in window if name.startswith("camera_window")}
    records, _ = dual(**window_changes)
    model = build((records, files), zenith_deg=20.0, camera_window="sphere")
    assert model["optics"]["camera_window"]["axis_direction"] == "negative_z"


def test_camera_window_tables_need_window_parameters():
    records, files = window_records()
    records.pop("camera_window_parameters")
    with pytest.raises(ModelError, match="without camera_window_parameters"):
        build((records, files))


def test_dual_mirror_window_in_flat_mode_compiles_without_tracing_it():
    window, files = window_records()
    window_changes = {name: window[name] for name in window if name.startswith("camera_window")}
    records, _ = dual(**window_changes)
    model = build((records, files), zenith_deg=20.0, camera_window="flat")
    assert "camera_window" not in model["optics"]
    assert model["provenance"]["camera_window"] == "flat"


def test_camera_window_records_need_an_explicit_treatment():
    with pytest.raises(ModelError, match="choose its treatment"):
        build(window_records())
    with pytest.raises(ModelError, match="must be one of"):
        build(window_records(), camera_window="curved")


def test_flat_window_approximation_does_not_trace_the_window():
    records, files = window_records()
    records["camera_filter"] = record("camera_filter", "some_filter.ecsv", file=True)
    model = build((records, files), camera_window="flat")
    assert "camera_window" not in model["optics"]
    assert model["provenance"]["camera_window"] == "flat"
    # The window records are reported (their versions in the provenance), never dropped silently.
    assert "camera_window_parameters" in model["provenance"]["parameters"]
    assert any("flat-window approximation" in note for note in model["notes"])
    # Same optics as the model without the window records.
    bare = build(segmented())
    assert model["optics"] == bare["optics"]


@pytest.mark.parametrize("name", ["camera_window_refractive_index", "camera_window_transmittance"])
def test_flat_window_validates_and_records_tables(name):
    records, files = window_records()
    model = build((records, files), camera_window="flat")
    assert name in model["provenance"]["files_sha256"]
    files[name] = "not a valid response table"
    with pytest.raises(ModelError):
        build((records, files), camera_window="flat")


def test_sphere_mode_needs_window_records():
    with pytest.raises(ModelError, match="needs camera_window_parameters"):
        build(segmented(), camera_window="sphere")
    # Flat mode without a window is the plain model (same hash).
    assert build(segmented(), camera_window="flat")["sha256"] == build(segmented())["sha256"]


@pytest.mark.parametrize("value", ["some_filter.ecsv", "camera_filter-1.0.0.ecsv"])
def test_traced_window_with_camera_filter_is_an_error(value):
    records, files = window_records()
    records["camera_filter"] = record("camera_filter", value, file=True)
    with pytest.raises(ModelError, match="counted twice"):
        build((records, files), camera_window="sphere")


@pytest.mark.parametrize("value", ["none", "None", ""])
def test_traced_window_with_camera_filter_none_compiles(value):
    records, files = window_records()
    records["camera_filter"] = record("camera_filter", value, file=True)
    model = build((records, files), camera_window="sphere")
    assert "camera_window" in model["optics"]
    assert model["provenance"]["camera_window"] == "sphere"


def test_no_camera_window_preserves_model_hash():
    # Without window parameters the model is the one of the compiler on main (hash of this
    # fixture since main e3ec3fe, which changed how test fixtures compile; production models kept
    # their hashes there). Re-pinned when "format": "obdeect.optical-model.v2" became "schema" and
    # "schema_version": with the old header the document still hashes to 3d8036d2...f6d6d.
    model = build(segmented())
    assert "camera_window" not in model["optics"]
    assert model["sha256"] == "53140186d44fa4de85621199e290747e4497329e5cca4cb0ac4d38dfbed2901c"


def test_random_errors_follow_the_seed():
    errors = {
        "mirror_align_random_horizontal": record(
            "mirror_align_random_horizontal", [0.01, 20.0, 0.0, 0.0], ["deg", "deg", "null", "null"]
        ),
        "random_focal_length": record("random_focal_length", [5.0, 0.0], ["cm", "cm"]),
    }
    first = build(segmented(**errors), configuration_seed=7)
    assert first == build(segmented(**errors), configuration_seed=7)
    other = build(segmented(**errors), configuration_seed=8)
    assert first["sha256"] != other["sha256"]
    normals = [f["normal"] for f in first["optics"]["primary"]["facets"]]
    assert normals != [f["normal"] for f in other["optics"]["primary"]["facets"]]
    assert first["provenance"]["configuration_seed"] == 7
    assert first["sha256"] == model_hash(first)


def test_focus_offset_zenith_terms_need_both_components():
    def plane(values, zenith=60.0):
        focus = record("focus_offset", values, ["cm", "deg", "cm", "cm"])
        return build(segmented(focus_offset=focus), zenith_deg=zenith)["optics"]["focal_surface"][
            "plane_z_m"
        ]

    assert plane([2.0, 20.0, 0.0, 0.0]) == pytest.approx(8.52)
    with pytest.raises(ModelError, match="zenith"):  # Both zenith terms are required.
        plane([2.0, 20.0, 3.0, 0.0])
    expected = 8.52 + 0.01 * (
        3.0 * (math.cos(math.radians(60)) - math.cos(math.radians(20)))
        + 4.0 * (math.sin(math.radians(60)) - math.sin(math.radians(20)))
    )
    assert plane([2.0, 20.0, 3.0, 4.0]) == pytest.approx(expected)
    with pytest.raises(ModelError, match="zenith"):
        plane([2.0, 20.0, 3.0, 4.0], zenith=None)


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
    model = build(segmented(camera_transmission=record("camera_transmission", 0.8)))
    assert model["optics"]["camera_transmission"] == pytest.approx(0.8)
    assert any("camera_transmission is applied by the trace" in n for n in model["notes"])
    assert model["provenance"]["parameters"]["camera_transmission"] == "1.0.0"


def test_camera_transmission_of_one_or_absent_is_not_written():
    for records in (segmented(camera_transmission=record("camera_transmission", 1.0)), segmented()):
        model = build(records)
        assert "camera_transmission" not in model["optics"]
        assert not any("camera_transmission" in note for note in model["notes"])


@pytest.mark.parametrize("value", [0.0, 1.2, -0.1])
def test_camera_transmission_outside_the_unit_interval_is_rejected(value):
    with pytest.raises(ModelError, match=r"camera_transmission .* outside \(0, 1\]"):
        build(segmented(camera_transmission=record("camera_transmission", value)))


def test_structure_replaces_the_telescope_transmission():
    model = build(segmented(telescope_structure=STRUCTURE))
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
        build(segmented(telescope_structure=STRUCTURE.replace(old, new)))


def test_convex_hull():
    cube = [[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    planes = convex_hull(cube)
    assert len(planes) == 6
    for nx, ny, nz, d in planes:
        assert max(nx * x + ny * y + nz * z for x, y, z in cube) == pytest.approx(d)
    with pytest.raises(ModelError, match="coplanar"):
        convex_hull([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])


# Hash of segmented(telescope_structure=STRUCTURE), compiled with the original cubic convex_hull
# (obdeect commit 614c9c9, before the faster hull of issue #84). The hull planes are part of the
# hashed model, so the faster hull must give the same planes in the same order. Re-pinned when
# "format": "obdeect.optical-model.v2" became "schema" and "schema_version": with the old header
# the document still hashes to e43f4dac...62a7f9.
STRUCTURE_MODEL_HASH = "f1f0f55ee36ef77b8a2a80367017e1989ca5bb92a8ce055139c03929c1013744"


def test_structure_model_hash_is_the_original_hull_hash():
    model = build(segmented(telescope_structure=STRUCTURE))
    assert model["sha256"] == STRUCTURE_MODEL_HASH
    assert model_hash(model) == STRUCTURE_MODEL_HASH


def test_response_grid():
    table = {
        "x": [300.0, 400.0],
        "y": [],
        "values": [0.5, 0.9],
        "interpolation": {"boundary": "clamp", "scheme": 1},
    }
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
    single_unit = dict(dual()[0]["primary_mirror_parameters"], unit="cm")
    same = build(dual(primary_mirror_parameters=single_unit), zenith_deg=20.0)["optics"]
    assert same["primary"] == optics["primary"]


def test_secondary_below_the_primary_is_mirrored_in_front_of_it():
    # sim_telarray (common/sim_config.c): "Secondary must always be in front of primary mirror".
    records, files = dual()
    parameters = dict(records["secondary_mirror_parameters"])
    parameters["value"] = [-parameters["value"][0], *parameters["value"][1:]]
    flipped = build(dual(secondary_mirror_parameters=parameters), zenith_deg=20.0)["optics"]
    assert flipped["secondary"] == build((records, files), zenith_deg=20.0)["optics"]["secondary"]


def _mirror_radii(focal_cm: float, extra=None, scale=None) -> np.ndarray:
    """Radii of curvature of the facets of `segmented` with the given mirror-list focal length."""
    records, files = segmented(**(extra or {}))
    files["mirror_list"] = files["mirror_list"].replace("100.0  0.0  0", f"100.0  {focal_cm}  0")
    if scale is not None:
        records["mirror_f_scale"] = scale
    facets = build((records, files))["optics"]["primary"]["facets"]
    return np.array([f["radius_of_curvature_m"] for f in facets])


def test_mirror_f_scale_scales_every_facet_focal_length_with_a_mirror_list():
    # Deliberately unlike sim_telarray, which ignores the scale for mirrors from a mirror list.
    scale = record("mirror_f_scale", 1.1)
    assert (
        _mirror_radii(0.0, scale=record("mirror_f_scale", 1.0)).tolist()
        == _mirror_radii(0.0).tolist()
    )
    # List value 0 with the geometric distance to the focus.
    assert _mirror_radii(0.0, scale=scale) == pytest.approx(1.1 * _mirror_radii(0.0))
    # List value 0 with the mirror_focal_length fallback.
    fallback = {"mirror_focal_length": record("mirror_focal_length", 750.0, "cm")}
    assert _mirror_radii(0.0, fallback) == pytest.approx(15.0)
    assert _mirror_radii(0.0, fallback, scale) == pytest.approx(1.1 * 15.0)
    # List value > 0 (no random error).
    assert _mirror_radii(900.0, scale=scale) == pytest.approx(1.1 * 18.0)
    # List value < 0: the scale applies to the nominal value, the random error stays absolute.
    random_f = {"random_focal_length": record("random_focal_length", [5.0, 0.0], ["cm", "cm"])}
    plain = _mirror_radii(-900.0, random_f)
    assert np.ptp(plain) > 0.0
    assert _mirror_radii(-900.0, random_f, scale) - plain == pytest.approx(2 * 0.1 * 9.0)


def test_mirror_f_scale_per_mirror_and_invalid_values():
    base = _mirror_radii(900.0)
    scales = [1.0, 1.1, 0.9, 1.0, 1.0, 1.0, 1.0]
    scaled = _mirror_radii(900.0, scale=record("mirror_f_scale", scales))
    assert scaled == pytest.approx(base * np.array(scales))
    with pytest.raises(ModelError, match="mirror_f_scale"):
        _mirror_radii(900.0, scale=record("mirror_f_scale", [1.1, 1.0]))
    with pytest.raises(ModelError, match="mirror_f_scale"):
        _mirror_radii(900.0, scale=record("mirror_f_scale", 0.0))


def test_secondary_baffle_wall_thickness_or_outer_radius():
    def baffle(values):
        optics = build(
            dual(secondary_mirror_baffle=record("secondary_mirror_baffle", values, "cm"))
        )
        return optics["optics"]["obscurers"][-1]

    wall = baffle([294.8, 273.6, 97.0, 10.0, 0.0])
    assert wall["thickness_m"] == pytest.approx(0.10)
    assert wall["start_radius_m"] == wall["end_radius_m"] == pytest.approx(0.97)
    # A fourth value not below R1 is the outer radius.
    assert baffle([294.8, 273.6, 97.0, 107.0, 0.0])["thickness_m"] == pytest.approx(0.10)
    cone = baffle([294.8, 273.6, 97.0, 5.0, 90.0])
    assert cone["end_radius_m"] == pytest.approx(0.90) and cone["thickness_m"] == pytest.approx(
        0.05
    )


def test_secondary_reflects_like_the_primary_without_its_own_table():
    table = "wavelength reflectivity\n300 0.8\n500 0.9\n"
    reflectivity = record("mirror_reflectivity", "ref.dat", file=True)
    records, _ = dual(mirror_reflectivity=reflectivity)
    files = {"mirror_reflectivity": table}
    for secondary in (None, record("secondary_mirror_reflectivity", "same", file=True)):
        if secondary:
            records["secondary_mirror_reflectivity"] = secondary
        optics = build((records, files), zenith_deg=20.0)["optics"]
        assert optics["secondary"]["reflectivity"] == optics["primary"]["reflectivity"]
        assert optics["primary"]["reflectivity"]["values"][100] == [pytest.approx(0.85)]


def test_degradation_maps_accept_filename_options():
    spatial_map = "#@RPOL@ 2\n 0 100\n0 1 0.9\n50 0.8 0.7\n"
    primary_record = record("primary_mirror_degraded_map", "map.dat#rpol:clip=1", file=True)
    single_records, files = segmented(primary_mirror_degraded_map=primary_record)
    files["primary_mirror_degraded_map"] = spatial_map
    model = build((single_records, files))
    assert model["optics"]["primary"]["degradation"]["outside"] == "zero"

    primary_record = record("primary_mirror_degraded_map", "map.dat#rpol:clip=1", file=True)
    secondary_record = record("secondary_mirror_degraded_map", "map.dat#rpol:clip=1", file=True)
    dual_records, files = dual(
        primary_mirror_degraded_map=primary_record,
        secondary_mirror_degraded_map=secondary_record,
    )
    files["primary_mirror_degraded_map"] = spatial_map
    files["secondary_mirror_degraded_map"] = spatial_map
    optics = build((dual_records, files), zenith_deg=20.0)["optics"]
    assert optics["primary"]["degradation"]["outside"] == "zero"
    assert optics["secondary"]["degradation"]["outside"] == "zero"


def test_rejected_models():
    with pytest.raises(ModelError, match="mirror_class 1"):
        build(segmented(mirror_class=record("mirror_class", 1)))
    with pytest.raises(ModelError, match="missing parameter focal_length"):
        build(segmented(focal_length=None))
    with pytest.raises(ModelError, match="seed"):
        build(segmented(), configuration_seed=-1)
