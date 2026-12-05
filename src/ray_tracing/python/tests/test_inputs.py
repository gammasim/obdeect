"""Inputs are used or rejected, never dropped: the explicit rules of the importer, the bounds of the
star-light disk, the convex hull of structure elements, the PSF summary and the CLI errors."""

import itertools
import math
import random

import numpy as np
import pytest
from obdeect.ray_tracing.bounds import circumradius, obscurer_top_z_m, optics_top_z_m
from obdeect.ray_tracing.cli import main
from obdeect.ray_tracing.compile import optical_model_from_records
from obdeect.ray_tracing.errors import ModelError
from obdeect.ray_tracing.importers import hull as hull_module
from obdeect.ray_tracing.importers.hull import convex_hull_exhaustive, convex_hull_incremental
from obdeect.ray_tracing.importers.sim_telarray import (
    TableImportError,
    parse_rpol_table,
    read_mirror_list,
    read_response,
    read_segmentation,
)
from obdeect.ray_tracing.importers.simulation_models import (
    _in_range,
    compile_model,
    convex_hull,
)
from obdeect.ray_tracing.model import DETECTED
from obdeect.ray_tracing.psf import containment, summary
from telescopes import MIRROR_LIST, dual, record, segmented


def build(records_files, **options):
    records, files = records_files
    options.setdefault("configuration_seed", 1)
    options.setdefault("propagation_group_index", 1.0)
    return compile_model(records, files.__getitem__, **options)


def test_transmission_method_zero_has_no_amplitude():
    zero = record("telescope_transmission", [0.9, 0, 0.1, 5.0, 2.0, 0.0])
    with pytest.raises(ModelError, match="method 0"):
        build(segmented(telescope_transmission=zero))
    no_amplitude = record("telescope_transmission", [0.9, 0, 0.0, 5.0, 2.0, 0.0])
    assert build(segmented(telescope_transmission=no_amplitude))["optics"]["telescope_transmission"]


def test_dual_mirror_outer_power_is_used_or_rejected():
    outer = record("telescope_transmission", [0.9, 1, 0.1, 5.0, 2.0, 0.5])
    with pytest.raises(ModelError, match="outer power"):
        build(dual(telescope_transmission=outer))
    unit = record("telescope_transmission", [0.9, 1, 0.1, 5.0, 2.0, 1.0])
    assert build(dual(telescope_transmission=unit))["optics"]["telescope_transmission"]


def test_negative_shadow_offset_is_rejected_and_zero_selects_the_automatic_position():
    diameter = record("secondary_mirror_shadow_diameter", 20.0, "cm")
    with pytest.raises(ModelError, match="must not be negative"):
        build(
            dual(
                secondary_mirror_shadow_diameter=diameter,
                secondary_mirror_shadow_offset=record("secondary_mirror_shadow_offset", -5.0, "cm"),
            )
        )
    automatic = build(
        dual(
            secondary_mirror_shadow_diameter=diameter,
            secondary_mirror_shadow_offset=record("secondary_mirror_shadow_offset", 0.0, "cm"),
        )
    )
    assert automatic["optics"]["obscurers"][0]["name"] == "secondary-shadow"


def test_parameters_without_a_no_op_default_are_required():
    with pytest.raises(ModelError, match="missing parameter camera_body_shape"):
        build(segmented(camera_body_shape=None))
    with pytest.raises(ModelError, match="missing parameter mirror_class"):
        build(segmented(mirror_class=None))
    with pytest.raises(ModelError, match="dish_shape_length must be positive"):
        build(segmented(dish_shape_length=record("dish_shape_length", 0.0, "cm")))


def test_focus_offset_with_one_zenith_term_is_rejected():
    focus = record("focus_offset", [2.0, 20.0, 3.0, 0.0], ["cm", "deg", "cm", "cm"])
    with pytest.raises(ModelError, match="zenith"):
        build(segmented(focus_offset=focus), zenith_deg=60.0)


def test_provenance_cannot_overwrite_the_compilers_keys():
    records_files = segmented()
    records, files = records_files
    with pytest.raises(ModelError, match="written by the compiler"):
        compile_model(
            records,
            files.__getitem__,
            configuration_seed=1,
            propagation_group_index=1.0,
            provenance={"zenith_deg": 3.0, "model": "x"},
        )


def test_propagation_group_index_has_no_default():
    records, files = segmented()
    with pytest.raises(TypeError):
        # Deliberately without propagation_group_index: the call must fail.
        compile_model(records, files.__getitem__, configuration_seed=1)


def test_from_records_without_group_index_warns_and_keeps_the_former_value():
    # Callers written before the argument existed (simtools) still compile, with a warning, to
    # exactly the model of an explicit 1.0.
    records, files = segmented()
    with pytest.warns(DeprecationWarning, match="propagation_group_index"):
        implicit = optical_model_from_records(records, files.__getitem__, configuration_seed=1)
    explicit = optical_model_from_records(
        records, files.__getitem__, configuration_seed=1, propagation_group_index=1.0
    )
    assert implicit.sha256 == explicit.sha256


def test_star_start_height_is_above_every_optical_element():
    for records_files in (segmented(), dual()):
        document = build(records_files)
        optics = document["optics"]
        start = document["sampling"]["start_z_m"]
        # The bound (without its interpolation margin) and every obscurer lie 1 m below the start.
        assert start >= optics_top_z_m(optics, margin=False) + 1.0 - 1e-12
        assert all(start >= obscurer_top_z_m(o) + 1.0 - 1e-12 for o in optics["obscurers"])


def test_star_start_height_keeps_the_old_heights_as_a_floor():
    # The start is never below the vertex heights used before (a vertex may lie above the rim).
    document = build(dual())
    vertex = document["optics"]["secondary"]["asphere"]["vertex_z_m"]
    assert document["sampling"]["start_z_m"] >= vertex + 1.0


def test_reflectivity_rounding_is_clamped_and_overshoot_is_rejected():
    assert _in_range(1.0 + 1e-12) == 1.0
    assert _in_range(-1e-12) == 0.0
    assert _in_range(0.25) == 0.25
    with pytest.raises(ModelError, match="outside"):
        _in_range(1.01)


def reference_hull(vertices):
    """The face planes of the convex hull by testing every triple against every vertex (O(n^4)).

    This is the original cubic algorithm: a triple whose vertices all lie on a plane found before
    is skipped, and a plane is dropped when an earlier plane has the same normal and offset.
    """

    def sub(a, b):
        return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]

    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    scale = max(math.dist(a, b) for a in vertices for b in vertices)
    tolerance = 1e-9 * scale
    planes = []
    for i, j, k in itertools.combinations(range(len(vertices)), 3):
        a, b, c = vertices[i], vertices[j], vertices[k]
        if any(
            all(abs(dot(plane[:3], vertices[v]) - plane[3]) <= tolerance for v in (i, j, k))
            for plane in planes
        ):
            continue
        e, f = sub(b, a), sub(c, a)
        normal = [
            e[1] * f[2] - e[2] * f[1],
            e[2] * f[0] - e[0] * f[2],
            e[0] * f[1] - e[1] * f[0],
        ]
        length = math.sqrt(dot(normal, normal))
        if length <= 1e-12 * scale * scale:
            continue
        normal = [v / length for v in normal]
        offset = dot(normal, a)
        sides = [dot(normal, v) - offset for v in vertices]
        if all(s <= tolerance for s in sides):
            plane = [*normal, offset]
        elif all(s >= -tolerance for s in sides):
            plane = [-normal[0], -normal[1], -normal[2], -offset]
        else:
            continue
        if not any(
            dot(plane[:3], q[:3]) > 1 - 1e-12 and abs(plane[3] - q[3]) <= tolerance for q in planes
        ):
            planes.append(plane)
    return planes


def _on_sphere(count, seed):
    generator = random.Random(seed)
    points = []
    while len(points) < count:
        v = [generator.gauss(0.0, 1.0) for _ in range(3)]
        norm = math.sqrt(sum(x * x for x in v))
        points.append([x / norm for x in v])
    return points


def hull_cases():
    """Vertex sets for the hull tests: faces, edges, duplicates, tilts and near-coplanar noise."""
    cube = [[x, y, z] for x, y, z in itertools.product((0.0, 1.0), repeat=3)]
    grid = [[float(x), float(y), 0.0] for x, y in itertools.product(range(3), repeat=2)]
    grid += [[1.0, 1.0, 2.0], [0.5, 0.5, 3.0]]
    prism = [[x, y, z] for x, y in [(0.0, 0.0), (2.0, 0.0), (1.0, 1.5)] for z in (0.0, 3.0)]
    base = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
    frustum = [[x, y, 0.0] for x, y in base] + [[0.5 * x, 0.5 * y, 2.0] for x, y in base]
    rotation = np.array([[0.8, -0.6, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, 1.0]])
    tilted = [(rotation @ np.array(p)).tolist() for p in itertools.product((-1.0, 1.0), repeat=3)]
    cases = {
        "cube": cube,
        "grid": grid,
        "prism": prism,
        "prism-with-face-points": prism + [[1.0, 0.5, 1.5], [1.0, 0.0, 1.5]],
        "frustum": frustum,
        "frustum-with-inside-points": frustum + [[0.0, 0.0, 1.0], [0.5, 0.0, 0.0]],
        "tilted-box": tilted,
        "tilted-box-with-face-points": tilted
        + [
            (0.5 * (np.array(a) + np.array(b))).tolist()
            for a, b in [(tilted[0], tilted[7]), (tilted[1], tilted[6])]
        ],
        "cube-with-face-and-edge-points": cube
        + [[0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [1.0, 0.25, 0.75], [0.5, 0.0, 0.0], [1.0, 0.5, 1.0]],
        "cube-with-duplicates": cube + cube[:3],
        "tetrahedron-with-inside-point": [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.1, 0.1, 0.1],
        ],
        "sphere-12": _on_sphere(12, 1),
        "sphere-30": _on_sphere(30, 2),
    }
    for count in (4, 5, 7, 12, 20, 40):
        for seed in (1, 2, 3):
            generator = random.Random(100 * count + seed)
            cases[f"cloud-{count}-{seed}"] = [
                [generator.uniform(-1.0, 1.0) for _ in range(3)] for _ in range(count)
            ]
    for eps in (1e-12, 1e-11, 1e-10):
        generator = random.Random(int(-math.log10(eps)))
        noisy = [[x, y, z + eps * generator.uniform(-1, 1) * (z == 1.0)] for x, y, z in cube]
        cases[f"cube-top-noise-{eps:g}"] = noisy + [[0.5, 0.5, 1.0], [0.25, 0.25, 1.0]]
        square = [
            [x + eps * generator.uniform(-1, 1), y, eps * generator.uniform(-1, 1)]
            for x, y in itertools.product((0.0, 1.0, 2.0), repeat=2)
        ]
        cases[f"flat-square-noise-{eps:g}"] = square + [[1.0, 0.5, 1.0]]
    return cases


HULL_CASES = hull_cases()


ALGORITHMS = [convex_hull, convex_hull_exhaustive, convex_hull_incremental]


@pytest.mark.parametrize("hull", ALGORITHMS)
@pytest.mark.parametrize("name", sorted(HULL_CASES))
def test_convex_hull_is_the_reference_hull_in_the_same_order(hull, name):
    vertices = HULL_CASES[name]
    assert hull(vertices) == reference_hull(vertices)


@pytest.mark.parametrize("hull", ALGORITHMS)
@pytest.mark.parametrize("seed", range(4))
def test_shuffled_vertices_give_the_reference_hull_of_that_order(hull, seed):
    vertices = list(HULL_CASES["cube-with-face-and-edge-points"])
    random.Random(seed).shuffle(vertices)
    assert hull(vertices) == reference_hull(vertices)
    vertices = list(HULL_CASES["tilted-box-with-face-points"])
    random.Random(seed).shuffle(vertices)
    assert hull(vertices) == reference_hull(vertices)


@pytest.mark.parametrize("hull", ALGORITHMS)
@pytest.mark.parametrize("vertices", [[], [[0.0, 0.0, 0.0]], [[0.0] * 3, [1.0, 0, 0], [0, 1.0, 0]]])
def test_fewer_than_four_vertices_have_no_volume(hull, vertices):
    with pytest.raises(ModelError, match="no volume"):
        hull(vertices)


def test_many_coplanar_vertices_per_face_give_few_candidates():
    # A cube with a 7 x 7 grid of vertices on every face: 7**3 - 5**3 = 218 vertices, 49 or more on
    # each face. All triples of a face would be tens of thousands.
    grid = [float(v) / 6 for v in range(7)]
    vertices = [
        [x, y, z]
        for x, y, z in itertools.product(grid, repeat=3)
        if 0.0 in (x, y, z) or 1.0 in (x, y, z)
    ]
    points = np.array(vertices)
    surface = hull_module._surface_triangles(points, 1e-9 * math.sqrt(3.0))
    triples = hull_module._face_triples(vertices, points, surface, 1e-9 * math.sqrt(3.0), 1e-12 * 3)
    assert len(triples) < 100
    assert convex_hull_incremental(vertices) == convex_hull_exhaustive(vertices)
    assert len(convex_hull_incremental(vertices)) == 6


def test_convex_hull_switches_algorithm_at_the_limit(monkeypatch):
    calls = []
    monkeypatch.setattr(hull_module, "convex_hull_exhaustive", lambda v: calls.append("e"))
    monkeypatch.setattr(hull_module, "convex_hull_incremental", lambda v: calls.append("i"))
    n = hull_module.EXHAUSTIVE_LIMIT
    hull_module.convex_hull(_on_sphere(n, 1))
    hull_module.convex_hull(_on_sphere(n + 1, 1))
    assert calls == ["e", "i"]


def test_convex_hull_of_hundreds_of_vertices_is_a_valid_hull():
    sphere = _on_sphere(300, 5)
    planes = convex_hull(sphere)
    # Points in general position on a sphere: every triangle of the hull is a face.
    assert len(planes) == 2 * len(sphere) - 4
    normals = np.array([p[:3] for p in planes])
    offsets = np.array([p[3] for p in planes])
    points = np.array(sphere)
    assert np.all(points @ normals.T - offsets <= 2e-9)

    generator = random.Random(6)
    cube = [[x, y, z] for x, y, z in itertools.product((-1.0, 1.0), repeat=3)]
    interior = [[generator.uniform(-0.9, 0.9) for _ in range(3)] for _ in range(292)]
    planes = convex_hull(cube + interior)
    assert len(planes) == 6
    assert all(sum(abs(c) > 1e-12 for c in p[:3]) == 1 for p in planes)  # axis-aligned faces


# The hull of these vertices has two nearly identical planes that differ in offset by more than
# the tolerance (noise at the tolerance scale). The original implementation keeps both; the
# candidate triples of the faster hull do not reach the triple that defines the second one.
# Input and expected planes are the output of the original cubic convex_hull (commit 614c9c9).
KNOWN_DEVIATION_POINTS = [
    [-3.8417262305429925e-09, 6.511146965243979e-09, 9.642076313453003e-09],
    [0.9999999912743778, 2.0000000045319157, -7.420722266160749e-09],
    [1.9999999918429865, 3.9999999951645884, 5.331400665144782e-09],
    [3.0000000017679613, 6.000000008017295, 8.918815479190441e-09],
    [2.1649527157708484, 2.610328122995378, 0.26926919142841926],
    [1.979081713799917, 0.718880212052577, 2.337026828470909],
    [2.580843484022837, 2.000190732968339, 2.474910374866751],
    [1.156885921707717, 2.628803998037675, 1.8806488826053498],
]

KNOWN_DEVIATION_ORIGINAL = [
    [0.2955846883056405, -0.14779235162933974, -0.9438151899811356, -1.1198191259802554e-08],
    [-0.8919279059313544, 0.4459639505916344, -0.07470452057011918, 5.609972967175694e-09],
    [0.7141526890226298, -0.5472841681650377, -0.43642407820564816, -1.0515061035792151e-08],
    [-0.729852257650596, -0.15510338799423729, 0.6657767050858999, 8.213461406757121e-09],
    [-0.8919279037501862, 0.44596395469373784, -0.07470452212363281, 1.5995348111151422e-08],
    [0.29558468201580224, -0.1477923377991827, -0.9438151941166604, 1.0172284615365252e-08],
    [0.9364675154354465, -0.25022486338617933, -0.24579688825843538, 1.3080533634465583],
    [-0.11564413052866791, 0.5313811899042713, 0.8392022796025933, 2.8413547593800996],
    [0.8817983187482306, -0.384785783243988, -0.2727116170354769, 0.8312016769932848],
    [-0.35846651555895276, 0.06816055504904282, 0.9310509631370506, 1.515455827839947],
]


def test_noise_at_the_tolerance_scale_gives_the_original_planes():
    assert convex_hull(KNOWN_DEVIATION_POINTS) == KNOWN_DEVIATION_ORIGINAL


@pytest.mark.xfail(
    strict=True,
    reason="noise at the tolerance scale: a triple outside the candidate set defines a plane",
)
def test_incremental_hull_does_not_resolve_noise_at_the_tolerance_scale():
    assert convex_hull_incremental(KNOWN_DEVIATION_POINTS) == KNOWN_DEVIATION_ORIGINAL


def test_mirror_list_panel_ids_are_labels_and_other_columns_are_rejected():
    facets = read_mirror_list(MIRROR_LIST + "10 20 30 -1500 1 -40 7\n")
    assert facets[-1]["panel_id"] == 7
    assert facets[0]["panel_id"] is None
    for line, message in (
        ("10 20 30 -1500 1 -40 7.5\n", "panel id must be an integer"),
        ("10 20 30 -1500 1 -40 7 9\n", "expected 6 or 7 columns"),
        ("10 20 30 -1500 1\n", "expected 6 or 7 columns"),
    ):
        with pytest.raises(ModelError, match=message):
            read_mirror_list(MIRROR_LIST + line)


def test_ring_segments_have_consecutive_ids():
    segments = read_segmentation("ring 3 100 200 120 0 2\n")
    assert [s["id"] for s in segments] == [0, 1, 2]


def test_empty_response_file_is_a_model_error():
    with pytest.raises(ModelError, match="is empty"):
        read_response("\n  \n", "mirror_reflectivity")


def test_rpol_options_are_used_or_rejected():
    table = "#@RPOL@ 2 scheme=2\n0 45\n100 0.5 0.6\n200 0.4 0.3\n"
    with pytest.raises(TableImportError, match="bilinear"):
        parse_rpol_table(table)
    assert parse_rpol_table("#@RPOL@ 2 scheme=1\n0 45\n100 0.5 0.6\n200 0.4 0.3\n")["x"] == [
        100.0,
        200.0,
    ]
    with pytest.raises(TableImportError, match="must not be zero"):
        parse_rpol_table("#@RPOL@ 1 xscale=0\n1 0.5\n2 0.6\n")
    with pytest.raises(TableImportError, match="unsupported RPOL option"):
        parse_rpol_table("#@RPOL@ 1 zxmax=5\n1 0.5\n2 0.6\n")
    assert parse_rpol_table("#@RPOL@ 1 zxmin=0 verbose\n1 0.5\n2 0.6\n")["x"] == [1.0, 2.0]


def test_structure_corners_need_every_coordinate():
    structure = """# %ECSV 1.0
# ---
# coordinate_frame: primary_mirror_frame
# datatype:
# - {name: id, datatype: string}
# - {name: group, datatype: string}
# - {name: shape, datatype: string}
# - {name: diameter, unit: m, datatype: float64}
# - {name: x1, unit: m, datatype: float64}
# - {name: z1, unit: m, datatype: float64}
# - {name: x2, unit: m, datatype: float64}
# - {name: z2, unit: m, datatype: float64}
id group shape diameter x1 z1 x2 z2
mast structure cylinder 0.2 0 0 1 2
"""
    with pytest.raises(ModelError, match="lacks the columns y1, y2"):
        build(segmented(telescope_structure=structure))


def test_hull_planes_of_a_cube_bound_it():
    planes = convex_hull([[x, y, z] for x, y, z in itertools.product((0.0, 1.0), repeat=3)])
    assert len(planes) == 6
    assert all(abs(math.hypot(p[0], p[1], p[2]) - 1.0) < 1e-12 for p in planes)


def test_containment_needs_positive_weight_and_a_valid_fraction():
    x = np.array([0.0, 1.0, 2.0])
    with pytest.raises(ValueError, match="sum to zero"):
        containment(x, x, np.zeros(3))
    with pytest.raises(ValueError, match="fraction"):
        containment(x, x, fraction=1.5)
    assert containment(x, x)["radius_m"] >= 0.0


def test_detected_only_summary_needs_the_sample_size_and_reports_zero_weight():
    arrivals = {
        "status": np.array([DETECTED]),
        "weight": np.array([0.5]),
        "position_m": np.zeros((1, 3)),
        "index": np.array([3]),
    }
    with pytest.raises(ValueError, match="sampled"):
        summary(arrivals, 2.0)
    result = summary(arrivals, 2.0, sampled=10)
    assert result["photons"] == 10
    assert result["effective_area_m2"] == pytest.approx(0.5 / 10 * 2.0)
    zero = {k: v for k, v in arrivals.items() if k != "index"} | {"weight": np.zeros(1)}
    no_psf = summary(zero, 2.0)
    assert "radius_m" not in no_psf and "d80_m" not in no_psf
    assert no_psf["detected_weight"] == 0.0


def test_plate_outline_follows_its_orientation():
    plot = pytest.importorskip("obdeect.ray_tracing.plot")
    square = np.array([[1.0, 0.0], [0.0, 1.0]])
    points = plot._in_plane(square, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0])
    assert points[0] == pytest.approx([0.0, 1.0, 0.0])
    assert points[1] == pytest.approx([-1.0, 0.0, 0.0])


def test_circumradius_rejects_unknown_apertures():
    assert circumradius("square", 2.0) == pytest.approx(math.sqrt(2.0))
    with pytest.raises(ModelError, match="unknown aperture"):
        circumradius("triangle", 2.0)


def test_model_positions_and_pools():
    from obdeect.ray_tracing.model import _positions

    assert _positions([5, 3], [3, 5, 7]).tolist() == [1, 0]
    with pytest.raises(ModelError, match="not an obscurer"):
        _positions([4], [3, 5, 7])
    records, files = segmented()
    model = optical_model_from_records(
        records, files.__getitem__, configuration_seed=1, propagation_group_index=1.0
    )
    assert model._shared_pool(2) is model._shared_pool(2)
    with pytest.raises(ModelError, match="block_size"):
        next(
            model.trace_emitter_blocks(
                1.0, seed=1, position_m=(0, 0, 0), intensity=([0, 90], [1, 1]), block_size=0
            )
        )


def test_cli_reports_invalid_json_as_an_error(tmp_path, capsys):
    path = tmp_path / "model.json"
    path.write_text("{", encoding="utf-8")
    assert main(["trace", "--model", str(path), "--seed", "1"]) == 1
    assert "error" in capsys.readouterr().err
