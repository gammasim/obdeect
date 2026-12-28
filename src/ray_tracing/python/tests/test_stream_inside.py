"""Sources inside the telescope: trace-stream traces their photons from their own position.

A run with the run key ``source_inside_telescope = 1`` (for example the dish flasher with
``--frame telescope``) has telescope-frame photons at their emission points. They take the direct
path of ``trace(direct=True)``: obscurers of the leg to the focal surface, the camera window and
the camera transmission act; the mirrors and the telescope transmission do not.
"""

import numpy as np
import pytest
from obdeect.ray_tracing import OpticalModel
from obdeect.ray_tracing.compile import optical_model_from_records
from obdeect.ray_tracing.compiler import model_hash
from obdeect.ray_tracing.errors import ModelError
from obdeect.ray_tracing.stream import trace_stream
from telescopes import STRUCTURE, dual, segmented, window_records
from telescopes import record as telescope_record
from test_stream import SEED, camera_photons, efficiency_status_of, read_records, write_stream

INSIDE = "not on the light path (source inside the telescope)"
INSIDE_RUN = {
    "run_number": 3,
    "wavelength_min_nm": 400.0,
    "wavelength_max_nm": 400.0,
    "source_inside_telescope": 1,
}
FOCAL_PLANE_Z_M = 8.5  # focal plane of segmented()


def flasher_photons(count, z_m, *, radius_m=0.3, cx=0.01, cy=-0.02, up=True, seed=4):
    """Telescope-frame photons at height `z_m` within `radius_m` of the axis, all moving along
    (cx, cy, +-cz) (up or down)."""
    rng = np.random.default_rng(seed)
    radius = radius_m * np.sqrt(rng.random(count))
    angle = 2.0 * np.pi * rng.random(count)
    cz = np.sqrt(1.0 - cx * cx - cy * cy) * (1.0 if up else -1.0)
    return {
        "x": (radius * np.cos(angle)).astype(np.float32),
        "y": (radius * np.sin(angle)).astype(np.float32),
        "z": np.full(count, z_m, np.float32),
        "cx": np.full(count, cx, np.float32),
        "cy": np.full(count, cy, np.float32),
        "cz": np.full(count, cz, np.float32),
        "t": np.zeros(count, np.float32),
        "w": np.ones(count, np.float32),
        "wavelength": np.full(count, 400.0, np.float32),
    }


def trace_inside(model, tmp_path, photons, *, name="inside", run=INSIDE_RUN, frame=2, **options):
    source = write_stream(tmp_path / f"{name}.in", {1: photons}, frame=frame, run=run, **options)
    output = tmp_path / f"{name}.out"
    counts = trace_stream(model, source, output, seed=SEED)
    return counts, output


def build(records, files, **options):
    return optical_model_from_records(
        records, files.__getitem__, configuration_seed=1, propagation_group_index=1.0, **options
    )


def test_inside_photons_go_straight_to_the_camera(model, tmp_path, obdeect_stream):
    # No mirror and no telescope transmission (0.9 in segmented()) act: every photon is detected
    # with weight 1 where its straight line meets the focal plane, at the time of that path.
    photons = flasher_photons(500, 4.0)
    counts, output = trace_inside(model, tmp_path, photons)
    assert counts["photons_in"] == counts["photons_out"] == 500
    columns = camera_photons(output, obdeect_stream)
    path = (FOCAL_PLANE_Z_M - 4.0) / photons["cz"].astype(float)
    np.testing.assert_allclose(columns["x"], photons["x"] + path * 0.01, atol=2e-6)
    np.testing.assert_allclose(columns["y"], photons["y"] - path * 0.02, atol=2e-6)
    np.testing.assert_allclose(columns["t"], path / 0.299792458, rtol=1e-6)
    assert np.all(columns["w"] == 1.0)
    run = next(r for r in read_records(output, obdeect_stream) if r["type"] == "run")
    assert run["metadata"]["source_inside_telescope"] == 1


def test_inside_status_marks_the_factors_not_on_the_light_path(model, tmp_path, obdeect_stream):
    status = {"factors": "atmosphere", "atmosphere.state": "applied", "atmosphere.source": INSIDE}
    _, output = trace_inside(
        model, tmp_path, flasher_photons(10, 4.0), run_efficiency_statuses=[status]
    )
    first, own = efficiency_status_of(output, obdeect_stream)
    assert first == status
    names = ["mirror_reflectivity", "telescope_transmission", "telescope_transmission_constant"]
    assert own["factors"].split(",") == names
    for name in names:
        assert own[f"{name}.state"] == "applied"
        assert own[f"{name}.source"] == INSIDE
    assert "telescope_transmission.part" not in own


def test_the_same_photons_without_the_key_are_traced_from_below(model, tmp_path):
    # Without the key, photons moving up start on the plane below the optics and meet the back
    # of the primary.
    run = {key: value for key, value in INSIDE_RUN.items() if key != "source_inside_telescope"}
    counts, _ = trace_inside(model, tmp_path, flasher_photons(200, 4.0), run=run)
    assert counts["photons_out"] == 0


def test_inside_photons_meet_the_obscurers_of_their_leg(tmp_path):
    # The mast of STRUCTURE (all legs, 0.1 m thick) runs from y = 1.6 m at z = 0.6 m to
    # y = 0.5 m at z = 8.4 m (dish frame plus the mirror offset of 0.5 m): a vertical photon at
    # y = 1.0 m from z = 2 m crosses it at z = 4.86 m; 0.3 m beside it, the photons pass.
    records, files = segmented(telescope_structure=STRUCTURE)
    model = build(records, files)
    blocked = flasher_photons(100, 2.0, radius_m=0.0, cx=0.0, cy=0.0)
    blocked["y"][:] = 1.0
    counts, _ = trace_inside(model, tmp_path, blocked, name="mast")
    assert counts["photons_out"] == 0
    beside = dict(blocked, x=np.full(100, 0.3, np.float32))
    counts, _ = trace_inside(model, tmp_path, beside, name="beside")
    assert counts["photons_out"] == 100


def test_inside_photons_cross_the_camera_window(tmp_path, obdeect_stream):
    # Normal incidence at 400 nm: internal transmittance 0.91 and two Fresnel surfaces of
    # index 1.5. The detected fraction of 20000 photons is binomial (sigma ~ 0.0026).
    records, files = window_records()
    records["camera_transmission"] = telescope_record("camera_transmission", 0.8)
    model = build(records, files, camera_window="sphere")
    counts, output = trace_inside(model, tmp_path, flasher_photons(20000, 4.0, cx=0.0, cy=0.0))
    expected = 0.8 * 0.91 * (1.0 - (0.5 / 2.5) ** 2) ** 2
    assert counts["photons_out"] / counts["photons_in"] == pytest.approx(expected, abs=0.012)
    own = efficiency_status_of(output, obdeect_stream)[-1]
    assert own["factors"].split(",") == [
        "mirror_reflectivity",
        "telescope_transmission",
        "telescope_transmission_constant",
        "camera_window",
        "camera_transmission",
    ]
    assert own["camera_window.state"] == own["camera_transmission.state"] == "applied"
    assert own["camera_window.source"].endswith(model.sha256)
    assert own["camera_transmission.value"] == pytest.approx(0.8)


@pytest.fixture(scope="module")
def dual_model():
    records, files = dual()
    return build(records, files)


def test_inside_photons_above_a_dual_mirror_camera_move_down(dual_model, tmp_path, obdeect_stream):
    # A flasher between the secondary and the focal surface of a dual mirror emits downwards:
    # the photons reach the curved focal surface; the camera-frame z is the sag there.
    asphere = dual_model.document["optics"]["focal_surface"]["asphere"]
    photons = flasher_photons(300, asphere["vertex_z_m"] + 0.2, radius_m=0.2, up=False)
    counts, output = trace_inside(dual_model, tmp_path, photons)
    assert counts["photons_out"] == 300
    columns = camera_photons(output, obdeect_stream)
    assert np.all(columns["cz"] < 0.0)
    radius2 = columns["x"].astype(float) ** 2 + columns["y"].astype(float) ** 2
    sag = np.polynomial.polynomial.polyval(
        radius2 / asphere["radial_scale_m"] ** 2, asphere["coefficients_m"]
    )
    np.testing.assert_allclose(columns["z"], sag, atol=1e-6, rtol=0)


@pytest.mark.parametrize(
    ("frame", "photons", "message"),
    [
        (1, dict(flasher_photons(4, 0.0, up=False), z=np.zeros(4, np.float32)), "frame 1"),
        (3, flasher_photons(4, 0.0), "camera frame \\(3\\): they are already at the camera"),
    ],
)
def test_inside_key_needs_telescope_frame_photons(model, tmp_path, frame, photons, message):
    run = dict(INSIDE_RUN, telescope_pointing_zenith_rad=0.0, telescope_pointing_azimuth_rad=0.0)
    with pytest.raises(ModelError, match=f"source_inside_telescope = 1.*{message}"):
        trace_inside(model, tmp_path, photons, run=run, frame=frame)


@pytest.mark.parametrize("value", [2, 1.0, "1"])
def test_inside_key_must_be_an_integer_flag(model, tmp_path, value):
    with pytest.raises(ModelError, match="source_inside_telescope must be the integer 1"):
        trace_inside(
            model,
            tmp_path,
            flasher_photons(4, 4.0),
            run=dict(INSIDE_RUN, **{"source_inside_telescope": value}),
        )


@pytest.mark.parametrize(
    ("state", "message"),
    [("applied", "is already applied; it is not on the light path"), ("envelope", "is envelope")],
)
def test_inside_factors_not_on_the_path_must_be_pending(model, tmp_path, state, message):
    status = {
        "factors": "mirror_reflectivity",
        "mirror_reflectivity.state": state,
        "mirror_reflectivity.wavelength_nm": [300.0, 600.0],
        "mirror_reflectivity.value": [0.9, 0.9],
    }
    with pytest.raises(ModelError, match=f"mirror_reflectivity {message}"):
        trace_inside(model, tmp_path, flasher_photons(4, 4.0), run_efficiency_statuses=[status])


def test_inside_output_does_not_depend_on_chunking_or_threads(model, tmp_path, obdeect_stream):
    records, files = window_records()
    window = build(records, files, camera_window="sphere")
    photons = flasher_photons(3000, 4.0, cx=0.05, cy=0.02)
    outputs = []
    for index, (chunk, threads) in enumerate([(None, 1), (333, 3), (7, 1)]):
        source = tmp_path / f"c{index}.in"
        step = chunk or 3000
        with obdeect_stream.Writer(str(source), "pytest") as writer:
            writer.write("run", INSIDE_RUN)
            writer.write("event", {"event_number": 1})
            writer.write("telescope", {"telescope_id": 1, "frame": 2})
            for start in range(0, 3000, step):
                part = {k: v[start : start + step] for k, v in photons.items()}
                writer.write_photons(1, 2, start, part)
            writer.write("telescope_end", {"telescope_id": 1, "photons": 3000.0})
            writer.write("event_end", {})
            writer.write("run_end", {})
        output = tmp_path / f"c{index}.out"
        trace_stream(window, source, output, seed=SEED, threads=threads)
        outputs.append(camera_photons(output, obdeect_stream))
    assert 0 < len(outputs[0]["x"]) < 3000
    for other in outputs[1:]:
        for name in outputs[0]:
            assert np.array_equal(outputs[0][name], other[name]), name


def test_trace_bunches_direct_matches_the_direct_trace(model):
    # One photon per bunch, from inside the telescope towards the focal plane: the bunch trace
    # with `direct` gives the points of trace(direct=True) of the same rays.
    photons = flasher_photons(50, 4.0)
    bunches = {
        "x": photons["x"],
        "y": photons["y"],
        "z": photons["z"],
        "cx": photons["cx"],
        "cy": photons["cy"],
        "cz": photons["cz"],
        "time_ns": photons["t"],
        "zem": np.zeros(50, np.float32),
        "size": photons["w"],
        "wavelength_nm": photons["wavelength"],
        "bunch_id": np.arange(50, dtype=np.uint64),
    }
    offset = model.document["optics"].get("axes_offset_m", [0.0, 0.0, 0.0])
    result = model.trace_bunches(
        bunches,
        seed=1,
        frame_rotation=np.eye(3),
        frame_offset_m=offset,
        length_unit_m=1.0,
        plane_z=0.0,
        direct=True,
    )
    position = np.stack([photons[k] for k in ("x", "y", "z")], axis=1).astype(float)
    direction = np.stack([photons[k] for k in ("cx", "cy", "cz")], axis=1).astype(float)
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    reference = model.trace(
        {
            "position_m": position,
            "direction": direction,
            "wavelength_nm": np.full(50, 400.0),
            "time_ns": np.zeros(50),
            "weight": np.ones(50),
            "photon_id": np.arange(50, dtype=np.uint64),
        },
        seed=1,
        direct=True,
        detected_only=True,
        outputs=("index", "position_m"),
    )
    assert reference["index"].size == result["position_m"].shape[0] == 50
    np.testing.assert_allclose(result["position_m"], reference["position_m"], atol=1e-9)
    with pytest.raises(ValueError, match="direct path needs the start heights z"):
        model.trace_bunches(
            {k: v for k, v in bunches.items() if k != "z"},
            seed=1,
            frame_rotation=np.eye(3),
            frame_offset_m=offset,
            length_unit_m=1.0,
            plane_z=10.0,
            direct=True,
        )
    with pytest.raises(ValueError, match="no telescope transmission to normalise"):
        model.trace_bunches(
            bunches,
            seed=1,
            frame_rotation=np.eye(3),
            frame_offset_m=offset,
            length_unit_m=1.0,
            plane_z=0.0,
            direct=True,
            normalise_transmission=True,
        )


def test_model_without_structure_still_marks_the_transmission(tmp_path, obdeect_stream):
    # The telescope transmission is not on the light path whatever the model holds: a model
    # without structure and without telescope_transmission still marks it applied.
    records, files = segmented(telescope_transmission=None)
    model = build(records, files)
    document = model.document
    document["provenance"]["structure"] = None
    document["sha256"] = model_hash(document)
    _, output = trace_inside(OpticalModel(document), tmp_path, flasher_photons(5, 4.0))
    own = efficiency_status_of(output, obdeect_stream)[-1]
    assert own["telescope_transmission.state"] == "applied"
