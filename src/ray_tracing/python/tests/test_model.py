"""Optical models end to end: load, trace, analyse, command line."""

import copy
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from obdeect.ray_tracing import ModelError, OpticalModel, ThreadPool, __version__, _core, trace_many
from obdeect.ray_tracing.cli import main
from obdeect.ray_tracing.compile import optical_model_from_records
from obdeect.ray_tracing.hashing import model_hash
from obdeect.ray_tracing.model import DETECTED, STATUS_NAMES
from obdeect.ray_tracing.psf import containment, summary
from obdeect.ray_tracing.repository import read_telescope
from telescopes import (
    STRUCTURE,
    dual,
    quantity,
    record,
    segmented,
    window_records,
    write_simulation_models,
)


def test_cli_version(capsys):
    with pytest.raises(SystemExit) as error:
        main(["--version"])
    assert error.value.code == 0
    assert capsys.readouterr().out.strip() == f"obdeect ray-tracing {__version__}"


def test_repository_compile_command(tmp_path, capsys):
    root = tmp_path / "simulation-models"
    records, files = segmented()
    write_simulation_models(root, "TEST-design", records, files)
    telescope = read_telescope(root, "TEST-design", "9.9.9")
    assert set(telescope.records) == set(records)
    # No site, so no air index: the compile command needs one.
    assert telescope.propagation_group_index is None

    output = tmp_path / "compiled.json"
    command = [
        "compile",
        "--simulation-models",
        str(root),
        "--model",
        "TEST-design",
        "--version",
        "9.9.9",
        "--seed",
        "3",
        "--output",
        str(output),
    ]
    assert main(command) == 1
    assert "give propagation_group_index" in capsys.readouterr().err
    assert main([*command, "--propagation-group-index", "1.0"]) == 0
    assert "TEST-design 9.9.9: optical model" in capsys.readouterr().out
    compiled = OpticalModel.load(output)
    assert compiled.document["provenance"]["configuration_seed"] == 3
    assert compiled.document["optics"]["primary"]["vertex_z_m"] == 0.5


def model_of(records_files, *, seed=1, zenith_deg=None, camera_window=None):
    records, files = records_files
    return optical_model_from_records(
        records,
        files.__getitem__,
        configuration_seed=seed,
        zenith_deg=zenith_deg,
        propagation_group_index=1.0,
        camera_window=camera_window,
    )


def test_fixed_optical_model_loads():
    """Load a model compiled from the synthetic segmented telescope records."""
    path = Path(__file__).parent / "data" / "optical-models" / "segmented.json"
    model = OpticalModel.load(path)
    assert model.document["schema"] == "obdeect.optical-model"
    assert model.document["schema_version"] == "0.1.0"
    assert model.sampling_area_m2 > 0


def test_store_and_reload(tmp_path):
    model = model_of(segmented())
    path = tmp_path / "model.json"
    model.save(path)
    assert OpticalModel.load(path).document == model.document
    tampered = json.loads(path.read_text())
    tampered["optics"]["focal_surface"]["plane_z_m"] += 0.01
    with pytest.raises(ModelError, match="sha256"):
        OpticalModel(tampered)


def test_native_structured_input_uses_same_validation_as_file_loader(tmp_path):
    document = model_of(segmented()).document
    document["optics"]["axes_offset_m"] = (0.0, 0.0, 0.0)
    document["sha256"] = model_hash(document)
    native = _core
    native.Model(document)
    path = tmp_path / "model.json"
    OpticalModel(document).save(path)
    native.Model(path.read_text())
    structured_model = OpticalModel(document)
    json_model = OpticalModel.load(path)
    photons = structured_model.star_photons(64, seed=17)
    structured_result = structured_model.trace(photons, seed=19)
    json_result = json_model.trace(photons, seed=19)
    assert structured_result.keys() == json_result.keys()
    for name in structured_result:
        np.testing.assert_array_equal(structured_result[name], json_result[name])
    invalid = dict(document)
    invalid["optics"] = dict(document["optics"], unexpected=True)
    with pytest.raises(ValueError, match="unknown key 'unexpected'"):
        native.Model(invalid)
    non_finite = dict(document, provenance=dict(document["provenance"], unused=float("nan")))
    with pytest.raises(ValueError, match="numbers must be finite"):
        native.Model(non_finite)


def test_model_document_is_isolated_from_mutation(tmp_path):
    document = model_of(segmented()).document
    model = OpticalModel(document)
    original_area = model.sampling_area_m2
    original_hash = model.sha256
    original_photons = model.star_photons(8, seed=3)

    document["sampling"]["disk_radius_m"] = 1.0
    document["optics"]["focal_surface"]["plane_z_m"] = -99.0
    exposed = model.document
    exposed["sampling"]["disk_radius_m"] = 2.0
    exposed["optics"]["focal_surface"]["plane_z_m"] = -50.0

    assert model.sampling_area_m2 == original_area
    assert model.sha256 == original_hash
    assert np.array_equal(
        model.star_photons(8, seed=3)["position_m"], original_photons["position_m"]
    )
    assert model.document["optics"]["focal_surface"]["plane_z_m"] != -50.0
    saved = tmp_path / "model.json"
    model.save(saved)
    assert json.loads(saved.read_text()) == OpticalModel.load(saved).document
    assert json.loads(saved.read_text())["sampling"]["disk_radius_m"] != 1.0


def test_star_launch_height_does_not_change_wavefront_time():
    document = model_of(segmented()).document
    document["optics"]["propagation_group_index"] = 1.0003
    document["sampling"]["start_z_m"] = 30.0
    document["sha256"] = model_hash(document)
    low = OpticalModel(document)
    document["sampling"]["start_z_m"] = 40.0
    document["sha256"] = model_hash(document)
    high = OpticalModel(document)

    for distance_m in (math.inf, 100.0):
        a = low.star_photons(32, seed=7, distance_m=distance_m)
        b = high.star_photons(32, seed=7, distance_m=distance_m)
        np.testing.assert_array_equal(a["direction"], b["direction"])
        # Compare arrival times at the disk plane, where the source wavefront is defined.
        disk_z = low.document["sampling"]["disk_z_m"]
        index = low.propagation_group_index
        c_m_per_ns = 0.299792458
        distance_a = (a["position_m"][:, 2] - disk_z) / -a["direction"][:, 2]
        distance_b = (b["position_m"][:, 2] - disk_z) / -b["direction"][:, 2]
        arrival_a = a["time_ns"] + distance_a * index / c_m_per_ns
        arrival_b = b["time_ns"] + distance_b * index / c_m_per_ns
        np.testing.assert_allclose(arrival_a, arrival_b, rtol=0.0, atol=1e-6)


def test_star_launch_plane_clears_a_raised_mirror_alignment():
    document = model_of(segmented()).document
    document["optics"]["primary"]["alignment"] = {
        "translation_m": [0.0, 0.0, 100.0],
        "rotation_xyz_deg": [0.0, 0.0, 0.0],
    }
    document["sha256"] = model_hash(document)
    model = OpticalModel(document)
    photons = model.star_photons(32, seed=7)
    assert np.min(photons["position_m"][:, 2]) > model.max_mirror_z_m()


def test_native_errors_name_the_json_path():
    document = model_of(segmented()).document
    document["optics"]["primary"]["facets"][2]["normal"] = [0.0, 0.0, 2.0]
    document["sha256"] = model_hash(document)
    with pytest.raises(ModelError, match=r"facets\[2\]\.normal: expected a unit vector"):
        OpticalModel(document)


def test_star_disk_is_perpendicular_to_the_axis_for_an_off_axis_source():
    # The sampled area (`sampling_area_m2`) is the disk perpendicular to the optical axis, so the
    # effective area is the projection on that plane, not on the plane perpendicular to the source.
    model = model_of(segmented())
    sampling = model.document["sampling"]
    alpha = math.radians(10.0)
    towards = (math.sin(alpha), 0.0, math.cos(alpha))
    photons = model.star_photons(20000, seed=4, towards_source=towards)
    path = (sampling["disk_z_m"] - photons["position_m"][:, 2]) / photons["direction"][:, 2]
    on_disk = photons["position_m"] + path[:, None] * photons["direction"]
    radius = np.hypot(on_disk[:, 0], on_disk[:, 1])
    assert radius.max() <= sampling["disk_radius_m"] * (1.0 + 1e-9)
    assert np.mean(radius**2) == pytest.approx(0.5 * sampling["disk_radius_m"] ** 2, rel=0.03)
    assert model.sampling_area_m2 == pytest.approx(math.pi * sampling["disk_radius_m"] ** 2)


def test_on_axis_star():
    model = model_of(segmented())
    photons = model.star_photons(200000, seed=4)
    arrivals = model.trace(photons, seed=4, apply_responses=False)
    result = summary(arrivals, model.sampling_area_m2)
    # Seven 1 m circles, projected along the axis, minus the 0.6 m square
    # camera shadow (inside the central mirror).
    normals = [f["normal"][2] for f in model.document["optics"]["primary"]["facets"]]
    expected = math.pi * 0.25 * sum(normals) - 0.6**2
    assert result["effective_area_axis_plane_m2"] == pytest.approx(expected, rel=0.005)
    assert abs(result["centroid_x_m"]) < 1e-4 and abs(result["centroid_y_m"]) < 1e-4
    detected = arrivals["status"] == DETECTED
    assert np.allclose(arrivals["position_m"][detected, 2], 8.5)
    assert np.all(arrivals["primary_surface"][detected] < 7)
    assert np.all(np.isnan(arrivals["secondary_point_m"]))
    blocked = arrivals["status"] == STATUS_NAMES.index("blocked")
    assert np.all(
        arrivals["terminal_surface"][blocked] == model.document["optics"]["obscurers"][0]["id"]
    )
    # Optical responses: the telescope transmission is 0.9 on axis.
    weighted = model.trace(photons, seed=4)
    assert weighted["weight"][detected] == pytest.approx(0.9)


def _unpolarised_transmission(cos_in, n_in, n_out):
    """Fresnel transmission of unpolarised light through one interface (no absorption)."""
    sin_t = n_in / n_out * math.sqrt(max(0.0, 1.0 - cos_in * cos_in))
    cos_t = math.sqrt(1.0 - sin_t * sin_t)
    rs = (n_in * cos_in - n_out * cos_t) / (n_in * cos_in + n_out * cos_t)
    rp = (n_out * cos_in - n_in * cos_t) / (n_out * cos_in + n_in * cos_t)
    return 1.0 - 0.5 * (rs * rs + rp * rp)


def test_camera_window_rim_opacity_survives_compilation_and_changes_tracing():
    opaque = model_of(
        window_records(aperture_diameter=quantity(10.0), opaque_rim=True), camera_window="sphere"
    )
    transparent = model_of(
        window_records(aperture_diameter=quantity(10.0), opaque_rim=False), camera_window="sphere"
    )
    photons = opaque.star_photons(20000, seed=6)
    blocked = opaque.trace(photons, seed=6, apply_responses=True)
    transmitted = transparent.trace(photons, seed=6, apply_responses=True)
    rim_hits = blocked["status"] == STATUS_NAMES.index("blocked_camera_window")
    recovered = rim_hits & (transmitted["status"] == DETECTED)
    assert np.count_nonzero(recovered) > 100
    assert np.all((transmitted["weight"][recovered] > 0) & (transmitted["weight"][recovered] < 1))


def test_optional_window_diagnostics_report_rim_losses_and_preserve_defaults():
    opaque = model_of(
        window_records(aperture_diameter=quantity(10.0), opaque_rim=True), camera_window="sphere"
    )
    transparent = model_of(
        window_records(aperture_diameter=quantity(10.0), opaque_rim=False), camera_window="sphere"
    )
    photons = opaque.star_photons(20000, seed=6)
    default = opaque.trace(photons, seed=6)
    assert "window_transmission" not in default
    assert "window_incident_weight" not in default

    columns = ["status", "window_incident_weight", "window_transmission"]
    blocked = opaque.trace(photons, seed=6, outputs=columns)
    passed = transparent.trace(photons, seed=6, outputs=columns)
    rim_hits = blocked["status"] == STATUS_NAMES.index("blocked_camera_window")
    assert np.count_nonzero(rim_hits) > 100
    assert np.all(blocked["window_transmission"][rim_hits] == 0.0)
    assert np.all(np.isfinite(blocked["window_incident_weight"][rim_hits]))
    assert np.all(passed["window_transmission"][rim_hits] > 0.0)

    diagnostic = opaque.trace(photons, seed=6, apply_responses=False, outputs=columns)
    geometry = opaque.trace(photons, seed=6, apply_responses=False, outputs=["status"])
    assert np.array_equal(geometry["status"], diagnostic["status"])
    np.testing.assert_array_equal(diagnostic["window_transmission"], blocked["window_transmission"])

    detected = opaque.trace(photons, seed=6, outputs=columns + ["index"], detected_only=True)
    mask = default["status"] == DETECTED
    assert np.array_equal(detected["index"], np.flatnonzero(mask))
    assert np.array_equal(detected["window_transmission"], blocked["window_transmission"][mask])

    bare = model_of(segmented())
    no_window = bare.trace(photons, seed=6, outputs=columns[1:])
    assert np.all(np.isnan(no_window["window_incident_weight"]))
    assert np.all(np.isnan(no_window["window_transmission"]))


def test_camera_window_weights_and_geometry_through_the_mirrors():
    bare = model_of(segmented())
    windowed = model_of(window_records(), camera_window="sphere")
    photons = bare.star_photons(200000, seed=6)
    wavelengths = np.unique(photons["wavelength_nm"])
    assert wavelengths.size == 1  # One wavelength: the window tables are evaluated there.
    wavelength = float(wavelengths[0])
    without = bare.trace(photons, seed=6, apply_responses=True)
    with_window = windowed.trace(photons, seed=6, apply_responses=True)
    detected = without["status"] == DETECTED

    # Same photons detected: the window removes none here (no rim losses, no blocking).
    assert not np.any(with_window["status"] == STATUS_NAMES.index("blocked_camera_window"))
    assert np.array_equal(with_window["status"], without["status"])
    assert np.count_nonzero(detected) > 10000  # Enough photons for the checks below.

    # Window tables are linear between 400 nm and 700 nm (see window_records).
    n = float(np.interp(wavelength, [400.0, 700.0], [1.5, 1.48]))
    tau = float(np.interp(wavelength, [400.0, 700.0], [0.91, 0.94]))
    # Normal incidence: two Fresnel interfaces and one thickness of glass. Oblique incidence
    # lowers both the Fresnel transmission and tau**(path / thickness), so this is an upper bound.
    upper = (1.0 - ((n - 1.0) / (n + 1.0)) ** 2) ** 2 * tau
    # Lower bound at the largest incidence angle on the window. Rays from the mirror discs
    # (centres within 1.25 m, radius 0.5 m) reach the window (aperture radius 1.18 m) at a
    # distance of about 7 m, so their angle to the axis is below atan(2.93 / 7) = 23 deg; the
    # window normal tilts by at most asin(1.18 / 3.5) = 20 deg. 45 deg is a generous limit.
    theta = math.radians(45.0)
    cos_out = math.cos(theta)
    sin_glass = math.sin(theta) / n
    cos_glass = math.sqrt(1.0 - sin_glass * sin_glass)
    # Shell path inside the glass is thickness / cos(theta_glass), curvature adds ~0.2 %.
    lower = (
        _unpolarised_transmission(cos_out, 1.0, n)
        * _unpolarised_transmission(cos_glass, n, 1.0)
        * tau ** (1.01 / cos_glass)
    )
    ratio = with_window["weight"][detected] / without["weight"][detected]
    assert np.all(ratio <= upper * (1 + 1e-9))
    assert np.all(ratio >= lower)
    assert ratio.max() == pytest.approx(upper, rel=2e-3)

    # The image stays on the axis, on the focal plane.
    result = summary(with_window, windowed.sampling_area_m2)
    assert abs(result["centroid_x_m"]) < 1e-4 and abs(result["centroid_y_m"]) < 1e-4
    assert np.allclose(with_window["position_m"][detected, 2], windowed.focal_surface_z_m)

    # Thread count does not change the result.
    one = windowed.trace(photons, seed=6, threads=1)
    four = windowed.trace(photons, seed=6, threads=4)
    for name in one:
        assert np.array_equal(one[name], four[name], equal_nan=True), name
    assert np.array_equal(one["weight"], with_window["weight"], equal_nan=True)


def test_results_do_not_depend_on_threads_or_order():
    model = model_of(
        segmented(
            mirror_reflection_random_angle=record(
                "mirror_reflection_random_angle", [0.01, 0.2, 0.05], ["deg", "null", "deg"]
            )
        )
    )
    photons = model.star_photons(50000, seed=9, towards_source=(0.01, 0.0, math.sqrt(1 - 1e-4)))
    one = model.trace(photons, seed=2, threads=1)
    many = model.trace(photons, seed=2, threads=8)
    for name in one:
        assert np.array_equal(one[name], many[name], equal_nan=True), name
    reversed_photons = {name: values[::-1] for name, values in photons.items()}
    backwards = model.trace(reversed_photons, seed=2, threads=3)
    assert np.array_equal(backwards["position_m"][::-1], one["position_m"])
    assert not np.array_equal(model.trace(photons, seed=3)["direction"], one["direction"])


def test_star_photons_depend_only_on_their_ids():
    model = model_of(segmented())
    many = model.star_photons(20000, seed=5, distance_m=50.0)
    part = model.star_photons(7000, seed=5, distance_m=50.0, first_id=9000)
    for name, values in part.items():
        assert np.array_equal(values, many[name][9000:16000]), name


def test_emitter_photons_cross_the_disk_in_the_expected_number():
    model = model_of(segmented())
    sampling = model.document["sampling"]
    height, radius = 500.0, sampling["disk_radius_m"]
    position = (0.0, 0.0, sampling["disk_z_m"] + height)
    emitted = 2e8
    photons = model.emitter_photons(
        emitted, seed=4, position_m=position, intensity=([0.0, 180.0], [1.0, 1.0])
    )
    expected = emitted * (1.0 - height / math.hypot(height, radius)) / 2.0
    assert abs(len(photons["weight"]) - expected) < 4.0 * math.sqrt(expected)
    assert np.all((photons["weight"] > 0.99) & (photons["weight"] <= 1.0))
    assert np.all(photons["position_m"] == position)
    again = model.emitter_photons(
        emitted, seed=4, position_m=position, intensity=([0.0, 180.0], [1.0, 1.0])
    )
    assert np.array_equal(again["direction"], photons["direction"])
    assert np.all(photons["time_ns"] == 0.0)


def test_emitter_with_a_two_dimensional_intensity_is_looked_up_in_the_beam_frame():
    model = model_of(segmented())
    sampling = model.document["sampling"]
    height, radius = 500.0, sampling["disk_radius_m"]
    position = (0.0, 0.0, sampling["disk_z_m"] + height)
    axis = (0.0, 0.0, -1.0)
    reach = 20.0
    nodes = [-reach, 0.0, reach]
    emitted = 2e8
    # A flat grid: the disk (a few degrees wide) lies inside it, so the photons are those of
    # the disk solid angle over the grid solid angle (4 atan(T^2 / sqrt(1 + 2 T^2))).
    tangent = math.tan(math.radians(reach))
    grid_solid_angle = 4.0 * math.atan(tangent**2 / math.sqrt(1.0 + 2.0 * tangent**2))
    photons = model.emitter_photons(
        emitted,
        seed=4,
        position_m=position,
        intensity=(nodes, nodes, np.ones((3, 3))),
        axis=axis,
    )
    disk_solid_angle = 2.0 * math.pi * (1.0 - height / math.hypot(height, radius))
    expected = emitted * disk_solid_angle / (4.0 * math.pi) * (4.0 * math.pi / grid_solid_angle)
    assert abs(len(photons["weight"]) - expected) < 0.01 * expected
    assert np.all((photons["weight"] > 0.99) & (photons["weight"] <= 1.0))
    again = model.emitter_photons(
        emitted,
        seed=4,
        position_m=position,
        intensity=(nodes, nodes, np.ones((3, 3))),
        axis=axis,
    )
    assert np.array_equal(again["direction"], photons["direction"])
    # The intensity rises with theta_y only. For the axis -z the beam frame is e_x = -x, e_y = +y,
    # so the weight follows the y component of the direction and not the x component.
    ramp = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0]])
    ramped = model.emitter_photons(
        emitted,
        seed=4,
        position_m=position,
        intensity=(nodes, nodes, ramp),
        axis=axis,
    )
    direction = ramped["direction"]
    correlation = {
        name: np.corrcoef(direction[:, index], ramped["weight"])[0, 1]
        for index, name in enumerate("xyz")
    }
    assert abs(correlation["y"]) > 0.9 and abs(correlation["x"]) < 0.1


def test_two_dimensional_intensity_is_validated():
    model = model_of(segmented())
    base = {"position_m": (0.0, 0.0, 100.0), "axis": (0.0, 0.0, -1.0)}
    good = ([-10.0, 10.0], [-10.0, 10.0], np.ones((2, 2)))
    model.emitter_photons(1e3, seed=1, intensity=good, **base)
    for intensity, message in [
        (([-10.0, 10.0], [-10.0, 10.0], np.ones((3, 2))), "one row per theta_y_deg"),
        (([10.0, -10.0], [-10.0, 10.0], np.ones((2, 2))), "strictly increasing"),
        (([-90.0, 10.0], [-10.0, 10.0], np.ones((2, 2))), "within"),
        (([-10.0, 10.0], [-10.0, 10.0], np.zeros((2, 2))), "positive"),
        (([-10.0, 10.0], [-10.0, 10.0], -np.ones((2, 2))), "finite and >= 0"),
    ]:
        with pytest.raises(ValueError, match=message):
            model.emitter_photons(1e3, seed=1, intensity=intensity, **base)


def test_flasher_light_goes_straight_to_the_camera():
    model = model_of(segmented())
    camera = model.focal_surface_z_m
    photons = model.emitter_photons(
        1e7,
        seed=2,
        position_m=(0.0, 0.0, 0.0),
        intensity=([0.0, 10.0, 10.001], [1.0, 1.0, 0.0]),
        pulse=([-1.0, 1.0], [1.0, 1.0]),
        disk=((0.0, 0.0, camera), (0.0, 0.0, 1.0), 0.5),
    )
    arrivals = model.trace(photons, seed=2, direct=True)
    assert np.all(arrivals["status"] == DETECTED)
    assert np.allclose(arrivals["position_m"][:, 2], camera)
    assert np.array_equal(arrivals["weight"], photons["weight"])
    assert np.all(arrivals["primary_surface"] == np.iinfo(np.uint32).max)  # No mirror.
    assert np.all(np.abs(photons["time_ns"]) <= 1.0)


@pytest.mark.parametrize("leg", ["incoming", "after_primary", "after_secondary"])
def test_upward_photons_follow_the_obscurer_leg_rules(leg):
    # A copy of the camera obscurer on one leg. Upward photons from inside the telescope (direct)
    # start on the final leg: only an after_primary obscurer blocks them. Upward photons from
    # below (not direct) meet the obscurers of every leg, so any leg blocks them.
    model = model_of(
        segmented(
            focus_offset=record(
                "focus_offset", [6.55, 20.0, 0.0, 0.0], ["cm", "deg", "null", "null"]
            )
        )
    )
    camera = model.focal_surface_z_m
    photons = model.emitter_photons(
        2e5,
        seed=3,
        position_m=(0.0, 0.0, 0.0),
        intensity=([0.0, 2.0, 2.001], [1.0, 1.0, 0.0]),
        disk=((0.0, 0.0, camera), (0.0, 0.0, 1.0), 0.3),
    )
    document = copy.deepcopy(model.document)
    shadow = dict(document["optics"]["obscurers"][0])
    shadow["id"] = max(o["id"] for o in document["optics"]["obscurers"]) + 1000
    shadow["name"] = "structure"
    shadow["group"] = "structure"
    shadow["legs"] = [leg]
    document["optics"]["obscurers"].append(shadow)
    document["sha256"] = model_hash(document)
    shadowed = OpticalModel(document)
    blocked = STATUS_NAMES.index("blocked")

    baseline = model.trace(photons, seed=3, direct=True)
    arrivals = shadowed.trace(photons, seed=3, direct=True)
    if leg == "after_primary":
        assert np.all(arrivals["status"] == blocked)
        assert np.all(arrivals["terminal_surface"] == shadow["id"])
    else:
        assert np.array_equal(arrivals["status"], baseline["status"])
        assert np.array_equal(arrivals["weight"], baseline["weight"])
        assert np.count_nonzero(arrivals["status"] == DETECTED) > 1000

    sky = shadowed.trace(photons, seed=3)
    assert np.all(sky["status"] == blocked)


def test_traced_emitter_light_does_not_depend_on_blocks():
    model = model_of(segmented())
    camera = model.focal_surface_z_m
    emitter = {
        "seed": 3,
        "position_m": (0.05, 0.0, 0.0),
        "intensity": ([0.0, 2.0, 2.001], [1.0, 1.0, 0.0]),  # Lights part of the disk.
        "disk": ((0.0, 0.0, camera), (0.0, 0.0, 1.0), 0.5),
        "spectrum": ([300.0, 500.0], [1.0, 1.0]),
        "first_id": (1 << 40) - 100_000_000,  # Near the top of the 40-bit photon key.
        "direct": True,
    }
    photons = model.emitter_photons(2e6, **{k: v for k, v in emitter.items() if k != "direct"})
    traced = model.trace(photons, seed=3, direct=True)
    kept = (traced["status"] == DETECTED) & (traced["weight"] > 0.0)
    whole = model.trace_emitter(2e6, **emitter)
    assert 0 < len(whole["weight"]) == np.count_nonzero(kept) < len(photons["weight"])
    assert np.array_equal(whole["position_m"], traced["position_m"][kept])
    assert np.array_equal(whole["wavelength_nm"], photons["wavelength_nm"][kept])
    blocks = model.trace_emitter(2e6, block_size=997, **emitter)
    for name, values in whole.items():
        assert np.array_equal(blocks[name], values), name
    pieces = list(model.trace_emitter_blocks(2e6, block_size=500_000, **emitter))
    assert len(pieces) == math.ceil(len(photons["weight"]) / 500_000)
    assert np.array_equal(np.concatenate([p["time_ns"] for p in pieces]), whole["time_ns"])
    assert len(model.trace_emitter(0.0, **emitter)["weight"]) == 0
    with pytest.raises(ValueError, match="block_size"):
        next(model.trace_emitter_blocks(1.0, block_size=0, **emitter))
    with pytest.raises(IndexError, match="2\\^40"):
        options = {k: v for k, v in emitter.items() if k != "direct"}
        model.emitter_photons(2e6, **(options | {"first_id": 1 << 40}))


def test_off_axis_image_moves_by_the_plate_scale():
    model = model_of(segmented(camera_body_diameter=record("camera_body_diameter", 0.0, "cm")))
    theta = math.radians(1.0)
    photons = model.star_photons(
        50000, seed=1, towards_source=(math.sin(theta), 0.0, math.cos(theta))
    )
    result = summary(model.trace(photons, seed=1, apply_responses=False), model.sampling_area_m2)
    assert result["centroid_x_m"] == pytest.approx(-8.0 * math.tan(theta), rel=0.01)


def test_dual_mirror_focus():
    model = model_of(dual(), zenith_deg=20.0)
    photons = model.star_photons(100000, seed=6, distance_m=1e7)
    arrivals = model.trace(photons, seed=6, apply_responses=False)
    result = summary(arrivals, model.sampling_area_m2)
    # The SST design images an on-axis star into approximately 6 mm.
    assert 0.005 < result["d80_m"] < 0.007
    detected = arrivals["status"] == DETECTED
    assert np.all(np.isfinite(arrivals["secondary_point_m"][detected]))
    assert np.count_nonzero(arrivals["status"] == STATUS_NAMES.index("numerical_failure")) == 0
    assert 6.0 < result["effective_area_axis_plane_m2"] < 10.0


def test_reflections_count_the_bounces_of_each_photon():
    """A single mirror detects after one reflection; a dual mirror after two (the sequence)."""
    model = model_of(segmented())
    photons = model.star_photons(20_000, seed=4, distance_m=10_000.0)
    arrivals = model.trace(
        photons, seed=4, apply_responses=False, outputs=["status", "reflections"]
    )
    detected = arrivals["status"] == DETECTED
    assert np.count_nonzero(detected) > 1000
    assert np.all(arrivals["reflections"][detected] == 1)
    assert np.all(arrivals["reflections"][~detected] <= 1)
    dual_model = model_of(dual(), zenith_deg=20.0)
    photons = dual_model.star_photons(20_000, seed=4, distance_m=1e7)
    arrivals = dual_model.trace(
        photons, seed=4, apply_responses=False, outputs=["status", "reflections"]
    )
    detected = arrivals["status"] == DETECTED
    assert np.count_nonzero(detected) > 1000
    assert np.all(arrivals["reflections"][detected] == 2)


def test_containment():
    x = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    result = containment(x, np.zeros(5), fraction=0.8)
    assert result["centroid_x_m"] == 2.0 and result["radius_m"] == 2.0


# Points uniform in area on a disc of radius 1 (Vogel spiral: deterministic, error of order 1/n).
def uniform_disc(n=20_000, radius=1.0):
    k = np.arange(n) + 0.5
    r = radius * np.sqrt(k / n)
    theta = k * np.pi * (3.0 - np.sqrt(5.0))
    return r * np.cos(theta), r * np.sin(theta)


@pytest.mark.parametrize("fraction", [0.5, 0.8])
def test_containment_uniform_disc(fraction):
    # Equal weights: the radius holding a fraction f of a uniform disc is R sqrt(f).
    x, y = uniform_disc()
    result = containment(x, y, fraction=fraction)
    assert result["radius_m"] == pytest.approx(math.sqrt(fraction), rel=2e-3)
    assert abs(result["centroid_x_m"]) < 1e-3 and abs(result["centroid_y_m"]) < 1e-3


def test_containment_weights_do_not_change_equal_scaling():
    x, y = uniform_disc()
    unweighted = containment(x, y, fraction=0.8)
    scaled = containment(x, y, weights=np.full(len(x), 3.0), fraction=0.8)
    assert scaled["radius_m"] == pytest.approx(unweighted["radius_m"], rel=1e-12)
    assert scaled["centroid_x_m"] == pytest.approx(unweighted["centroid_x_m"], abs=1e-12)


def test_containment_weighted_disc():
    # Weight r^2 per point: the enclosed weight fraction within r is (r / R)^4, so the radius
    # holding 0.8 of the weight is 0.8^(1/4) R, about the centre.
    x, y = uniform_disc()
    weights = x * x + y * y
    result = containment(x, y, weights=weights, fraction=0.8)
    assert result["radius_m"] == pytest.approx(0.8**0.25, rel=2e-3)
    assert abs(result["centroid_x_m"]) < 1e-3 and abs(result["centroid_y_m"]) < 1e-3


def test_containment_zero_weights_are_rejected():
    x, y = uniform_disc(100)
    with pytest.raises(ValueError, match="sum to zero"):
        containment(x, y, weights=np.zeros(len(x)), fraction=0.8)
    # Zero weight on some photons is fine: they simply do not count.
    weights = np.zeros(len(x))
    weights[:50] = 1.0
    result = containment(x, y, weights=weights, fraction=1.0)
    assert np.isfinite(result["radius_m"])


@pytest.mark.parametrize("fraction", [0.0, -0.1, 1.5])
def test_containment_rejects_fraction_outside_unit_interval(fraction):
    with pytest.raises(ValueError, match=r"fraction must lie in \(0, 1\]"):
        containment(np.zeros(3), np.zeros(3), fraction=fraction)


def test_trace_commands(tmp_path, capsys):
    model = model_of(segmented())
    model_path, arrivals = tmp_path / "model.json", tmp_path / "arrivals.npz"
    model.save(model_path)
    trace_args = f"trace --model {model_path} --seed 1 --photons 2000 --field-deg 0.5 0"
    assert main([*trace_args.split(), "--output", str(arrivals)]) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["status"]["detected"] > 0
    assert report["model_sha256"] == OpticalModel.load(model_path).sha256
    assert np.load(arrivals)["position_m"].shape == (2000, 3)
    csv = tmp_path / "arrivals.csv"
    assert main(f"trace --model {model_path} --seed 1 --photons 10 --output {csv}".split()) == 0
    assert csv.read_text().startswith("photon_id,status,")
    plot = tmp_path / "plot.png"
    result = main(f"plot --model {model_path} --arrivals {arrivals} --output {plot}".split())
    if importlib.util.find_spec("matplotlib") is None:
        assert result == 1
        assert "obdeect-ray-tracing[plot]" in capsys.readouterr().err
    else:
        assert result == 0
        assert plot.stat().st_size > 0
    capsys.readouterr()
    assert main(f"obscurers --model {model_path} --seed 1 --photons 2000".split()) == 0
    assert "camera-front" in capsys.readouterr().out


def test_summary_reports_the_effective_area_perpendicular_to_the_source(tmp_path, capsys):
    # A source 10 degrees off axis: the area perpendicular to the incoming direction is the area
    # projected on the plane perpendicular to the axis times cos(10 deg).
    model = model_of(segmented())
    alpha = math.radians(10.0)
    photons = model.star_photons(
        20000, seed=3, towards_source=(math.sin(alpha), 0.0, math.cos(alpha))
    )
    arrivals = model.trace(photons, seed=3, apply_responses=False)
    result = summary(arrivals, model.sampling_area_m2, field_angle_deg=10.0)
    assert result["effective_area_axis_plane_m2"] > 0.0
    assert result["effective_area_source_plane_m2"] / result[
        "effective_area_axis_plane_m2"
    ] == pytest.approx(math.cos(alpha), rel=1e-12)
    path = tmp_path / "model.json"
    model.save(path)
    assert main(f"trace --model {path} --seed 1 --photons 2000 --field-deg 10 0".split()) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["effective_area_source_plane_m2"] / report[
        "effective_area_axis_plane_m2"
    ] == pytest.approx(math.cos(alpha), rel=1e-9)


def _photons_and_full_trace(count=30_000):
    model = model_of(segmented())
    photons = model.star_photons(count, seed=5)
    return model, photons, model.trace(photons, seed=6, threads=1)


def test_selected_output_columns_equal_the_full_trace():
    model, photons, full = _photons_and_full_trace()
    names = ["position_m", "weight", "status"]
    selected = model.trace(photons, seed=6, threads=1, outputs=names)
    assert set(selected) == set(names)
    for name in names:
        assert np.array_equal(selected[name], full[name], equal_nan=True)


def test_detected_only_equals_the_masked_full_trace():
    model, photons, full = _photons_and_full_trace()
    keep = full["status"] == DETECTED
    assert 0 < np.count_nonzero(keep) < len(keep)
    detected = model.trace(photons, seed=6, threads=1, detected_only=True)
    assert set(detected) == set(full)
    for name, values in full.items():
        assert np.array_equal(detected[name], values[keep], equal_nan=True), name
    detected = model.trace(
        photons, seed=6, threads=1, detected_only=True, outputs=["index", "position_m"]
    )
    assert np.array_equal(detected["index"], np.flatnonzero(keep))
    assert np.array_equal(detected["position_m"], full["position_m"][keep])


def test_output_selection_is_independent_of_the_thread_count():
    model, photons, _ = _photons_and_full_trace(60_000)
    options = {"outputs": ["index", "position_m", "time_ns"], "detected_only": True}
    one = model.trace(photons, seed=6, threads=1, **options)
    four = model.trace(photons, seed=6, threads=4, **options)
    for name in one:
        assert np.array_equal(one[name], four[name], equal_nan=True)


def test_unknown_output_columns_are_rejected():
    model, photons, _ = _photons_and_full_trace(100)
    with pytest.raises(ValueError, match="valid columns are:.*position_m"):
        model.trace(photons, seed=6, outputs=["position_m", "nonsense"])
    with pytest.raises(ValueError, match="detected_only"):
        model.trace(photons, seed=6, outputs=["index"])


def test_pool_trace_equals_threads_trace():
    model, photons, _ = _photons_and_full_trace(60_000)
    pool = ThreadPool(3)
    assert pool.size == 3
    assert ThreadPool(0).size >= 1
    for options in ({}, {"outputs": ["index", "position_m"], "detected_only": True}):
        by_threads = model.trace(photons, seed=6, threads=2, **options)
        by_pool = model.trace(photons, seed=6, threads=7, pool=pool, **options)
        assert set(by_threads) == set(by_pool)
        for name in by_threads:
            assert np.array_equal(by_threads[name], by_pool[name], equal_nan=True), name


def test_classify_losses_only_renames_photons_missing_the_primary():
    # The mast of the structure sits on the incoming leg, beside the dish.
    model = model_of(segmented(telescope_structure=STRUCTURE))
    photons = model.star_photons(60_000, seed=5)
    full = model.trace(photons, seed=6, threads=1)
    default = model.trace(photons, seed=6, threads=1, classify_losses=True)
    for name in full:
        assert np.array_equal(default[name], full[name], equal_nan=True), name
    fast = model.trace(photons, seed=6, threads=1, classify_losses=False)
    differ = fast["status"] != full["status"]
    assert np.count_nonzero(differ) > 0
    blocked, missed = STATUS_NAMES.index("blocked"), STATUS_NAMES.index("missed_primary")
    assert np.all(full["status"][differ] == blocked)
    assert np.all(fast["status"][differ] == missed)
    same = ~differ
    for name in full:
        assert np.array_equal(fast[name][same], full[name][same], equal_nan=True), name
    options = {"classify_losses": False, "outputs": ["status"]}
    many = trace_many([(model, photons, options)], seed=6, pool=ThreadPool(2))[0]
    assert np.array_equal(many["status"], fast["status"])


def test_trace_many_equals_one_trace_per_request():
    models = [model_of(segmented()), model_of(dual()), model_of(segmented(), seed=2)]
    photons = [m.star_photons(count, seed=5) for m, count in zip(models, (30_000, 9_000, 20_001))]
    options = [
        {},
        {"detected_only": True, "outputs": ["index", "position_m", "weight"]},
        {"apply_responses": False, "outputs": ["status", "position_m"]},
    ]
    requests = list(zip(models, photons, options, strict=True))
    for threads in (1, 4):
        many = trace_many(requests, seed=6, pool=ThreadPool(threads))
        assert len(many) == 3
        for (model, request_photons, request_options), result in zip(requests, many, strict=True):
            expected = model.trace(request_photons, seed=6, threads=1, **request_options)
            assert set(result) == set(expected)
            for name in expected:
                assert np.array_equal(result[name], expected[name], equal_nan=True), name
    with pytest.raises(TypeError, match="unknown trace options"):
        trace_many([(models[0], photons[0], {"thread": 1})], seed=6, pool=ThreadPool(1))
    with pytest.raises(ValueError, match="detected_only"):
        trace_many([(models[0], photons[0], {"outputs": ["index"]})], seed=6, pool=ThreadPool(1))


def _without_obscurer(model, name):
    document = model.document
    document["optics"]["obscurers"] = [
        o for o in document["optics"]["obscurers"] if o["name"] != name
    ]
    document["sha256"] = model_hash(document)
    return OpticalModel(document)


@pytest.mark.parametrize(
    ("fixture", "removed"),
    [
        (segmented(telescope_structure=STRUCTURE), "mast-0"),
        (dual(), "secondary-baffle"),
    ],
)
def test_obscurer_hits_count_what_each_obscurer_takes_away(fixture, removed):
    model = model_of(fixture)
    photons = model.star_photons(60_000, seed=5, towards_source=(0.02, 0.01, 1.0))
    hits = model.obscurer_hits(photons, seed=6, threads=2)
    names = [o["name"] for o in model.document["optics"]["obscurers"]]
    assert list(hits["name"]) == names
    assert np.all(hits["sole"] <= hits["first"]) and np.all(hits["first"] <= hits["crossed"])
    assert hits["detected"] == pytest.approx(hits["unobscured"] - hits["first"].sum())
    detected = model.trace(photons, seed=6, apply_responses=False, outputs=["status"])
    assert hits["detected"] == np.count_nonzero(detected["status"] == DETECTED)
    # Without the obscurer exactly the photons that only it meets come through.
    k = names.index(removed)
    assert hits["sole"][k] > 0
    without = _without_obscurer(model, removed).trace(
        photons, seed=6, apply_responses=False, outputs=["status"]
    )
    gained = np.count_nonzero(without["status"] == DETECTED) - hits["detected"]
    assert gained == hits["sole"][k]


def test_plot_without_matplotlib_reports_extra(monkeypatch, capsys):
    monkeypatch.setitem(sys.modules, "matplotlib", None)
    monkeypatch.delitem(sys.modules, "obdeect.ray_tracing.plot", raising=False)
    assert main(["plot", "--model", "unused.json", "--output", "unused.png"]) == 1
    assert "obdeect-ray-tracing[plot]" in capsys.readouterr().err


def test_source_spectrum_is_deterministic_and_matches_density():
    model = model_of(segmented())
    spectrum = ([300.0, 400.0, 500.0], [0.0, 1.0, 0.0])
    photons = model.star_photons(20000, seed=7, spectrum=spectrum)
    part = model.star_photons(1000, seed=7, first_id=200, spectrum=spectrum)
    np.testing.assert_array_equal(photons["wavelength_nm"][200:1200], part["wavelength_nm"])
    assert abs(np.mean(photons["wavelength_nm"]) - 400.0) < 2.0
    assert abs(np.mean(photons["wavelength_nm"] < 350.0) - 0.125) < 0.01
    mono = model.star_photons(10, seed=7)
    np.testing.assert_array_equal(mono["wavelength_nm"], np.full(10, 400.0))


def test_emitter_spectrum_and_invalid_density():
    model = model_of(segmented())
    options = dict(
        seed=7,
        position_m=(0.0, 0.0, -10.0),
        intensity=([0.0, 90.0], [1.0, 1.0]),
        spectrum=([300.0, 500.0], [1.0, 1.0]),
    )
    photons = model.emitter_photons(100000, **options)
    assert np.all((photons["wavelength_nm"] >= 300) & (photons["wavelength_nm"] <= 500))
    with pytest.raises((ValueError, RuntimeError)):
        model.star_photons(10, seed=7, spectrum=([0.0, 500.0], [1.0, 1.0]))


def test_direct_flasher_ignores_incoming_camera_shadow():
    model = model_of(
        segmented(
            focus_offset=record(
                "focus_offset", [6.55, 20.0, 0.0, 0.0], ["cm", "deg", "null", "null"]
            )
        )
    )
    camera = model.focal_surface_z_m
    photons = model.emitter_photons(
        2e5,
        seed=3,
        position_m=(0.0, 0.0, 0.0),
        intensity=([0.0, 2.0, 2.001], [1.0, 1.0, 0.0]),
        disk=((0.0, 0.0, camera), (0.0, 0.0, 1.0), 0.3),
    )
    arrivals = model.trace(photons, seed=3, direct=True)
    assert np.count_nonzero((arrivals["status"] == DETECTED) & (arrivals["weight"] > 0)) > 1000
    normal = model.trace(photons, seed=3)
    assert np.all(normal["status"] == STATUS_NAMES.index("blocked"))

    document = model.document
    shadow = dict(document["optics"]["obscurers"][0])
    shadow["id"] = max(o["id"] for o in document["optics"]["obscurers"]) + 1000
    shadow["name"] = "structure"
    shadow["group"] = "structure"
    shadow["legs"] = ["after_primary"]
    document["optics"]["obscurers"].append(shadow)
    document["sha256"] = model_hash(document)
    blocked = OpticalModel(document).trace(photons, seed=3, direct=True)
    assert np.all(blocked["status"] == STATUS_NAMES.index("blocked"))
    assert np.all(blocked["terminal_surface"] == shadow["id"])


def test_camera_frame_of_a_dual_mirror_photon_by_hand():
    # Telescope frame: position (0.3, -0.2, 1.5) m, direction (0.1, 0.2, -0.97), vertex at 0.5 m.
    # The camera frame is a translation along z (z relative to the vertex); the direction is kept.
    position, direction = _core.camera_frame(
        np.array([[0.3, -0.2, 1.5]]), np.array([[0.1, 0.2, -0.97]]), vertex_z_m=0.5
    )
    np.testing.assert_allclose(position, [[0.3, -0.2, 1.0]], rtol=0, atol=1e-15)
    np.testing.assert_allclose(direction, [[0.1, 0.2, -0.97]], rtol=0, atol=1e-15)


def test_camera_frame_of_a_single_mirror_photon_is_unchanged():
    position, direction = _core.camera_frame(
        np.array([[0.3, -0.2, 1.5]]), np.array([[0.1, 0.2, 0.97]])
    )
    np.testing.assert_array_equal(position, [[0.3, -0.2, 1.5]])
    np.testing.assert_array_equal(direction, [[0.1, 0.2, 0.97]])


def test_camera_frame_needs_matching_rows():
    with pytest.raises(ValueError, match="same number of rows"):
        _core.camera_frame(np.zeros((2, 3)), np.zeros((1, 3)))


@pytest.mark.parametrize("records_files", [segmented(), dual()], ids=["single", "dual"])
def test_camera_frame_emitter_keeps_the_hit_on_the_focal_surface(records_files):
    model = model_of(records_files)
    camera = model.focal_surface_z_m
    emitter = {
        "seed": 3,
        "position_m": (0.05, 0.0, 0.0),
        "intensity": ([0.0, 2.0, 2.001], [1.0, 1.0, 0.0]),
        "disk": ((0.0, 0.0, camera), (0.0, 0.0, 1.0), 0.5),
        "first_id": 0,
        "direct": True,
    }
    telescope = model.trace_emitter(2e6, **emitter)
    camera_photons = model.trace_emitter(2e6, frame="camera", **emitter)
    assert len(telescope["weight"]) > 0
    # Oracle: the camera frame is T translated along z by the focal-surface vertex. The photon
    # stays at its hit (no move to the vertex plane, as in trace-stream), so z is the sag of a
    # curved focal surface; direction and time are kept for single and dual mirrors.
    expected_position = telescope["position_m"] - np.array([0.0, 0.0, camera])
    expected_direction = telescope["direction"]
    time_ns = telescope["time_ns"]
    np.testing.assert_allclose(camera_photons["position_m"], expected_position, rtol=0, atol=1e-12)
    np.testing.assert_allclose(camera_photons["direction"], expected_direction, rtol=0, atol=1e-12)
    np.testing.assert_allclose(camera_photons["time_ns"], time_ns, rtol=0, atol=1e-9)
    np.testing.assert_array_equal(camera_photons["weight"], telescope["weight"])
    np.testing.assert_array_equal(camera_photons["wavelength_nm"], telescope["wavelength_nm"])


def test_emitter_frame_must_be_known():
    model = model_of(segmented())
    with pytest.raises(ModelError, match="frame must be one of"):
        next(
            model.trace_emitter_blocks(
                1.0, seed=1, position_m=(0, 0, 0), intensity=([0, 90], [1, 1]), frame="sky"
            )
        )


def test_emitter_gaussian_spectrum():
    model = model_of(segmented())
    options = dict(
        seed=7,
        position_m=(0.0, 0.0, -10.0),
        intensity=([0.0, 90.0], [1.0, 1.0]),
        wavelength_nm=365.0,
        wavelength_fwhm_nm=10.0,
    )
    photons = model.emitter_photons(5_000_000, **options)["wavelength_nm"]
    assert abs(np.mean(photons) - 365.0) < 0.2
    assert abs(np.std(photons) - 10.0 / 2.35482) < 0.2
    with pytest.raises(ValueError, match="FWHM"):
        model.emitter_photons(1, **(options | {"wavelength_fwhm_nm": -1.0}))
    spectrum = ([350.0, 380.0], [1.0, 1.0])
    with pytest.raises(ValueError, match="cannot be combined"):
        model.emitter_photons(1, **(options | {"spectrum": spectrum}))
    with pytest.raises(ValueError, match="cannot be combined"):
        next(model.trace_emitter_blocks(1, **(options | {"spectrum": spectrum})))
    blocks = list(
        model.trace_emitter_blocks(1_000, block_size=250, **(options | {"wavelength_fwhm_nm": 0.0}))
    )
    assert len(blocks) >= 1
    assert all("wavelength_nm" in block for block in blocks)
