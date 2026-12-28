"""Calibration presets (flasher, led, point-source, beam-scan): run descriptions from arguments."""

import argparse
import math

import pytest
from obdeect.sources.presets import beam_scan, flasher, led, point_source

RUN = ["--observation-level", "2150", "--spectrum", "fixed:wavelength_nm=400"]


def parse(module, argv):
    parser = argparse.ArgumentParser()
    module.add_arguments(parser)
    return parser.parse_args(RUN + argv)


def drop(argv, option, count=1):
    """argv without ``option`` and its ``count`` values."""
    index = argv.index(option)
    return argv[:index] + argv[index + 1 + count :]


def assert_normalizes(description):
    """normalize() accepts the description when the config module exists."""
    config = pytest.importorskip("obdeect.sources.config")
    normalized = config.normalize(description)
    assert normalized["events"]


def close(a, b):
    return all(math.isclose(x, y, abs_tol=1e-9) for x, y in zip(a, b, strict=True))


# flasher ----------------------------------------------------------------------------------


DISH = [
    "--type",
    "dish",
    "--photons",
    "1e6",
    "2e6",
    "--events",
    "2",
    "--position",
    "0.1,0.2,-1.5",
    "--camera-radius",
    "1.2",
]
SECONDARY = [
    "--type",
    "secondary",
    "--photons",
    "1e6",
    "--flasher-offset",
    "0.2",
    "--flasher-depth",
    "0.03",
    "--flasher-inclination",
    "0",
    "--mirror-camera-distance",
    "3.5",
    "--fiducial-radius",
    "1.1",
]


def test_flasher_dish_structure():
    d = flasher.build(parse(flasher, DISH))
    assert d["run"]["frame"] == "camera"
    assert d["telescopes"] == [{"id": 1, "position_m": [0.0, 0.0, 0.0], "radius_m": 1.2}]
    assert len(d["events"]) == 2  # one per photon value
    for event, photons in zip(d["events"], [1e6, 2e6], strict=True):
        assert event["repeat"] == 2
        (em,) = event["emissions"]
        assert em["kind"] == "point"
        assert em["photons"] == photons
        assert em["position_m"] == [0.1, 0.2, -1.5]
        assert em["axis"] == [0.0, 0.0, 1.0]
        assert em["to_plane_z0"] is True
        assert em["target"] == "auto"
        assert em["time_offset_ns"] == 0.0
    assert_normalizes(d)


LIGHT_SOURCE_TRUTH = {
    "primary_id": 1,
    "energy_gev": 1e-9,
    "zenith_rad": 0.0,
    "azimuth_rad": math.pi,
    "first_interaction_m": 2150.0,
    "core_x_m": [0.0],
    "core_y_m": [0.0],
}


@pytest.mark.parametrize(
    "argv",
    [
        DISH,
        DISH + ["--frame", "telescope", "--camera-z", "1.0"],
        SECONDARY,
        SECONDARY + ["--fire", "alternate", "--events", "2"],
    ],
    ids=["dish-camera", "dish-telescope", "secondary", "secondary-alternate"],
)
def test_flasher_events_carry_light_source_truth(argv):
    # sim_telarray's light-source record (IactLightEmission.cc): the camera writes MC truth.
    d = flasher.build(parse(flasher, argv))
    for event in d["events"]:
        truth = {key: event["metadata"][key] for key in LIGHT_SOURCE_TRUTH}
        assert truth == LIGHT_SOURCE_TRUTH
    assert_normalizes(d)


def test_flasher_dish_rejects_position_on_the_camera_side():
    # The camera-frame photons travel towards +z: a dish at z >= 0 cannot reach the camera plane.
    with pytest.raises(ValueError, match="z must be negative"):
        flasher.build(parse(flasher, DISH[:-3] + ["0.1,0.2,1.5"] + DISH[-2:]))
    with pytest.raises(ValueError, match="z must be negative"):
        flasher.build(parse(flasher, DISH[:-3] + ["0.1,0.2,0"] + DISH[-2:]))


def test_flasher_dish_rejects_missing_geometry():
    with pytest.raises(ValueError, match="--position"):
        flasher.build(parse(flasher, drop(DISH, "--position")))
    with pytest.raises(ValueError, match="--camera-radius"):
        flasher.build(parse(flasher, drop(DISH, "--camera-radius")))


def test_flasher_dish_rejects_secondary_options():
    with pytest.raises(ValueError, match="--flasher-offset applies only to --type secondary"):
        flasher.build(parse(flasher, DISH + ["--flasher-offset", "0.2"]))


def test_flasher_dish_emission_altitude_is_optional():
    # Without the option the run has no emission altitude (to-simtel uses the observation level).
    assert "emission_altitude_m" not in flasher.build(parse(flasher, DISH))["run"]
    d = flasher.build(parse(flasher, DISH + ["--emission-altitude", "2166"]))
    assert d["run"]["emission_altitude_m"] == 2166.0
    assert d["run"]["frame"] == "camera"
    assert d["run"]["observation_level_m"] == 2150.0
    assert_normalizes(d)


def test_flasher_emission_altitude_is_dish_only():
    with pytest.raises(ValueError, match="--emission-altitude applies only to --type dish"):
        flasher.build(parse(flasher, SECONDARY + ["--emission-altitude", "2166"]))


# The dish flasher in the telescope frame: a flasher 1 m above the dish centre, the camera plane at
# z = 8.5 m (single mirror).
DISH_T = [
    "--type",
    "dish",
    "--frame",
    "telescope",
    "--photons",
    "1e6",
    "--position",
    "0.1,0.2,1.0",
    "--camera-z",
    "8.5",
    "--camera-radius",
    "0.3",
]


def test_flasher_dish_telescope_frame_structure():
    d = flasher.build(parse(flasher, DISH_T))
    assert d["run"]["frame"] == "telescope"
    assert d["run"]["metadata"] == {"source_inside_telescope": 1}
    assert d["telescopes"] == [{"id": 1, "position_m": [0.0, 0.0, 0.0], "radius_m": 0.3}]
    ((em,),) = [e["emissions"] for e in d["events"]]
    assert em["position_m"] == [0.1, 0.2, 1.0]
    assert em["axis"] == [0.0, 0.0, 1.0]
    assert em["to_plane_z0"] is False
    assert em["target"] == {
        "kind": "disc",
        "centre_m": [0.0, 0.0, 8.5],
        "normal": [0.0, 0.0, 1.0],
        "radius_m": 0.3,
    }
    # Only the atmosphere: the ray tracer sets the telescope factors.
    assert status_names(d) == {"atmosphere"}
    assert_normalizes(d)


def test_flasher_dish_telescope_frame_points_down_above_the_camera():
    # Dual mirror: the camera plane lies below the flasher, so the emission points down.
    argv = DISH_T[:-5] + ["0,0,3.0", "--camera-z", "2.5"] + DISH_T[-2:]
    (em,) = flasher.build(parse(flasher, argv))["events"][0]["emissions"]
    assert em["axis"] == [0.0, 0.0, -1.0]
    assert em["target"]["centre_m"] == [0.0, 0.0, 2.5]


def test_flasher_dish_camera_frame_is_the_default():
    d = flasher.build(parse(flasher, DISH))
    assert d["run"]["frame"] == "camera"
    assert "metadata" not in d["run"]
    assert d == flasher.build(parse(flasher, DISH + ["--frame", "camera"]))


def test_flasher_dish_telescope_frame_options():
    with pytest.raises(ValueError, match="--camera-z with --frame telescope"):
        flasher.build(parse(flasher, drop(DISH_T, "--camera-z")))
    with pytest.raises(ValueError, match="--camera-z applies only to --frame telescope"):
        flasher.build(parse(flasher, DISH + ["--camera-z", "8.5"]))
    with pytest.raises(ValueError, match="--camera-radius"):
        flasher.build(parse(flasher, drop(DISH_T, "--camera-radius")))
    with pytest.raises(ValueError, match="--camera-radius must be positive"):
        flasher.build(parse(flasher, DISH_T[:-1] + ["0"]))
    with pytest.raises(ValueError, match="must differ from --camera-z"):
        flasher.build(parse(flasher, DISH_T[:-5] + ["0,0,8.5"] + DISH_T[-4:]))
    with pytest.raises(ValueError, match="--frame, --camera-z applies only to --type dish"):
        flasher.build(parse(flasher, SECONDARY + ["--frame", "telescope", "--camera-z", "1"]))


def test_flasher_dish_telescope_frame_stream(tmp_path):
    # The photons stay at the emission point (column z), aim at the camera disc, and the run
    # record carries the key; --emission-altitude writes zem.
    stream = pytest.importorskip("obdeect.stream")
    run = pytest.importorskip("obdeect.sources.run")
    argv = DISH_T[:5] + ["1e8"] + DISH_T[6:] + ["--emission-altitude", "2151"]
    path = tmp_path / "flasher.pst"
    summary = run.write(flasher.build(parse(flasher, argv)), path, seed=3)
    assert summary["rows"] > 1000
    records = list(stream.Reader(str(path)))
    (run_record,) = [r for r in records if r["type"] == "run"]
    assert run_record["metadata"]["source_inside_telescope"] == 1
    (telescope,) = [r for r in records if r["type"] == "telescope"]
    assert telescope["metadata"]["frame"] == 2
    columns = [r["columns"] for r in records if r["type"] == "photons"]
    for c in columns:
        assert all(abs(v - 1.0) < 1e-6 for v in c["z"])
        assert all(abs(x - 0.1) < 1e-6 for x in c["x"])
        assert all(v == 2151.0 for v in c["zem"])
        # Each direction reaches the disc of radius 0.3 m at z = 8.5 m.
        for cx, cy, cz in zip(c["cx"], c["cy"], c["cz"], strict=True):
            assert cz > 0.0
            path_m = 7.5 / cz
            assert math.hypot(0.1 + path_m * cx, 0.2 + path_m * cy) <= 0.3 + 1e-5


def test_flasher_secondary_structure_and_positions():
    d = flasher.build(parse(flasher, SECONDARY))
    assert d["run"]["frame"] == "telescope"
    assert d["telescopes"][0]["radius_m"] == 1.1
    (event,) = d["events"]
    assert event["repeat"] == 1
    assert len(event["emissions"]) == 4
    expected = [(0.2, 0.2), (0.2, -0.2), (-0.2, 0.2), (-0.2, -0.2)]
    for em, (x, y) in zip(event["emissions"], expected, strict=True):
        assert close(em["position_m"], [x, y, 3.53])
        assert em["target"] == "auto"
        assert em["to_plane_z0"] is False
    # inclination 0 deg: altitude -90 deg, every flasher points down
    for em in event["emissions"]:
        assert close(em["axis"], [0.0, 0.0, -1.0])
    assert_normalizes(d)


def test_flasher_secondary_delays_and_fire_modes():
    d = flasher.build(parse(flasher, SECONDARY + ["--delays", "0", "10", "20", "30"]))
    assert [em["time_offset_ns"] for em in d["events"][0]["emissions"]] == [0, 10, 20, 30]

    d = flasher.build(
        parse(
            flasher, SECONDARY + ["--fire", "3", "--events", "3", "--delays", "0", "10", "20", "30"]
        )
    )
    (event,) = d["events"]
    assert event["repeat"] == 3
    (em,) = event["emissions"]
    assert em["time_offset_ns"] == 20.0
    assert em["position_m"][:2] == pytest.approx([-0.2, 0.2])

    d = flasher.build(parse(flasher, SECONDARY + ["--fire", "alternate", "--events", "5"]))
    assert len(d["events"]) == 5
    fired = [event["metadata"]["flashers"][0] for event in d["events"]]
    assert fired == [1.0, 2.0, 3.0, 4.0, 1.0]
    assert all(len(event["emissions"]) == 1 and event["repeat"] == 1 for event in d["events"])


def test_flasher_events_per_photon_value():
    argv = drop(DISH, "--events") + ["--events", "300000", "1"]
    d = flasher.build(parse(flasher, argv))
    assert [(e["repeat"], e["emissions"][0]["photons"]) for e in d["events"]] == [
        (300000, 1e6),
        (1, 2e6),
    ]
    assert_normalizes(d)

    d = flasher.build(parse(flasher, SECONDARY + ["--photons", "1e6", "2e6", "--events", "3", "2"]))
    assert [e["repeat"] for e in d["events"]] == [3, 2]
    d = flasher.build(
        parse(
            flasher,
            SECONDARY + ["--photons", "1e6", "2e6", "--fire", "alternate", "--events", "2", "3"],
        )
    )
    assert [e["emissions"][0]["photons"] for e in d["events"]] == [1e6, 1e6, 2e6, 2e6, 2e6]


@pytest.mark.parametrize(
    ("events", "match"),
    [
        (["1", "2", "3"], "one count or one per --photons value"),
        (["0"], "at least 1"),
        (["2", "0"], "at least 1"),
    ],
)
def test_flasher_rejects_invalid_event_counts(events, match):
    argv = drop(DISH, "--events") + ["--events", *events]
    with pytest.raises(ValueError, match=match):
        flasher.build(parse(flasher, argv))


def test_flasher_secondary_rejects_missing_geometry():
    for option in [
        "--flasher-offset",
        "--flasher-depth",
        "--flasher-inclination",
        "--mirror-camera-distance",
        "--fiducial-radius",
    ]:
        with pytest.raises(ValueError, match=option):
            flasher.build(parse(flasher, drop(SECONDARY, option)))


def test_flasher_secondary_rejects_dish_options():
    with pytest.raises(ValueError, match="--position applies only to --type dish"):
        flasher.build(parse(flasher, SECONDARY + ["--position", "0,0,1"]))


def test_flasher_requires_photons_and_observation_level():
    with pytest.raises(SystemExit):
        parse(flasher, drop(DISH, "--photons", 2))
    parser = argparse.ArgumentParser()
    flasher.add_arguments(parser)
    with pytest.raises(SystemExit):
        parser.parse_args(["--photons", "1", "--spectrum", "fixed:wavelength_nm=400"])


# led --------------------------------------------------------------------------------------


CAMERA = """\
# test camera
Rotate 0
Pixtype 1
Pixel 0 1 0.0 0.0
Pixel 1 1 10.0 0.0
Pixel 2 1 0.0 20.0
Pixel 3 1 10.0 20.0
Pixel 4 1 -10.0 0.0
Trigger of 0 [1] 2
Trigger of 2 3 [4]
"""

LED = ["--photons", "1e3", "--camera-radius", "1.2", "--mirror-class", "1"]


@pytest.fixture
def camera_file(tmp_path):
    path = tmp_path / "camera.dat"
    path.write_text(CAMERA)
    return str(path)


def test_led_single_list_all_pixels(camera_file):
    d = led.build(parse(led, ["--camera-file", camera_file, "--use", "1 2", "--events", "2"] + LED))
    assert d["run"]["frame"] == "camera"
    (event,) = d["events"]
    assert event["repeat"] == 2
    assert event["metadata"]["pixels"] == [1.0, 2.0]
    assert [em["position_m"] for em in event["emissions"]] == [[0.1, 0.0, 0.0], [0.0, 0.2, 0.0]]
    assert all(em["kind"] == "point" and em["target"] == "auto" for em in event["emissions"])
    assert all(em["angular"] == {"kind": "cone", "angle_deg": 0.0} for em in event["emissions"])
    # Camera-frame photons travel towards the camera plane (+z, cz > 0).
    assert all(em["axis"] == [0.0, 0.0, 1.0] for em in event["emissions"])
    assert_normalizes(d)


def test_led_mirror_class_2_emits_in_the_t_aligned_camera_frame(camera_file):
    # Dual mirror: the camera frame is the telescope frame translated along z, so a pixel at (x, y)
    # is emitted from (x, y, 0) (not rotated) and the light travels along -z (cz < 0), the natural
    # direction of a dual-mirror photon (docs/stream/format.md).
    d = led.build(
        parse(
            led,
            ["--camera-file", camera_file, "--use", "1 2", "--events", "1"]
            + ["--photons", "1e3", "--camera-radius", "1.2", "--mirror-class", "2"],
        )
    )
    emissions = d["events"][0]["emissions"]
    assert [em["position_m"] for em in emissions] == [[0.1, 0.0, 0.0], [0.0, 0.2, 0.0]]
    assert all(em["axis"] == [0.0, 0.0, -1.0] for em in emissions)


def test_led_distance_to_camera_puts_the_leds_in_front_of_the_camera_plane(camera_file):
    args = ["--camera-file", camera_file, "--use", "1 2", "--events", "1"]
    args += ["--photons", "1e3", "--camera-radius", "1.2", "--mirror-class", "2"]
    d = led.build(parse(led, args + ["--distance-to-camera", "0.05"]))
    emissions = d["events"][0]["emissions"]
    # Dual mirror: the LEDs are on the light side (z = +distance) and emit along -z.
    assert [em["position_m"] for em in emissions] == [[0.1, 0.0, 0.05], [0.0, 0.2, 0.05]]
    assert all(em["axis"] == [0.0, 0.0, -1.0] for em in emissions)
    for bad in ("-0.1", "nan"):
        with pytest.raises(ValueError, match="distance-to-camera"):
            led.build(parse(led, args + ["--distance-to-camera", bad]))


def test_led_mirror_class_is_required(camera_file):
    with pytest.raises(SystemExit):
        parse(led, drop(["--camera-file", camera_file, "--use", "1"] + LED, "--mirror-class"))
    with pytest.raises(SystemExit):
        parse(led, ["--camera-file", camera_file, "--use", "1"] + LED[:-1] + ["3"])


def test_led_trigger_groups(camera_file):
    d = led.build(parse(led, ["--camera-file", camera_file, "--use-trg-all"] + LED))
    assert [e["metadata"]["pixels"] for e in d["events"]] == [[0.0, 2.0], [2.0, 3.0]]
    assert d["events"][0]["emissions"][0]["position_m"] == [0.0, 0.0, 0.0]


def test_led_trigger_random_groups_are_deterministic(camera_file):
    argv = ["--camera-file", camera_file, "--use-trg-rand", "5", "--seed", "7"] + LED
    first = led.build(parse(led, argv))
    second = led.build(parse(led, argv))
    assert first == second
    assert len(first["events"]) == 5


def test_led_require_combinations(camera_file):
    d = led.build(
        parse(led, ["--camera-file", camera_file, "--use", "+0 1 2", "--require", "2"] + LED)
    )
    # required pixel 0 plus each one of 1 and 2, in list order
    assert [e["metadata"]["pixels"] for e in d["events"]] == [[0.0, 1.0], [0.0, 2.0]]


def test_led_require_random_pixels(camera_file):
    argv = [
        "--camera-file",
        camera_file,
        "--use",
        "0 1 2 3",
        "--require",
        "2",
        "--random",
        "--events",
        "4",
    ] + LED
    d = led.build(parse(led, argv))
    assert len(d["events"]) == 4
    for event in d["events"]:
        pixels = event["metadata"]["pixels"]
        assert len(pixels) == 2 and len(set(pixels)) == 2


def test_led_slaves_add_emissions(camera_file):
    d = led.build(parse(led, ["--camera-file", camera_file, "--use", "0 [4]", "--slaves"] + LED))
    (event,) = d["events"]
    assert event["metadata"]["pixels"] == [0.0]
    assert [em["position_m"][0] for em in event["emissions"]] == [0.0, -0.1]


def test_led_rejects_bad_input(camera_file):
    with pytest.raises(ValueError, match="not defined in the camera file"):
        led.build(parse(led, ["--camera-file", camera_file, "--use", "9"] + LED))
    with pytest.raises(ValueError, match="random needs"):
        led.build(parse(led, ["--camera-file", camera_file, "--use", "0 1", "--random"] + LED))
    with pytest.raises(SystemExit):
        parse(led, ["--camera-file", camera_file, "--use", "0", "--use-trg-all"] + LED)
    with pytest.raises(SystemExit):
        parse(led, ["--camera-file", camera_file, "--use", "0"] + ["--photons", "1"])


# point-source -----------------------------------------------------------------------------


POINT = [
    "--position",
    "100,0,1000",
    "--photons",
    "1e6",
    "2e6",
    "--events",
    "3",
    "--telescope-radius",
    "12.5",
    "--direction",
    "0,0,-2",
]


def test_point_source_structure():
    d = point_source.build(parse(point_source, POINT))
    assert d["run"]["frame"] == "sky"
    assert d["telescopes"] == [{"id": 1, "position_m": [0.0, 0.0, 0.0], "radius_m": 12.5}]
    assert [e["emissions"][0]["photons"] for e in d["events"]] == [1e6, 2e6]
    assert all(e["repeat"] == 3 for e in d["events"])
    em = d["events"][0]["emissions"][0]
    assert em["kind"] == "point"
    assert em["position_m"] == [100.0, 0.0, 1000.0]
    assert em["axis"] == [0.0, 0.0, -1.0]
    assert em["target"] == "auto"
    assert_normalizes(d)


def test_point_source_default_direction_and_profile():
    argv = [a for a in POINT if a not in ("--direction", "0,0,-2")]
    em = point_source.build(parse(point_source, argv))["events"][0]["emissions"][0]
    assert em["axis"] == [0.0, 0.0, -1.0]
    assert em["angular"] == {"kind": "isotropic"}


def test_point_source_rejects_zero_direction_and_missing_radius():
    with pytest.raises(ValueError, match="direction"):
        point_source.build(
            parse(point_source, drop(POINT, "--direction") + ["--direction", "0,0,0"])
        )
    with pytest.raises(SystemExit):
        parse(point_source, drop(POINT, "--telescope-radius"))


# beam-scan --------------------------------------------------------------------------------


SCAN = [
    "--camera-radius",
    "1.23",
    "--scan-start",
    "0.1",
    "0.05",
    "--scan-extent-x",
    "0.35",
    "--scan-extent-y",
    "0.25",
    "--scan-step",
    "0.1",
    "--height",
    "0.06",
    "--photons-per-position",
    "100",
]


def test_beam_scan_structure():
    d = beam_scan.build(parse(beam_scan, SCAN))
    assert d["run"]["frame"] == "sky"
    assert d["telescopes"][0]["radius_m"] == 1.23
    (event,) = d["events"]
    # x line: 0.1, 0.2, 0.3, 0.4 (< 0.45); y line from the start: 0.15, 0.25 (start once)
    positions = [em["position_m"] for em in event["emissions"]]
    assert len(positions) == 6
    assert positions[0] == pytest.approx([0.1, 0.05, 0.06])
    assert positions[4] == pytest.approx([0.1, 0.15, 0.06])
    assert positions[-1] == pytest.approx([0.1, 0.25, 0.06])
    assert all(em["target"] == "none" and em["photons"] == 100.0 for em in event["emissions"])
    assert all(em["axis"] == [0.0, 0.0, -1.0] for em in event["emissions"])
    assert_normalizes(d)


def test_beam_scan_beam_direction():
    up = beam_scan.build(parse(beam_scan, SCAN + ["--beam-zenith", "0"]))
    assert all(em["axis"] == [0.0, 0.0, 1.0] for em in up["events"][0]["emissions"])
    tilted = beam_scan.build(
        parse(beam_scan, SCAN + ["--beam-zenith", "120", "--beam-azimuth", "90"])
    )
    axis = tilted["events"][0]["emissions"][0]["axis"]
    assert axis[2] == pytest.approx(-0.5)
    assert axis[1] == pytest.approx(-math.sqrt(3) / 2)  # azimuth 90 deg is -y (east)
    assert_normalizes(up)
    horizontal = beam_scan.build(parse(beam_scan, SCAN + ["--beam-zenith", "90"]))
    assert all(
        em["axis"] == pytest.approx([1.0, 0.0, 0.0]) for em in horizontal["events"][0]["emissions"]
    )


def test_beam_scan_rejects_bad_scan_and_missing_options():
    with pytest.raises(ValueError, match="step"):
        beam_scan.build(parse(beam_scan, drop(SCAN, "--scan-step") + ["--scan-step", "0"]))
    for option, count in [
        ("--scan-step", 1),
        ("--height", 1),
        ("--scan-start", 2),
        ("--camera-radius", 1),
    ]:
        with pytest.raises(SystemExit):
            parse(beam_scan, drop(SCAN, option, count))


def test_point_source_telescope_list():
    argv = [a for a in POINT if a not in ("--telescope-radius", "12.5")]
    argv += ["--telescope", "0,0,0,12", "--telescope", "100,0,2,6"]
    d = point_source.build(parse(point_source, argv))
    assert [t["position_m"] for t in d["telescopes"]] == [[0.0, 0.0, 0.0], [100.0, 0.0, 2.0]]
    assert [t["radius_m"] for t in d["telescopes"]] == [12.0, 6.0]
    assert_normalizes(d)


def test_beam_scan_includes_the_end_point_and_is_robust_to_rounding():
    # 2.1 / 0.7 = 3.0000000000000004 and 1.4 / 0.7 = 2.0: the same rule gives the end point.
    x = [p[0] for p in beam_scan.scan_positions((0.0, 0.0), 2.1, 0.0, 0.7)]
    assert x == pytest.approx([0.0, 0.7, 1.4, 2.1])
    x = [p[0] for p in beam_scan.scan_positions((0.0, 0.0), 1.4, 0.0, 0.7)]
    assert x == pytest.approx([0.0, 0.7, 1.4])
    assert beam_scan.scan_positions((1.0, 2.0), 0.0, 0.0, 0.5) == [(1.0, 2.0)]
    y = beam_scan.scan_positions((0.0, 0.0), 0.0, 0.3, 0.1)
    assert len(y) == 4  # 0.3 / 0.1 = 2.9999999999999996


def test_flasher_secondary_rejects_inclination_with_an_isotropic_profile():
    inclined = SECONDARY[: SECONDARY.index("--flasher-inclination") + 1] + ["2"]
    inclined += SECONDARY[SECONDARY.index("--flasher-inclination") + 2 :]
    with pytest.raises(ValueError, match="no effect with an isotropic"):
        flasher.build(parse(flasher, inclined))
    d = flasher.build(parse(flasher, [*inclined, "--angular", "cone:angle_deg=20"]))
    assert d["events"][0]["emissions"][0]["axis"][2] > -1.0


REAL_CAMERA = """\
# excerpt in the form of sim_telarray camera files
Rotate 0
DefaultTrigger Majority
FlipX
Pixel 0 1 10.0 5.0
Pixel 1 1 -10.0 5.0
Trigger  * of 0 +1
MajorityTrigger 2 of 0 1
"""


def test_led_camera_file_ignores_default_trigger_and_applies_flips(tmp_path):
    path = tmp_path / "camera.dat"
    path.write_text(REAL_CAMERA)
    pixels, triggers = led.read_camera(str(path), keep_slaves=False)
    assert triggers == ["0 +1", "0 1"]  # DefaultTrigger is not a group
    assert pixels == {0: (-10.0, 5.0), 1: (10.0, 5.0)}  # FlipX acts on the Pixel lines after it
    d = led.build(parse(led, ["--camera-file", str(path), "--use-trg-all"] + LED))
    assert len(d["events"]) == 2


def test_led_camera_file_rotates_like_sim_telarray(tmp_path):
    # sim_config.c:3037: x' = x cos(a) - y sin(a), y' = x sin(a) + y cos(a); the flips act first,
    # keywords are case-insensitive, the last Rotate line wins, wherever it stands in the file.
    path = tmp_path / "camera.dat"
    path.write_text("ROTATE 3\nFlip-Y\nPixel 0 1 10.0 5.0\nrotation 10.893\nPixel 1 1 -2.0 7.0\n")
    pixels, _ = led.read_camera(str(path), keep_slaves=False)
    a = math.radians(10.893)
    for pixel_id, (x, y) in {0: (10.0, -5.0), 1: (-2.0, -7.0)}.items():
        expected = (x * math.cos(a) - y * math.sin(a), x * math.sin(a) + y * math.cos(a))
        assert pixels[pixel_id] == pytest.approx(expected)


def test_flasher_depth_is_added_to_the_mirror_camera_distance_as_in_ff_gct():
    # ff-gct.cc:227: z = mirror-camera distance + flasher depth (positive depth is towards +z).
    deep = SECONDARY.copy()
    deep[deep.index("--flasher-depth") + 1] = "-0.05"
    z = flasher.build(parse(flasher, deep))["events"][0]["emissions"][0]["position_m"][2]
    assert z == pytest.approx(3.5 - 0.05)


# efficiency status of a source inside the telescope -----------------------------------------

INSIDE = "not on the light path (source inside the telescope)"
CAMERA_FACTORS = {
    "atmosphere",
    "mirror_reflectivity",
    "telescope_transmission",
    "telescope_transmission_constant",
}


def status_names(description):
    status = description["run"]["efficiency_status"]
    assert all(v == {"state": "applied", "source": INSIDE} for v in status.values())
    return set(status)


def test_dish_flasher_status_has_the_telescope_factors():
    d = flasher.build(parse(flasher, DISH))
    assert status_names(d) == CAMERA_FACTORS
    assert_normalizes(d)


def test_secondary_flasher_status_is_the_atmosphere_only():
    d = flasher.build(parse(flasher, SECONDARY))
    assert status_names(d) == {"atmosphere"}
    assert_normalizes(d)


def test_led_status_has_the_telescope_factors(camera_file):
    d = led.build(parse(led, ["--camera-file", camera_file, "--use", "1 2"] + LED))
    assert status_names(d) == CAMERA_FACTORS
    assert_normalizes(d)


def test_other_presets_write_no_status():
    d = point_source.build(parse(point_source, POINT))
    assert "efficiency_status" not in d["run"]


def test_status_is_written_before_the_first_event(tmp_path, camera_file):
    stream = pytest.importorskip("obdeect.stream")
    run = pytest.importorskip("obdeect.sources.run")
    d = led.build(parse(led, ["--camera-file", camera_file, "--use", "1 2"] + LED))
    path = tmp_path / "led.pst"
    run.write(d, path)
    records = [r for r in stream.Reader(str(path)) if r["type"] != "photons"]
    types = [r["type"] for r in records]
    assert types.index("efficiency_status") == types.index("run") + 1
    metadata = records[types.index("efficiency_status")]["metadata"]
    assert set(metadata["factors"].split(",")) == CAMERA_FACTORS
    assert metadata["atmosphere.state"] == "applied"


def test_config_rejects_an_unknown_status_state():
    config = pytest.importorskip("obdeect.sources.config")
    d = flasher.build(parse(flasher, SECONDARY))
    d["run"]["efficiency_status"] = {"atmosphere": {"state": "done", "source": "x"}}
    with pytest.raises(ValueError, match="efficiency_status.atmosphere.state"):
        config.normalize(d)
