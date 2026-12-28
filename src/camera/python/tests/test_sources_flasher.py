"""Sources-to-camera: a dish flasher stream goes into ``obdeect camera run``.

The flasher preset writes the efficiency status of a source inside the telescope.

Camera-frame photons travel towards the camera plane (cz > 0 at z = 0). The dish of
``obdeect sources run flasher --type dish`` sits at z < 0 and emits along +z, so the camera
accepts its stream; a stream whose photons travel away from the camera is rejected."""

import argparse
import os

import numpy as np
import obdeect.stream as obdeect_stream
import pytest
from test_cli import model_file  # noqa: F401  (fixture: the hex7 camera model file)

from conftest import UPSTREAM_STATUS, run


def _dish_stream(tmp_path, position):
    try:
        from obdeect.sources.presets import flasher
        from obdeect.sources.run import write
    except ImportError:
        if os.environ.get("OBDEECT_REQUIRE_TOOLS") == "1":
            raise
        pytest.skip("obdeect sources is not installed")
    parser = argparse.ArgumentParser()
    flasher.add_arguments(parser)
    argv = [
        "--observation-level", "2150",
        "--spectrum", "fixed:wavelength_nm=400",
        "--type", "dish",
        "--photons", "2e4",
        "--events", "2",
        "--position", position,
        "--camera-radius", "0.3",
    ]  # fmt: skip
    description = flasher.build(parser.parse_args(argv))
    output = tmp_path / "dish.pst"
    write(description, output, seed=11)
    return output


def test_dish_stream_runs_in_the_camera(tmp_path, model_file):  # noqa: F811
    stream = _dish_stream(tmp_path, "0,0,-1.6")
    output = tmp_path / "out.npz"
    assert run([str(model_file), str(stream), "--seed", "2", "--output", str(output)]) == 0
    with np.load(output) as data:
        # Light from the dish reaches the central pixels: primary photoelectrons are produced.
        assert int(np.sum(data["photoelectrons_primary"])) > 0


def test_dish_stream_eventio_has_light_source_mc_truth(tmp_path, model_file):  # noqa: F811
    # The flasher events carry the light-source record of sim_telarray, so the EventIO file has
    # the MC run header and an MC shower and MC event per flasher event (written with or without
    # a camera trigger), as sim_telarray writes them.
    from obdeect.camera import eventio

    stream = _dish_stream(tmp_path, "0,0,-1.6")
    simtel = tmp_path / "out.simtel"
    argv = [str(model_file), str(stream), "--seed", "2", "--eventio", str(simtel)]
    pointing = ["--pointing-zenith-deg", "0", "--pointing-azimuth-deg", "0"]
    assert run([*argv, *pointing, "--focal-length", "28"]) == 0
    data = eventio.read(simtel)
    assert {key: data["skipped"].get(key) for key in (2001, 2020, 2021)} == {
        2001: 1,
        2020: 2,
        2021: 2,
    }
    assert data["calibration_events"] == []


def test_led_stream_runs_in_the_camera(tmp_path, model_file):  # noqa: F811
    try:
        from obdeect.sources.presets import led
        from obdeect.sources.run import write
    except ImportError:
        if os.environ.get("OBDEECT_REQUIRE_TOOLS") == "1":
            raise
        pytest.skip("obdeect sources is not installed")
    camera_file = tmp_path / "camera.dat"
    camera_file.write_text("Pixel 0 1 0.0 0.0\nPixel 1 1 1.0 0.0\nTrigger of 0 1\n")
    parser = argparse.ArgumentParser()
    led.add_arguments(parser)
    argv = [
        "--observation-level", "2150",
        "--spectrum", "fixed:wavelength_nm=400",
        "--camera-file", str(camera_file),
        "--use", "0 1",
        "--mirror-class", "1",
        "--distance-to-camera", "1.6",
        "--photons", "2e4",
        "--events", "2",
        "--camera-radius", "0.3",
    ]  # fmt: skip
    stream = tmp_path / "led.pst"
    write(led.build(parser.parse_args(argv)), stream, seed=11)
    output = tmp_path / "out.npz"
    assert run([str(model_file), str(stream), "--seed", "2", "--output", str(output)]) == 0
    with np.load(output) as data:
        assert int(np.sum(data["photoelectrons_primary"])) > 0


def test_camera_rejects_photons_travelling_away(tmp_path, model_file, capsys):  # noqa: F811
    # The old dish sign (dish at z > 0 emitting along -z, cz < 0) is not accepted by the camera.
    columns = {
        "x": np.zeros(4, np.float32),
        "y": np.zeros(4, np.float32),
        "cx": np.zeros(4, np.float32),
        "cy": np.zeros(4, np.float32),
        "cz": np.full(4, -1.0, np.float32),
        "t": np.zeros(4, np.float32),
        "w": np.full(4, 2000.0, np.float32),
        "wavelength": np.full(4, 400.0, np.float32),
    }
    stream = tmp_path / "away.pst"
    with obdeect_stream.Writer(str(stream), "pytest") as writer:
        writer.write("run", {"run_number": 1})
        writer.write("efficiency_status", UPSTREAM_STATUS)
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1, "frame": 3})
        writer.write_photons(1, "camera", 0, columns)
        writer.write("telescope_end", {"telescope_id": 1, "photons": 8000.0})
        writer.write("event_end", {})
        writer.write("run_end", {})
    output = tmp_path / "out.npz"
    assert run([str(model_file), str(stream), "--seed", "2", "--output", str(output)]) == 1
    assert "cz" in capsys.readouterr().err
