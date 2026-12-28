"""A dish flasher inside the telescope, from the source to the camera and to sim_telarray input.

``obdeect sources run flasher --type dish --frame telescope`` writes telescope-frame photons at
the flasher with the run key ``source_inside_telescope``; ``obdeect ray-tracing trace-stream``
traces them through the camera window to the camera; ``obdeect camera run`` and
``obdeect stream to-simtel`` (single mirror, Bypass_Optics=1) accept the result.
"""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from obdeect.ray_tracing.compile import optical_model_from_records
from telescopes import window_records

SRC = Path(__file__).resolve().parents[3]
CAMERA = SRC / "camera/examples/hex7/camera.json"


@pytest.fixture(scope="module")
def cli():
    beside = Path(sys.executable).with_name("obdeect")
    path = str(beside) if beside.exists() else shutil.which("obdeect")
    if path is None:
        if os.environ.get("OBDEECT_REQUIRE_TOOLS") == "1":
            pytest.fail("the obdeect command is not installed")
        pytest.skip("the obdeect command is not installed")
    return path


def obdeect(cli, *arguments):
    result = subprocess.run([cli, *map(str, arguments)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result.stdout + result.stderr


def test_flasher_inside_the_telescope_reaches_the_camera(cli, tmp_path):
    records, files = window_records()
    model = optical_model_from_records(
        records,
        files.__getitem__,
        configuration_seed=1,
        propagation_group_index=1.0,
        camera_window="sphere",
    )
    model_path = tmp_path / "telescope.json"
    model.save(model_path)
    plane_z = model.document["optics"]["focal_surface"]["plane_z_m"]
    flasher, traced = tmp_path / "flasher.pst", tmp_path / "traced.pst"
    err = obdeect(
        cli,
        *("sources", "run", "flasher", "--type", "dish", "--frame", "telescope"),
        *("--position", "0,0,1", "--camera-z", plane_z, "--camera-radius", 0.3),
        *("--observation-level", 2150, "--spectrum", "fixed:wavelength_nm=400"),
        *("--photons", "2e7", "--events", 2, "--seed", 5, "-o", flasher),
    )
    rows = int(re.search(r"rows (\d+)", err).group(1))
    assert rows > 10000
    err = obdeect(
        cli, "ray-tracing", "trace-stream", "--model", model_path, "--seed", 7, "-i", flasher,
        "-o", traced,
    )  # fmt: skip
    found = re.search(r"(\d+) photons in, (\d+) out", err)
    # The window at normal incidence: 0.91 internal transmittance and two Fresnel surfaces.
    assert int(found.group(1)) == rows
    assert int(found.group(2)) / rows == pytest.approx(0.91 * 0.96**2, abs=0.02)

    # An opaque camera filter: the camera skips it because the traced window is applied.
    camera = json.loads(CAMERA.read_text())
    camera["detection"]["filter"] = {"u": [0.0, 1.0], "v": [300.0, 600.0], "values": [0.0] * 4}
    camera_path = tmp_path / "camera.json"
    camera_path.write_text(json.dumps(camera))
    events = tmp_path / "events.npz"
    err = obdeect(cli, "camera", "run", camera_path, "-i", traced, "--seed", 3, "--output",
                  events)  # fmt: skip
    assert "2 telescope events" in err
    with np.load(events) as data:
        assert int(np.sum(data["photoelectrons_primary"])) > 0

    camera_map = tmp_path / "cam.txt"
    camera_map.write_text("1 1 0.0\n")
    simtel = tmp_path / "flasher.simtel"
    err = obdeect(
        cli, "stream", "to-simtel", "--camera-map", camera_map, "--bypass-optics", 1, traced,
        "-o", simtel,
    )  # fmt: skip
    assert "telescope 1: camera frame, mirror class 1, Bypass_Optics=1" in err
    assert simtel.stat().st_size > 0
