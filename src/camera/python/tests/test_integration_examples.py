"""The chained examples of the sources, propagation, ray-tracing and camera components run."""

import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

SRC = Path(__file__).resolve().parents[3]
PROPAGATION = SRC / "propagation/examples/ground"
TELESCOPE = SRC / "ray_tracing/examples/telescope.json"
CAMERA = SRC / "camera/examples/hex7/camera.json"
CLI = Path(sys.executable).parent / "obdeect"

pytestmark = pytest.mark.integration


def obdeect(*arguments):
    result = subprocess.run([CLI, *map(str, arguments)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result.stdout + result.stderr


def test_examples_chain_from_source_to_camera(tmp_path):
    point_source = tmp_path / "point-source.pst"
    ground = tmp_path / "ground.pst"
    camera_stream = tmp_path / "camera.pst"
    events = tmp_path / "events.npz"

    err = obdeect(
        *("sources", "run", "point-source", "--observation-level", 2000),
        *("--spectrum", "fixed:wavelength_nm=400", "--position", "0,0,10000"),
        *("--photons", "1e12", "--events", 5, "--telescope-radius", 2, "-o", point_source),
    )
    assert "events 5, rows 50000" in err
    obdeect(
        *("propagation", "run", "--transmission", PROPAGATION / "atm_trans_2000.dat"),
        *("--profile", PROPAGATION / "atmprof.dat", "--site-altitude", 2000, "--pathlen", 0),
        *("--seed", 1, "-i", point_source, "-o", ground),
    )
    err = obdeect(
        *("ray-tracing", "trace-stream", "--model", TELESCOPE, "--seed", 7),
        *("--pointing-zenith-deg", 0, "--pointing-azimuth-deg", 0),
        *("-i", ground, "-o", camera_stream),
    )
    assert int(re.search(r"(\d+) out", err).group(1)) > 0
    obdeect("camera", "check", CAMERA)
    err = obdeect(*(
        "camera",
        "run",
        CAMERA,
        "-i",
        camera_stream,
        "--seed",
        7,
        "--nsb",
        "--output",
        events,
    ))
    assert "5 telescope events, 5 triggered" in err
    assert np.load(events)["triggered"].all()


def test_ray_tracing_example_is_the_test_fixture():
    fixture = SRC / "ray_tracing/python/tests/data/optical-models/segmented.json"
    assert TELESCOPE.read_bytes() == fixture.read_bytes()
