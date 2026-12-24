"""Shared fixtures: a labelled synthetic camera model with seven hexagonal pixels."""

import math
import os
import subprocess
import sys

import pytest
from obdeect.camera import model as camera_model
from obdeect.stream.cli import find_program

# The ctapipe test needs ctapipe, which only its own CI step installs: it is not collected
# in the normal runs, only when OBDEECT_REQUIRE_CTAPIPE=1.
collect_ignore = []
if os.environ.get("OBDEECT_REQUIRE_CTAPIPE") != "1":
    collect_ignore.append("test_eventio_ctapipe.py")


# Efficiency status of the streams of the tests: the atmosphere is applied upstream, as for the
# camera-frame photons of the ray tracing. A stream without an efficiency status is rejected.
UPSTREAM_STATUS = {"factors": "atmosphere", "atmosphere.state": "applied"}


# Exit status of `obdeect camera run` for a wrong or conflicting option (other errors: 1).
USAGE_ERROR = 2


def _pulse():
    x = [0.5 * i for i in range(17)]
    return {"x": x, "y": [math.exp(-0.5 * (t - 2.0) ** 2) for t in x]}


def hex7() -> dict:
    xs = [0.0] + [0.05 * math.cos(math.radians(30 + 60 * k)) for k in range(6)]
    ys = [0.0] + [0.05 * math.sin(math.radians(30 + 60 * k)) for k in range(6)]
    n = len(xs)
    gain = {"pulse_shape": _pulse(), "pedestal": 400.0, "noise": 0.0, "max_signal": 4095.0}
    return {
        "schema": camera_model.SCHEMA,
        "schema_version": camera_model.SCHEMA_VERSION,
        "name": "test-hex7",
        "pixel_shape": "hexagon",
        "pixel_size": 0.05,
        "pixel_rotation": 0.0,
        "pixels": {
            "x": xs,
            "y": ys,
            "z": [0.0] * n,
            "nx": [0.0] * n,
            "ny": [0.0] * n,
            "nz": [1.0] * n,
            "id": list(range(n)),
            "module": [0] * n,
            "enabled": [1] * n,
            "qe_scale": [1.0] * n,
            "gain_scale": [1.0] * n,
            "nsb_rate": [0.0] * n,
            "time_offset": [0.0] * n,
        },
        "detection": {
            "quantum_efficiency": {"x": [300.0, 400.0, 600.0], "y": [0.2, 0.3, 0.1]},
            "filter": None,
            "light_guide": None,
            "collection_efficiency": 1.0,
        },
        "spe": {"amplitude_pdf": {"x": [0.0, 1.0, 2.0], "y": [0.0, 1.0, 0.0]}, "time_jitter": 0.0},
        "electronics": {
            "sampling_rate": 1.0,
            "n_samples": 40,
            "readout_offset": -10.0,
            "analog_step": 0.25,
            "trace_start": -20.0,
            "trace_length": 120.0,
            "gains": [{**gain, "amplitude": 10.0}, {**gain, "amplitude": 0.5}],
        },
        "trigger": {
            "kind": "analog_sum",
            "groups": [{"pixels": list(range(n)), "required": [0] * n, "multiplicity": 2}],
            "pulse_shape": _pulse(),
            "amplitude": 2.0,
            "threshold": 20.0,
            "clipping": 0.0,
            "gate_length": 4.0,
            "hysteresis": 0.0,
            "time_step": 0.25,
            "delay": 0.0,
        },
        "provenance": {"model_version": "test", "telescope": "TEST-01", "parameters": {}},
    }


@pytest.fixture
def model() -> dict:
    return hex7()


@pytest.fixture
def camera_filter() -> dict:
    """A 2-D camera filter table (u: incidence angle rad, v: wavelength nm, row-major values).

    The transmission depends on the angle, so its cover (the maximum over the angle) is not the
    transmission of any single incidence angle.
    """
    angles = [0.0, 0.3, 0.6, 0.9, math.pi / 2]
    wavelengths = [300.0, 350.0, 400.0, 450.0, 500.0, 600.0, 700.0]
    values = [
        0.6 + 0.3 * ((i + 2 * j) % 5) / 4
        for i in range(len(angles))
        for j in range(len(wavelengths))
    ]
    return {"u": angles, "v": wavelengths, "values": values}


def native_run_program() -> str:
    """Path of the native `obdeect-camera-run`.

    Missing: skipped, or failed with OBDEECT_REQUIRE_TOOLS=1.
    """
    exe = find_program("obdeect.camera", "obdeect-camera-run")
    if exe is None:
        message = "obdeect-camera-run not installed"
        if os.environ.get("OBDEECT_REQUIRE_TOOLS") == "1":
            pytest.fail(message)
        pytest.skip(message)
    return exe


def run(argv: list[str]) -> int:
    """`obdeect camera run ARGV` (the native program); returns its exit status.

    Its output and messages go to this process's stdout and stderr, so ``capsys`` sees them.
    """
    done = subprocess.run(
        [native_run_program(), *argv], capture_output=True, text=True, check=False
    )
    sys.stdout.write(done.stdout)
    sys.stderr.write(done.stderr)
    return done.returncode
