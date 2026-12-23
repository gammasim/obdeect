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

    def gain(name, amplitude):
        return {
            "name": name,
            "pulse_shape": _pulse(),
            "amplitude": amplitude,
            "pedestal": 400.0,
            "noise": 0.0,
            "saturation": 4095.0,
        }

    return {
        "schema": camera_model.SCHEMA,
        "name": "test-hex7",
        "camera": {
            "pixels": {
                "shape": "hexagon",
                "size": 0.05,
                "rotation": 0.0,
                "layout": {
                    "id": list(range(n)),
                    "module": [0] * n,
                    "enabled": [1] * n,
                    "x": xs,
                    "y": ys,
                    "z": [0.0] * n,
                    "nx": [0.0] * n,
                    "ny": [0.0] * n,
                    "nz": [1.0] * n,
                    "relative_qe": [1.0] * n,
                    "relative_gain": [1.0] * n,
                    "nsb_rate": [0.0] * n,
                    "time_offset": [0.0] * n,
                },
            },
            "entrance": {"transmission": 1.0, "window": None},
            "photodetector": {
                "type": "sipm",
                "detection_efficiency": {
                    "x": [300.0, 400.0, 600.0],
                    "y": [0.2, 0.3, 0.1],
                    "relative_sigma": 0.0,
                },
                "collection_efficiency": 1.0,
                "gain": {"value": 1.0, "relative_sigma": 0.0},
                "sipm": {"cell_count": 0},
                "pmt": None,
                "timing": {"measurement_error": 0.0, "photon_jitter": 0.0, "event_sigma": 0.0},
                "single_pe_response": {
                    "amplitude_pdf": {"x": [0.0, 1.0, 2.0], "y": [0.0, 1.0, 0.0]}
                },
                "equalisation": {"flatfielding": False},
            },
            "signal_chain": {
                "coupling": False,
                "gain_channels": [gain("high_gain", 10.0), gain("low_gain", 0.5)],
            },
            "digitiser": {"sampling_rate": 1.0},
            "readout": {"window": {"bins": 40, "offset": -10.0}},
            "trigger": {
                "algorithm": "analog_sum",
                "groups": [
                    {"id": 0, "pixels": list(range(n)), "required": [0] * n, "multiplicity": 2}
                ],
                "delay_compensation": 0.0,
                "time_step": 0.25,
                "current_limit": None,
                "pixel_signal": {"amplitude": 2.0, "coupling": False, "pulse_shape": _pulse()},
                "analog_sum": {"threshold": 20.0, "clipping": 0.0, "offset": 0.0},
                "majority": None,
                "digital_sum": None,
                "sector_output": None,
            },
        },
        "conditions": {"night_sky": {"airmass_scaling": None}},
        "run": {"analog_step": 0.25, "trace_start": -20.0, "trace_length": 120.0},
        "provenance": {"model_version": "test", "telescope": "TEST-01", "parameters": {}},
    }


def use_majority(model: dict, threshold: float, multiplicity: int | None = None) -> dict:
    """Switch the model (in place) to a majority trigger with the given threshold (mV); the
    gate is 4 ns, the other majority settings are inactive. ``multiplicity`` replaces that of
    every group."""
    trigger = model["camera"]["trigger"]
    trigger["algorithm"] = "majority"
    trigger["analog_sum"] = None
    trigger["majority"] = {
        "threshold": threshold,
        "threshold_scaling": 1.0,
        "gate_length": 4.0,
        "gate_strict": False,
        "hysteresis": 0.0,
        "signal_integral_threshold": 0.0,
        "output_amplitude": 0.0,
        "rise_time": 0.0,
        "fall_time": 0.0,
        "time_over_threshold": 0.0,
    }
    if multiplicity is not None:
        for group in trigger["groups"]:
            group["multiplicity"] = multiplicity
    return model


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
