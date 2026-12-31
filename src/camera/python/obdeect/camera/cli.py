"""Commands of ``obdeect camera``.

``check MODEL`` reads a camera model (JSON), checks its structure and values and prints
a summary.

``run`` starts the native program ``obdeect-camera-run`` (``obdeect camera run --help``). It
simulates every telescope event of a photon stream (camera frame C) with the camera model and
writes the trigger results and readout samples as ``.npz`` and, with ``--eventio OUT.simtel``,
the read-out telescope events as EventIO in the hessio layout (docs/camera/index.md).
``--pedestal-events N`` adds events without Cherenkov light (EventIO calibration events); without
an input stream only these are simulated (docs/camera/simulation.md).
"""

import argparse
import json
import sys

from obdeect.camera import _core
from obdeect.camera import model as camera_model
from obdeect.stream.cli import Command, Group

# Schema of the array configuration of ``obdeect camera run --array-config``
# (docs/camera/model.md, array configuration); simtools writes it with these constants.
ARRAY_SCHEMA = "obdeect.camera.array_trigger"


def check(argv: list[str]) -> int:
    """``obdeect camera check``."""
    parser = argparse.ArgumentParser(
        prog="obdeect camera check", description="validate a camera model"
    )
    parser.add_argument("model", help="camera model file (.json)")
    parser.add_argument("--json", action="store_true", help="print the summary as JSON")
    args = parser.parse_args(argv)
    try:
        model = camera_model.load(args.model)
        _core.validate_model(model)
    except (OSError, ValueError) as error:
        print(f"obdeect camera check: {error}", file=sys.stderr)
        return 1
    summary = camera_model.summary(model)
    if args.json:
        print(json.dumps(summary, indent=1))
    else:
        for key, value in summary.items():
            print(f"{key}: {value}")
    return 0


group = Group(
    package="obdeect.camera",
    help="camera response: camera models, photoelectrons, electronics and triggers",
    commands={
        "check": Command("validate a camera model and print a summary", function=check),
        "run": Command(
            "simulate the telescope cameras of a photon stream and write triggers and samples",
            program="obdeect-camera-run",
        ),
    },
)
