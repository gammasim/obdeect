"""Commands of ``obdeect camera``.

``check MODEL`` reads a camera model (JSON), checks its structure and values and prints
a summary.

``build-model`` builds a camera model from resolved simulation-model bundles (telescope bundle,
site bundle) and writes it as JSON.

``run`` starts the native program ``obdeect-camera-run`` (``obdeect camera run --help``). It
simulates every telescope event of a photon stream (camera frame C) with the camera model and
writes the trigger results and readout samples as ``.npz`` and, with ``--eventio OUT.simtel``,
the read-out telescope events as EventIO in the hessio layout (docs/camera/index.md).
"""

import argparse
import json
import sys
from pathlib import Path

from obdeect.camera import _core
from obdeect.camera import bundle as bundle_model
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


def build_model(argv: list[str]) -> int:
    """``obdeect camera build-model``: write a camera model built from resolved bundles."""
    parser = argparse.ArgumentParser(
        prog="obdeect camera build-model",
        description="build a camera model from a resolved telescope bundle and its site bundle",
    )
    parser.add_argument("--bundle", required=True, help="resolved bundle of the telescope")
    parser.add_argument("--site-bundle", help="resolved bundle of the telescope site (required)")
    parser.add_argument("--analog-step", type=float, required=True, help="analog step (ns)")
    parser.add_argument("--trace-start", type=float, required=True, help="trace start (ns)")
    parser.add_argument(
        "--night-sky-scaling",
        type=float,
        default=None,
        help="night-sky pixel-rate factor replacing the site value (default: the site value)",
    )
    parser.add_argument(
        "--ignore",
        action="append",
        default=[],
        metavar="PATH",
        help="canonical path of an active unsupported feature to drop (repeatable)",
    )
    parser.add_argument("--output", required=True, help="camera model file to write (.json)")
    args = parser.parse_args(argv)
    try:
        model = bundle_model.camera_model_from_bundle(
            args.bundle,
            analog_step_ns=args.analog_step,
            trace_start_ns=args.trace_start,
            site_bundle_dir=args.site_bundle,
            night_sky_scaling=args.night_sky_scaling,
            ignore_unsupported=args.ignore,
        )
        _core.validate_model(model)
    except (OSError, ValueError, KeyError) as error:
        print(f"obdeect camera build-model: {error}", file=sys.stderr)
        return 1
    text = json.dumps(model, sort_keys=True, indent=1) + "\n"
    Path(args.output).write_text(text, encoding="utf-8")
    return 0


group = Group(
    package="obdeect.camera",
    help="camera response: camera models, photoelectrons, electronics and triggers",
    commands={
        "check": Command("validate a camera model and print a summary", function=check),
        "build-model": Command(
            "build a camera model from resolved simulation-model bundles",
            function=build_model,
        ),
        "run": Command(
            "simulate the telescope cameras of a photon stream and write triggers and samples",
            program="obdeect-camera-run",
        ),
    },
)
