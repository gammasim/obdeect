"""Camera models (``docs/camera/model.md``): reading, key checks and summaries.

A model file is JSON written by simtools. :func:`load` checks the schema name and version and
rejects missing or unknown keys (``_core.check_model``, the only definition of the key tables);
the native core (``_core.validate_model``) then checks the values. :func:`check` returns the
model unchanged: no default is written into it here. The defaults of optional keys are applied by
the native loader (``cpp/include/obdeect/camera/model_source.hpp``); they are listed in the
defaults table of ``docs/camera/model.md``.
"""

import json
import os
from typing import Any

from obdeect.camera import _core

SCHEMA = "obdeect.camera.model"
SCHEMA_VERSION = "0.1.0"


class ModelError(ValueError):
    """A camera model that does not follow the schema."""


def check(model: dict) -> dict:
    """Check the structure of a model dictionary; return it unchanged. Raises ModelError.

    The schema (keys, optional keys, enumerations) is checked once, by the native core.
    """
    try:
        _core.check_model(json.dumps(model))
    except ValueError as error:
        raise ModelError(str(error)) from None
    return model


def load(path: str | os.PathLike) -> dict:
    """Read and check a camera model file (JSON). Raises ModelError or OSError."""
    with open(path, encoding="utf-8") as file:
        try:
            model = json.load(file)
        except json.JSONDecodeError as error:
            raise ModelError(f"{os.fspath(path)}: not valid JSON ({error})") from error
    return check(model)


def summary(model: dict) -> dict[str, Any]:
    """Key figures of a checked model, for ``obdeect camera check``."""
    pixels = model["pixels"]
    electronics = model["electronics"]
    trigger = model["trigger"]
    return {
        "name": model["name"],
        "telescope": model["provenance"]["telescope"],
        "model_version": model["provenance"]["model_version"],
        "pixels": len(pixels["x"]),
        "enabled_pixels": sum(1 for e in pixels["enabled"] if e),
        "pixel_shape": model["pixel_shape"],
        "gains": len(electronics["gains"]),
        "sampling_rate_ghz": electronics["sampling_rate"],
        "n_samples": electronics["n_samples"],
        "trigger": trigger["kind"],
        "trigger_groups": len(trigger["groups"]),
        "threshold": trigger["threshold"],
        "ignored_settings": [entry["name"] for entry in model["provenance"].get("ignored", [])],
    }
