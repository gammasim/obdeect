"""Write a shower photon stream from a loaded configuration (Python API of the shower core)."""

import os
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Any

#: Shown on stderr for a model that does not declare itself calibrated.
UNCALIBRATED_WARNING = (
    "warning: the shower model is not calibrated (see its provenance, recorded in the stream "
    "as shower_model_provenance); do not use the result for production"
)


def _umask() -> int:
    mask = os.umask(0)
    os.umask(mask)
    return mask


def write_run(config: dict[str, Any], output: str | Path) -> None:
    """Write the stream of a configuration loaded by ``obdeect.shower.config.load``.

    ``output`` is a file path (written atomically, with the permissions of a normal new file) or
    ``-`` for stdout. The warning for an uncalibrated model goes to stderr.
    """
    from obdeect.shower import _core

    if not config["model"].get("calibrated", False):
        print(UNCALIBRATED_WARNING, file=sys.stderr)
    config = {key: value for key, value in config.items() if key != "input_paths"}
    if str(output) == "-":
        _core.write_run(config, "-")
        return
    output = Path(output)
    with NamedTemporaryFile(dir=output.parent, prefix=".shower-", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        _core.write_run(config, str(temporary))
        # NamedTemporaryFile creates mode 0600; a stream gets the default mode of a new file.
        temporary.chmod(0o666 & ~_umask())
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)
