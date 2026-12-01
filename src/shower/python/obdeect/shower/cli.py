"""Command for simulating Cherenkov light from gamma-ray air showers."""

import argparse
import sys
from pathlib import Path
from tempfile import NamedTemporaryFile

from obdeect.shower.config import load
from obdeect.stream.cli import Command, Group


def run(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="obdeect shower run")
    parser.add_argument("config", type=Path, help="versioned JSON shower configuration")
    parser.add_argument("-o", "--output", required=True, help="output .pst file or - for stdout")
    options = parser.parse_args(argv)
    from obdeect.shower import _shower

    try:
        config = load(options.config)
        inputs = config.pop("input_paths")
        if options.output == "-":
            _shower.write_run(config, "-")
        else:
            output = Path(options.output)
            if output.resolve() in inputs:
                raise ValueError("output must differ from the configuration and input artifacts")
            with NamedTemporaryFile(dir=output.parent, prefix=".shower-", delete=False) as handle:
                temporary = Path(handle.name)
            try:
                _shower.write_run(config, str(temporary))
                temporary.replace(output)
            finally:
                temporary.unlink(missing_ok=True)
    except (OSError, ValueError, TypeError, RuntimeError, OverflowError) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 2
    return 0


group = Group(
    package="obdeect.shower",
    help="simulate Cherenkov light from gamma-ray air showers",
    commands={"run": Command("write a shower photon stream", function=run)},
)
