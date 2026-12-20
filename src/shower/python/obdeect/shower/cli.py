"""Command for simulating Cherenkov light from gamma-ray air showers."""

import argparse
import sys
from pathlib import Path

from obdeect.shower.config import load
from obdeect.shower.run import write_run
from obdeect.stream.cli import Command, Group


def run(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="obdeect shower run")
    parser.add_argument("config", type=Path, help="versioned JSON shower configuration")
    parser.add_argument("-o", "--output", required=True, help="output .pst file or - for stdout")
    options = parser.parse_args(argv)
    try:
        config = load(options.config)
        output = options.output
        if output != "-" and Path(output).resolve() in config["input_paths"]:
            raise ValueError("output must differ from the configuration and input artifacts")
        write_run(config, output)
    except (OSError, ValueError, TypeError, RuntimeError, OverflowError) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 2
    return 0


group = Group(
    package="obdeect.shower",
    help="simulate Cherenkov light from gamma-ray air showers",
    commands={"run": Command("write a shower photon stream", function=run)},
)
