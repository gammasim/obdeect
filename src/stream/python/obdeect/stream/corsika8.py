"""CORSIKA 8 Cherenkov output (Parquet) to a photon stream: ``obdeect stream from-corsika8``.

Input is the ``cherenkov`` directory of a CORSIKA 8 run (``corsika/detail/modules/light_emission``):

- ``light.parquet``: one row per bunch that reaches an observer. Columns ``shower`` (uint32, the
  shower index, written first), ``obsId`` (uint32), ``hitX``, ``hitY``, ``dirX``, ``dirY``,
  ``emissionAlt``, ``wavelength``, ``time``, ``weight`` (float32). Rows are grouped by shower.
- ``array_offsets.parquet``: ``shower``, ``useId`` (uint32), ``xOffset``, ``yOffset``,
  ``areaWeight`` (float64): the observer displacement (m) and area weight of each use of the array
  (shower reuse).
- ``light.parquet`` footer metadata, key ``corsika8.config``: the Cherenkov configuration as a
  compact JSON object (observers, time offset, wavelength range and mode) with a ``run`` section
  holding the run metadata that the stream needs (see ``REQUIRED_RUN_KEYS``). The C8 run also
  writes ``config.yaml`` with the same content; it is not read.

The output has the records of ``obdeect stream from-corsika`` for a CORSIKA 1205 run (a plane
ground-frame run, no ``ground_representation`` key). Units and frames (docs/stream/corsika8.md):

- Observers: ``obsId = use * n_tel + telescope``. A photon row is the point where its line meets
  the observer plane, the horizontal plane through the observer centre, relative to that centre.
  This is the G plane representation with the CORSIKA sky axes (x north, y west, z up); the axes of
  the CORSIKA 8 root frame are those of ``c8_air_shower.cpp`` (shower direction at lines 674-676,
  the same direction cosines as CORSIKA 7 PRMPAR(3:4), corsika7/src/corsika.F:9890-9891). Only the
  horizontal axes are used directly; the telescope height is the observer z minus the observation
  level plane (``earth_radius_m + observation_level_m``, c8_air_shower.cpp:1031-1032).
- Direction: ``dirX``, ``dirY`` are the horizontal direction cosines; C8 Cherenkov photons travel
  downwards (``dirZ = -cos`` in Cherenkov.inl), so ``cz = -sqrt(1 - cx^2 - cy^2)`` is implied.
- Time: ``time`` is already corrected by ``time_offset`` (Cherenkov.inl: ``- timeOffset_``).
- Emission altitude: ``emissionAlt`` is the radius minus the Earth radius (Cherenkov,
  SphericalObserver receiveHit), i.e. altitude a.s.l. with the spherical Earth of the C8 frame.
- Wavelength: nm; 0 = band integrated (``wavelength_mode`` none), sampled wavelengths otherwise.
- Array use: ``core_x_m``/``core_y_m`` hold ``xOffset``/``yOffset`` unchanged, the convention of
  CORSIKA 7 TELOFF (array displacement; the core in the array frame is minus this value). C8 moves
  the observers by those offsets (SphericalObserver setOffset), so the core lies opposite the
  observer displacement relative to the array centre.

Not in the C8 output, so not written: ``first_interaction_m`` (event) and ``atmosphere_id``,
``spectral_index`` (run). ``area_weight`` (event) and ``cherenkov_wavelength_mode`` (run) are
written as producer keys (unknown keys are kept by readers).

PyArrow is optional: ``pip install 'obdeect-stream[corsika8]'``.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import sys
import tempfile
from collections.abc import Generator, Iterator, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path

import numpy as np
from obdeect.stream import _core
from obdeect.stream.stream import FRAMES, Writer, reject_same_file

#: Footer key-value metadata key of ``light.parquet`` that holds the Cherenkov configuration (JSON).
CONFIG_METADATA_KEY = "corsika8.config"
#: Run keys of the configuration (section ``run``) that the stream needs.
REQUIRED_RUN_KEYS = (
    "run_number",
    "observation_level_m",
    "earth_radius_m",
    "primary_id",
    "energy_gev",
    "zenith_rad",
    "azimuth_rad",
    "refraction_applied",
)
#: Keys of the Cherenkov configuration that the conversion needs.
REQUIRED_CHERENKOV_KEYS = (
    "type",
    "time_offset",
    "n_use",
    "n_tel",
    "wavelength_min",
    "wavelength_max",
    "wavelength_mode",
    "observers",
)
#: Columns of light.parquet (the shower index is written first by the C8 streamer).
LIGHT_TYPES = {
    "shower": "uint32",
    "obsId": "uint32",
    "hitX": "float32",
    "hitY": "float32",
    "dirX": "float32",
    "dirY": "float32",
    "emissionAlt": "float32",
    "wavelength": "float32",
    "time": "float32",
    "weight": "float32",
}
OFFSET_TYPES = {
    "shower": "uint32",
    "useId": "uint32",
    "xOffset": "float64",
    "yOffset": "float64",
    "areaWeight": "float64",
}
#: Columns of a 1205 photon block as written by from-corsika (no cz: downward photons).
PHOTON_COLUMNS = ("x", "y", "cx", "cy", "t", "zem", "w", "wavelength")
#: Rows read from light.parquet per batch.
BATCH_ROWS = 1 << 16
#: Numerical tolerance for cx^2 + cy^2 <= 1.
DIRECTION_TOLERANCE = 1e-6
#: Producer keys (not in the C7 path) and C7-only keys that the C8 output does not carry.
PRODUCER_EVENT_KEYS = ("area_weight",)
PRODUCER_RUN_KEYS = ("cherenkov_wavelength_mode",)


def _import_optional():
    """Import PyArrow, or raise an ImportError that names the install command."""
    try:
        import pyarrow  # noqa: PLC0415
    except ImportError as error:
        raise ImportError(
            "obdeect stream from-corsika8 needs PyArrow: pip install 'obdeect-stream[corsika8]'"
        ) from error
    return pyarrow


def _check_schema(pa, schema, types: Mapping[str, str], what: str) -> None:
    """Every column of ``types`` must be present with its type (a pyarrow type name), any order."""
    found = {field.name: field.type for field in schema}
    for name, expected in types.items():
        if name not in found:
            raise ValueError(f"{what} has no column '{name}'")
        expected_type = getattr(pa, expected)()
        if found[name] != expected_type:
            raise ValueError(f"{what} column '{name}' is {found[name]}, expected {expected_type}")


def _mapping(value, what: str) -> Mapping:
    if not isinstance(value, Mapping):
        raise ValueError(f"{what} must be a mapping")
    return value


def _real(value, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number, not {value!r}")
    return float(value)


def _integer(value, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{name} must be an integer, not {value!r}")
    return int(value)


class _Configuration:
    """The validated configuration of one C8 Cherenkov output."""

    def __init__(self, config: Mapping, run: Mapping, observers: list[tuple]) -> None:
        self.n_use = _integer(config["n_use"], "n_use")
        self.n_tel = _integer(config["n_tel"], "n_tel")
        self.time_offset_ns = _real(config["time_offset"], "time_offset")
        self.wavelength_min_nm = _real(config["wavelength_min"], "wavelength_min")
        self.wavelength_max_nm = _real(config["wavelength_max"], "wavelength_max")
        self.wavelength_mode = str(config["wavelength_mode"])
        if self.wavelength_mode not in ("none", "sampled"):
            raise ValueError(
                f"wavelength_mode must be 'none' or 'sampled', not {self.wavelength_mode!r}"
            )
        if self.n_use < 1 or self.n_tel < 1:
            raise ValueError("n_use and n_tel must be at least 1")
        self.run = dict(run)
        self.telescopes = observers  # (x_m, y_m, z_m, r_m) per telescope, use 0

    @classmethod
    def read(cls, light) -> _Configuration:
        """Read the configuration from the footer metadata of ``light.parquet``.

        ``light`` is the path of ``light.parquet`` or an open ``pyarrow.parquet.ParquetFile``.
        """
        import pyarrow.parquet as pq  # noqa: PLC0415

        if isinstance(light, pq.ParquetFile):
            source = "light.parquet"
        else:
            path = Path(light)
            if not path.is_file():
                raise FileNotFoundError(f"{path} not found (not a CORSIKA 8 Cherenkov output?)")
            source = str(path)
            light = pq.ParquetFile(str(path))
        metadata = light.schema_arrow.metadata or {}
        if CONFIG_METADATA_KEY.encode() not in metadata:
            raise ValueError(f"{source} has no '{CONFIG_METADATA_KEY}' metadata key")
        try:
            text = metadata[CONFIG_METADATA_KEY.encode()].decode("utf-8")
            config = json.loads(text)
        except ValueError as error:
            raise ValueError(
                f"{source}: {CONFIG_METADATA_KEY} is not valid JSON: {error}"
            ) from error
        source = f"{source} ({CONFIG_METADATA_KEY})"
        config = _mapping(config, source)
        missing = [key for key in REQUIRED_CHERENKOV_KEYS if key not in config]
        if missing:
            raise ValueError(f"{source} lacks required keys: {', '.join(missing)}")
        if config["type"] != "Cherenkov":
            raise ValueError(f"{source}: type is {config['type']!r}, expected 'Cherenkov'")
        run = config.get("run")
        if run is None:
            raise ValueError(
                f"{source} has no 'run' section; the stream needs the run metadata "
                f"({', '.join(REQUIRED_RUN_KEYS)})"
            )
        run = _mapping(run, f"{source}: run")
        missing = [key for key in REQUIRED_RUN_KEYS if key not in run]
        if missing:
            raise ValueError(f"{source}: run section lacks required keys: {', '.join(missing)}")
        n_use = _integer(config["n_use"], "n_use")
        n_tel = _integer(config["n_tel"], "n_tel")
        observers = _observers(config["observers"], n_use, n_tel, run)
        return cls(config, run, observers)


def _observers(observers, n_use: int, n_tel: int, run: Mapping) -> list[tuple]:
    """Telescope positions (array frame, m) and radii from the observers of use 0.

    Observer ``obsId = use * n_tel + telescope``. The C8 observer z is the observer plane
    (``earth_radius_m + observation_level_m + z``); the stream z is measured from the observation
    level. All uses must carry the same positions and radii.
    """
    observers = _mapping(observers, "observers")
    by_id: dict[int, tuple[float, float, float, float]] = {}
    base = float(_real(run["earth_radius_m"], "earth_radius_m")) + _real(
        run["observation_level_m"], "observation_level_m"
    )
    for name, entry in observers.items():
        context = f"observer {name!r}"
        entry = _mapping(entry, context)
        for key in ("id", "position", "radius"):
            if key not in entry:
                raise ValueError(f"{context} lacks required key {key!r}")
        obs_id = _integer(entry["id"], f"{context} id")
        position = entry["position"]
        if not isinstance(position, (list, tuple)) or len(position) != 3:
            raise ValueError(f"observer {obs_id} position must be [x, y, z]")
        x, y, z = (_real(v, f"observer {obs_id} position") for v in position)
        radius = _real(entry["radius"], f"observer {obs_id} radius")
        if obs_id in by_id:
            raise ValueError(f"observer id {obs_id} is not unique")
        by_id[obs_id] = (x, y, z - base, radius)
    expected = set(range(n_use * n_tel))
    if set(by_id) != expected:
        raise ValueError(
            f"observers must have ids 0..{n_use * n_tel - 1} (n_use {n_use} x n_tel {n_tel}), "
            f"found {sorted(by_id)}"
        )
    telescopes = [by_id[t] for t in range(n_tel)]
    for use in range(1, n_use):
        for t in range(n_tel):
            if by_id[use * n_tel + t] != telescopes[t]:
                raise ValueError(
                    f"observer {use * n_tel + t} differs from the same telescope in use 0"
                )
    return telescopes


def _offsets(table, n_use: int) -> dict[int, list[tuple[float, float, float]]]:
    """Observer offsets and area weights per shower, ordered by use; every use must be present."""
    data = table.to_pydict()
    per_shower: dict[int, dict[int, tuple[float, float, float]]] = {}
    for shower, use, x, y, area in zip(
        data["shower"], data["useId"], data["xOffset"], data["yOffset"], data["areaWeight"]
    ):
        uses = per_shower.setdefault(int(shower), {})
        if int(use) in uses:
            raise ValueError(f"array_offsets.parquet: shower {shower} use {use} appears twice")
        uses[int(use)] = (_real(x, "xOffset"), _real(y, "yOffset"), _real(area, "areaWeight"))
    result = {}
    for shower, uses in per_shower.items():
        if sorted(uses) != list(range(n_use)):
            raise ValueError(
                f"array_offsets.parquet: shower {shower} has uses {sorted(uses)}, "
                f"expected 0..{n_use - 1}"
            )
        result[shower] = [uses[u] for u in range(n_use)]
    return result


# Stream column and light.parquet column of each photon column that is written.
_PHOTON_COLUMNS = (
    ("x", "hitX"),
    ("y", "hitY"),
    ("cx", "dirX"),
    ("cy", "dirY"),
    ("t", "time"),
    ("zem", "emissionAlt"),
    ("w", "weight"),
    ("wavelength", "wavelength"),
)


def _hit_groups(parquet_file, columns: Sequence[str]) -> Iterator[tuple[int, dict]]:
    """Yield (shower, columns) for each shower with hits, in file order, reading in batches."""
    last_shower: int | None = None
    current: tuple[int, list[dict]] | None = None
    for batch in parquet_file.iter_batches(batch_size=BATCH_ROWS, columns=list(columns)):
        arrays = {name: batch.column(name).to_numpy(zero_copy_only=False) for name in columns}
        shower = arrays["shower"]
        if shower.size == 0:
            continue
        starts = np.concatenate(([0], np.flatnonzero(np.diff(shower)) + 1))
        ends = np.concatenate((starts[1:], [shower.size]))
        for start, end in zip(starts, ends):
            sid = int(shower[start])
            segment = {name: values[start:end] for name, values in arrays.items()}
            if current is not None and current[0] == sid:
                current[1].append(segment)
                continue
            if current is not None:
                yield current[0], _concatenate(current[1])
            if last_shower is not None and sid <= last_shower:
                raise ValueError(
                    f"light.parquet rows are not grouped by ascending shower (shower {sid} "
                    f"after {last_shower})"
                )
            last_shower = sid
            current = (sid, [segment])
    if current is not None:
        yield current[0], _concatenate(current[1])


def _concatenate(segments: list[dict]) -> dict:
    if len(segments) == 1:
        return segments[0]
    return {name: np.concatenate([segment[name] for segment in segments]) for name in segments[0]}


def _check_hits(hits: dict, shower: int, config: _Configuration) -> None:
    """Validate photon values against the observer layout and wavelength configuration."""
    n_obs = config.n_use * config.n_tel
    obs = hits["obsId"]
    if obs.size and (int(obs.min()) < 0 or int(obs.max()) >= n_obs):
        raise ValueError(f"shower {shower}: obsId outside 0..{n_obs - 1}")
    for name in ("hitX", "hitY", "dirX", "dirY", "emissionAlt", "wavelength", "time", "weight"):
        if not np.all(np.isfinite(hits[name])):
            raise ValueError(f"shower {shower}: non-finite {name}")
    if np.any(
        hits["dirX"].astype(np.float64) ** 2 + hits["dirY"].astype(np.float64) ** 2
        > 1 + DIRECTION_TOLERANCE
    ):
        raise ValueError(f"shower {shower}: dirX, dirY outside the unit disc")
    if np.any(hits["weight"] < 0) or np.any(hits["wavelength"] < 0):
        raise ValueError(f"shower {shower}: negative weight or wavelength")
    wavelength = hits["wavelength"]
    if config.wavelength_mode == "none":
        if np.any(wavelength != 0):
            raise ValueError(
                f"shower {shower}: wavelength must be zero when wavelength_mode is 'none'"
            )
    else:
        if np.any(wavelength <= 0) or np.any(
            (wavelength < config.wavelength_min_nm) | (wavelength > config.wavelength_max_nm)
        ):
            raise ValueError(f"shower {shower}: sampled wavelength outside configured band")


def _write_run(writer: Writer, config: _Configuration) -> None:
    run = config.run
    energy = _real(run["energy_gev"], "energy_gev")
    writer.write(
        "run",
        {
            "run_number": _integer(run["run_number"], "run_number"),
            "observation_level_m": _real(run["observation_level_m"], "observation_level_m"),
            "energy_min_gev": energy,
            "energy_max_gev": energy,
            "n_telescopes": config.n_tel,
            "telescope_x_m": [t[0] for t in config.telescopes],
            "telescope_y_m": [t[1] for t in config.telescopes],
            "telescope_z_m": [t[2] for t in config.telescopes],
            "telescope_r_m": [t[3] for t in config.telescopes],
            "wavelength_min_nm": config.wavelength_min_nm,
            "wavelength_max_nm": config.wavelength_max_nm,
            "refraction_applied": _integer(run["refraction_applied"], "refraction_applied"),
            "curvature_applied": 0,
            "cherenkov_wavelength_mode": config.wavelength_mode,
        },
    )


def _write_shower(
    writer: Writer,
    config: _Configuration,
    shower: int,
    uses: list[tuple[float, float, float]],
    hits: dict | None,
) -> None:
    run = config.run
    writer.write(
        "event",
        {
            "event_number": shower,
            "primary_id": _integer(run["primary_id"], "primary_id"),
            "energy_gev": _real(run["energy_gev"], "energy_gev"),
            "zenith_rad": _real(run["zenith_rad"], "zenith_rad"),
            "azimuth_rad": _real(run["azimuth_rad"], "azimuth_rad"),
            "array_rotation_rad": 0.0,
            "core_x_m": [u[0] for u in uses],
            "core_y_m": [u[1] for u in uses],
            "time_offset_ns": [config.time_offset_ns] * config.n_use,
            "area_weight": [u[2] for u in uses],
        },
    )
    n_obs = config.n_use * config.n_tel
    if hits is not None:
        _check_hits(hits, shower, config)
        # Rows of one observer are the slice of ``order``; each column is copied one chunk at a time
        # (no sorted copy of all columns).
        order = np.argsort(hits["obsId"], kind="stable")
        bounds = np.searchsorted(hits["obsId"][order], np.arange(n_obs + 1))
    first_index: dict[int, int] = {}
    for use in range(config.n_use):
        for tel in range(config.n_tel):
            telescope_id = tel + 1
            x, y, z, r = config.telescopes[tel]
            writer.write(
                "telescope",
                {
                    "telescope_id": telescope_id,
                    "frame": FRAMES["ground"],
                    "array_index": use,
                    "x_m": x,
                    "y_m": y,
                    "z_m": z,
                    "r_m": r,
                },
            )
            obs = use * config.n_tel + tel
            total = 0.0
            if hits is not None:
                lo, hi = int(bounds[obs]), int(bounds[obs + 1])
                start = first_index.get(telescope_id, 0)
                for chunk_start in range(lo, hi, _core.max_chunk_rows):
                    chunk_end = min(chunk_start + _core.max_chunk_rows, hi)
                    rows = order[chunk_start:chunk_end]
                    columns = {
                        key: np.ascontiguousarray(hits[name][rows], dtype=np.float32)
                        for key, name in _PHOTON_COLUMNS
                    }
                    writer.write_photons(telescope_id, "ground", start, columns)
                    start += chunk_end - chunk_start
                first_index[telescope_id] = start
                total = float(np.sum(hits["weight"][order[lo:hi]], dtype=np.float64))
            writer.write(
                "telescope_end",
                {"telescope_id": telescope_id, "photons": total, "photons_fiducial": total},
            )
    writer.write("event_end", {})


def _reject_input_alias(
    output_path: str | os.PathLike, directory: Path, names: Sequence[str]
) -> None:
    """Raise ValueError if the output path is one of the input files (also via links)."""
    for name in names:
        reject_same_file(directory / name, output_path)


@contextmanager
def _staged_output(output_path: str | os.PathLike) -> Generator[Path]:
    """Path to write in place of ``output_path``, moved to it only when the block succeeds.

    As the native converters (``FileOutput``): the stream is written in a new private directory
    ``.<name>.<random>.part`` next to the output, so a failed conversion leaves no partial file
    under the final name and keeps an earlier one. A link as output has its target replaced; an
    existing output that is not a regular file (``/dev/null``, a pipe) is written directly.
    """
    output = Path(output_path)
    if output.exists() and not output.resolve().is_file():
        yield output
        return
    final = output.resolve() if output.exists() else output
    scratch = Path(tempfile.mkdtemp(prefix=f".{final.name}.", suffix=".part", dir=final.parent))
    try:
        staged = scratch / final.name
        yield staged
        os.replace(staged, final)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def corsika8_to_stream(directory: str | os.PathLike, output_path: str | os.PathLike) -> None:
    """Convert the ``cherenkov`` output of a CORSIKA 8 run in ``directory`` to a photon stream file.

    The file appears under ``output_path`` only when the conversion succeeded. Raises ImportError
    without PyArrow, FileNotFoundError for missing files and ValueError for missing or inconsistent
    metadata and invalid values.
    """
    pa = _import_optional()
    import pyarrow.parquet as pq  # noqa: PLC0415

    root = Path(directory)
    cherenkov = root / "cherenkov"
    light_path = cherenkov / "light.parquet"
    offsets_path = cherenkov / "array_offsets.parquet"
    for path in (light_path, offsets_path):
        if not path.is_file():
            raise FileNotFoundError(f"{path} not found")
    _reject_input_alias(
        output_path, cherenkov, ("light.parquet", "array_offsets.parquet", "config.yaml")
    )
    light = pq.ParquetFile(str(light_path))
    config = _Configuration.read(light)
    _check_schema(pa, light.schema_arrow, LIGHT_TYPES, str(light_path))
    offsets_table = pq.read_table(str(offsets_path))
    _check_schema(pa, offsets_table.schema, OFFSET_TYPES, str(offsets_path))
    offsets = _offsets(offsets_table, config.n_use)

    from obdeect.stream import __version__  # noqa: PLC0415

    columns = tuple(LIGHT_TYPES)
    groups = _hit_groups(light, columns)
    pending = next(groups, None)
    producer = f"obdeect stream from-corsika8 {__version__}"
    with _staged_output(output_path) as staged, Writer(str(staged), producer) as writer:
        _write_run(writer, config)
        for shower in sorted(offsets):
            hits = None
            if pending is not None and pending[0] == shower:
                hits = pending[1]
                pending = next(groups, None)
            _write_shower(writer, config, shower, offsets[shower], hits)
        if pending is not None:
            raise ValueError(
                f"light.parquet has shower {pending[0]} without array_offsets.parquet rows"
            )
        writer.write("run_end", {})


def _convert_to_stdout(directory: str | os.PathLike, tmpdir: str | os.PathLike | None) -> None:
    """Convert via a temporary file in ``tmpdir`` and copy it to standard output (portable)."""
    with tempfile.TemporaryDirectory(prefix="obdeect-corsika8-", dir=tmpdir) as scratch:
        path = Path(scratch) / "stream.pst"
        corsika8_to_stream(directory, path)
        sys.stdout.flush()
        with open(path, "rb") as stream:
            shutil.copyfileobj(stream, sys.stdout.buffer)
        sys.stdout.buffer.flush()


def main(argv: list[str] | None = None) -> int:
    """Command ``obdeect stream from-corsika8``: the stream goes to standard output by default."""
    parser = argparse.ArgumentParser(
        prog="obdeect stream from-corsika8",
        description="convert the cherenkov output of a CORSIKA 8 run to a photon stream",
    )
    parser.add_argument("directory", help="CORSIKA 8 output directory (holding cherenkov/)")
    parser.add_argument(
        "-o", "--output", default="-", help="stream file to write (default: standard output)"
    )
    parser.add_argument(
        "--tmpdir",
        default=None,
        help="directory for the temporary stream file when writing to standard output "
        "(default: the system temporary directory)",
    )
    args = parser.parse_args(argv)
    try:
        if args.output == "-":
            _convert_to_stdout(args.directory, args.tmpdir)
        else:
            corsika8_to_stream(args.directory, args.output)
    except (ImportError, OSError, ValueError, RuntimeError) as error:
        print(f"obdeect stream from-corsika8: {error}", file=sys.stderr)
        return 1
    return 0


__all__ = ["REQUIRED_CHERENKOV_KEYS", "REQUIRED_RUN_KEYS", "corsika8_to_stream", "main"]
