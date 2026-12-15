"""Reader of resolved simulation-model bundles (``ctao.simulation-model.resolved``).

A bundle is a directory with ``model.json`` and the ECSV tables it references. ``model.json``
holds the canonical parameters by path (``telescope.camera.trigger.majority``, ...); each one
records its owner, parameter version and schema version, and its value is a plain JSON value.
Quantities are ``{"value", "unit"}`` nodes. A table reference is ``{"table": "assets/..."}``
and may sit at any depth of a value; it is resolved relative to the bundle directory.

Units are converted explicitly through :data:`UNITS`. An unknown unit, or a conversion between
dimensions, is an error.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
from dataclasses import dataclass, field
from itertools import chain
from pathlib import Path
from typing import Any

import numpy as np

BUNDLE_FORMAT = "ctao.simulation-model.resolved"
BUNDLE_FORMAT_MAJOR = "1"
ASSET_PREFIX = "assets/"

# Units of dimensionless values (no unit, or a count).
DIMENSIONLESS = (None, "", "1", "count", "ct")

# Unit -> (dimension, factor to the base unit of the dimension).
UNITS = {
    "m": ("length", 1.0),
    "cm": ("length", 0.01),
    "mm": ("length", 0.001),
    "km": ("length", 1000.0),
    "rad": ("angle", 1.0),
    "deg": ("angle", math.pi / 180.0),
    "ns": ("time", 1.0),
    "s": ("time", 1.0e9),
    "nm": ("wavelength", 1.0),
    "GHz": ("rate", 1.0),
    "MHz": ("rate", 1.0e-3),
    "mV": ("voltage", 1.0),
    "V": ("voltage", 1000.0),
    "mV ns": ("charge", 1.0),
    "uA": ("current", 1.0),
    "%": ("fraction", 0.01),
    **dict.fromkeys(DIMENSIONLESS, ("fraction", 1.0)),
}

_COLUMN = re.compile(r"^#\s*-\s*\{name:\s*([^,}]+)(?:,\s*unit:\s*'?([^,'}]*)'?)?")
_KEYWORD = re.compile(r"^#\s*([A-Za-z_]\w*):\s*(\S.*)$")


class BundleError(ValueError):
    """A bundle, a table or a quantity cannot be read as a resolved model value."""


def convert(value, unit, target):
    """Return ``value`` given in ``unit`` as a number in ``target``.

    Works on floats and numpy arrays alike. Both units must be known and of one dimension.
    """
    if unit == target or (unit in DIMENSIONLESS and target in DIMENSIONLESS):
        return value
    if unit not in UNITS or target not in UNITS:
        raise BundleError(f"Cannot convert unit {unit!r} to {target!r}")
    dimension, scale = UNITS[unit]
    target_dimension, target_scale = UNITS[target]
    if dimension != target_dimension:
        raise BundleError(f"Cannot convert unit {unit!r} to {target!r}")
    return value * scale / target_scale


def _finite(value, name):
    """Return value as a finite float; booleans and non-numbers are errors."""
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise BundleError(f"{name} must be a finite number, found {value!r}")
    return float(value)


@dataclass(frozen=True)
class Table:
    """An ECSV table: columns as text, the declared units, keyword metadata and file hash.

    ``meta`` holds the indented ``key: value`` lines of the header (for example
    ``coordinate_frame``). Numeric columns are read with :meth:`values`.
    """

    names: tuple[str, ...]
    units: dict[str, str | None]
    meta: dict[str, str]
    columns: dict[str, list[str]] = field(repr=False)
    sha256: str = ""

    def __len__(self):
        return len(next(iter(self.columns.values()), []))

    def has_column(self, name):
        return name in self.columns

    def unit(self, name):
        """Declared unit of a column (None when the column declares none)."""
        if name not in self.columns:
            raise BundleError(f"Table has no column {name!r}")
        return self.units.get(name)

    def column(self, name):
        """The raw text values of a column."""
        if name not in self.columns:
            raise BundleError(f"Table has no column {name!r}")
        return list(self.columns[name])

    def values(self, name, target=None):
        """A numeric column as a float array, converted to ``target`` when given."""
        column = self.column(name)
        try:
            raw = np.asarray(column, dtype=float)
        except (TypeError, ValueError) as error:
            raise BundleError(f"Column {name!r} contains a non-numeric value") from error
        if target is None:
            return raw
        return np.asarray(convert(raw, self.unit(name), target), dtype=float)

    def integers(self, name):
        """An integer column; a non-integer or non-finite value is an error, never truncated."""
        result = []
        for item in self.column(name):
            try:
                number = float(item)
            except (TypeError, ValueError) as error:
                raise BundleError(
                    f"Column {name!r} has a value that is not an integer: {item!r}"
                ) from error
            if not math.isfinite(number) or not number.is_integer():
                raise BundleError(f"Column {name!r} has a value that is not an integer: {item!r}")
            result.append(int(number))
        return result

    def booleans(self, name):
        """A boolean column ("True"/"False" as written by the ECSV writer)."""
        result = []
        for item in self.column(name):
            if item not in ("True", "False"):
                raise BundleError(f"Column {name!r} has a value that is not boolean: {item!r}")
            result.append(item == "True")
        return result


def read_table(data: bytes) -> Table:
    """Parse ECSV bytes (astropy layout) into a :class:`Table`."""
    text = data.decode("utf-8")
    units: dict[str, str | None] = {}
    meta: dict[str, str] = {}
    rows: list[list[str]] = []
    data_lines = iter(text.splitlines(keepends=True))
    for line in data_lines:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("#"):
            column = _COLUMN.match(stripped)
            if column:
                units[column.group(1).strip()] = (column.group(2) or "").strip() or None
                continue
            keyword = _KEYWORD.match(stripped)
            if keyword:
                meta[keyword.group(1)] = keyword.group(2).strip()
            continue
        break
    else:
        raise BundleError("a table has no column header")
    delimiter = meta.get("delimiter", " ").strip("'\"")
    if delimiter not in (" ", ","):
        raise BundleError(f"Unsupported ECSV delimiter {delimiter!r}")
    reader = csv.reader(
        chain([line], data_lines),
        delimiter=delimiter,
        skipinitialspace=delimiter == " ",
        strict=True,
    )
    try:
        names = next(reader)
        for fields in reader:
            if not fields:
                continue
            if len(fields) != len(names):
                raise BundleError(
                    f"a table row has {len(fields)} values, "
                    f"expected {len(names)} ({', '.join(names)})"
                )
            rows.append(fields)
    except csv.Error as error:
        raise BundleError(f"Invalid ECSV row: {error}") from error
    if len(set(names)) != len(names):
        raise BundleError("a table has duplicate column names")
    columns = {name: [row[index] for row in rows] for index, name in enumerate(names)}
    return Table(
        names=tuple(names),
        units={name: units.get(name) for name in names},
        meta=meta,
        columns=columns,
        sha256=hashlib.sha256(data).hexdigest(),
    )


class ModelBundle:
    """One resolved bundle: its canonical parameters, read by path.

    The parameter versions used by :meth:`value` and :meth:`record` are kept for
    :meth:`provenance`.
    """

    def __init__(self, directory: Path | str) -> None:
        self.directory = Path(directory)
        document = self._document()
        if document.get("format") != BUNDLE_FORMAT:
            raise BundleError(f"{self.directory}: not a resolved simulation-model bundle")
        version = str(document.get("format_version", ""))
        if version.split(".")[0] != BUNDLE_FORMAT_MAJOR:
            raise BundleError(f"{self.directory}: unsupported bundle format_version {version!r}")
        for key in ("instrument", "model_version"):
            if not isinstance(document.get(key), str) or not document[key]:
                raise BundleError(f"{self.directory}: {key} must be a non-empty string")
        self.instrument = document["instrument"]
        self.model_version = document["model_version"]
        self.design = document.get("design")
        parameters = document.get("parameters")
        if not isinstance(parameters, dict):
            raise BundleError(f"{self.directory}: parameters must be a mapping")
        for path, record in parameters.items():
            if not isinstance(path, str) or not path:
                raise BundleError(f"{self.directory}: parameter paths must be non-empty strings")
            if not isinstance(record, dict):
                raise BundleError(f"{self.directory}: parameter {path!r} must be a record")
            for key in ("owner", "parameter_version", "schema_version"):
                if not isinstance(record.get(key), str) or not record[key]:
                    raise BundleError(
                        f"{self.directory}: parameter {path!r} {key} must be a non-empty string"
                    )
            if "value" not in record:
                raise BundleError(f"{self.directory}: parameter {path!r} has no value")
        absent = document.get("absent", [])
        if not isinstance(absent, list) or any(
            not isinstance(path, str) or not path for path in absent
        ):
            raise BundleError(
                f"{self.directory}: absent must be a list of non-empty parameter paths"
            )
        overlap = set(parameters).intersection(absent)
        if overlap:
            raise BundleError(
                f"{self.directory}: parameters also declared absent: {sorted(overlap)}"
            )
        self._parameters: dict[str, Any] = parameters
        self._absent = frozenset(absent)
        self._used: dict[str, str] = {}

    def _document(self) -> dict[str, Any]:
        path = self.directory / "model.json"
        try:
            document = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise BundleError(f"cannot read {path}: {error}") from error
        if not isinstance(document, dict):
            raise BundleError(f"{path}: expected a JSON object")
        return document

    def has(self, path: str) -> bool:
        """True when the bundle holds a parameter at ``path``."""
        return path in self._parameters

    def is_absent(self, path: str) -> bool:
        """True when the bundle declares ``path`` absent (no value)."""
        return path in self._absent

    def paths(self, prefix: str) -> list[str]:
        """Parameter paths of the bundle that start with ``prefix``."""
        return [path for path in self._parameters if path.startswith(prefix)]

    def record(self, path: str) -> dict[str, Any]:
        """The full record of a parameter (owner, versions, value); records its version."""
        if path not in self._parameters:
            raise BundleError(f"{self.instrument}: missing parameter {path}")
        record = self._parameters[path]
        self._used[path] = record["parameter_version"]
        return record

    def value(self, path: str, *keys: str) -> Any:
        """The value of a parameter, or of a nested key of it (``value(path, "shaping")``).

        Records the parameter version. A parameter declared absent has no value (None).
        """
        if path not in self._parameters:
            if path in self._absent:
                return None
            raise BundleError(f"{self.instrument}: missing parameter {path}")
        value = self.record(path)["value"]
        for key in keys:
            if not isinstance(value, dict) or key not in value:
                raise BundleError(f"{path}: missing field {key!r}")
            value = value[key]
        return value

    def quantity(self, node: Any, target: str | None) -> float:
        """A ``{"value", "unit"}`` node as a finite number in ``target`` (the unit of the node is
        its own, and a node without unit is dimensionless)."""
        if not isinstance(node, dict) or "value" not in node:
            raise BundleError(f"expected a quantity with a value, found {node!r}")
        unit = node.get("unit")
        return convert(_finite(node["value"], "quantity value"), unit, target)

    def table(self, reference: Any) -> Table:
        """The ECSV table of a reference node ``{"table": "assets/..."}`` or of a parameter
        path whose value is such a node. Records the file hash in the table."""
        if isinstance(reference, str):
            reference = self.value(reference)
        if not isinstance(reference, dict) or set(reference) != {"table"}:
            raise BundleError(f"{reference!r} is not a table reference")
        relative = reference["table"]
        if not isinstance(relative, str) or not relative.startswith(ASSET_PREFIX):
            raise BundleError(f"table {relative!r} is not a bundle asset ({ASSET_PREFIX}...)")
        root = self.directory.resolve()
        file = (self.directory / relative).resolve()
        if root not in file.parents or not file.is_file():
            raise BundleError(f"table {relative!r} is missing from the bundle")
        return read_table(file.read_bytes())

    def provenance(self) -> dict[str, str]:
        """Parameter versions of the parameters read so far, sorted by path."""
        return dict(sorted(self._used.items()))
