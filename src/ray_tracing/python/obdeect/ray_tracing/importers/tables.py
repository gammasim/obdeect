"""Table helpers of the bundle importer: linear interpolation and opaque-structure rows."""

from __future__ import annotations

import bisect
import math
from typing import Any

from obdeect.ray_tracing.errors import ModelError
from obdeect.stream.model_bundle import Table

STRUCTURE_FRAME = "primary_mirror_frame"
_STRUCTURE_TEXT = ("id", "group", "shape")


def interpolate_linear(axis: list[float], values: list[float], x: float) -> float:
    """Linear interpolation of a 1-D table at x; x outside the axis takes the nearest end."""
    x = min(max(x, axis[0]), axis[-1])
    low = min(max(bisect.bisect_right(axis, x) - 1, 0), len(axis) - 2)
    t = (x - axis[low]) / (axis[low + 1] - axis[low])
    return (1 - t) * values[low] + t * values[low + 1]


def read_structure_rows(table: Table, name: str) -> dict[str, Any]:
    """Rows of a structure table: ``{"frame", "columns", "rows"}``.

    Numeric columns are floats (``nan`` marks a column a row does not use); the text columns
    ``id``, ``group`` and ``shape`` are strings. Every other column is declared in metres.
    """
    frame = table.meta.get("coordinate_frame")
    if frame is None:
        raise ModelError(f"{name} does not declare a coordinate_frame")
    for column in table.names:
        if column not in _STRUCTURE_TEXT and table.unit(column) != "m":
            raise ModelError(f"{name}: column {column} must be declared in metres")
    columns = {column: table.column(column) for column in table.names}
    rows = []
    for index in range(len(table)):
        row: dict[str, Any] = {}
        for column in table.names:
            text = columns[column][index]
            if column in _STRUCTURE_TEXT:
                row[column] = text
                continue
            try:
                row[column] = float(text)
            except ValueError as error:
                raise ModelError(f"{name} row {index}: invalid {column}") from error
            if math.isinf(row[column]):
                raise ModelError(f"{name} row {index}: infinite {column}")
        rows.append(row)
    if not rows:
        raise ModelError(f"{name} is empty")
    return {"frame": frame, "columns": list(table.names), "rows": rows}
