"""Table helpers of the bundle importer: linear interpolation and structure rows."""

import math

import pytest
from obdeect.ray_tracing.errors import ModelError
from obdeect.ray_tracing.importers.tables import interpolate_linear, read_structure_rows
from obdeect.stream.model_bundle import read_table
from telescopes import STRUCTURE


def test_linear_interpolation_clamps_at_the_ends():
    axis, values = [0.0, 1.0, 3.0], [0.0, 2.0, 2.0]
    assert interpolate_linear(axis, values, 0.5) == pytest.approx(1.0)
    assert interpolate_linear(axis, values, 2.0) == pytest.approx(2.0)
    assert interpolate_linear(axis, values, -1.0) == 0.0
    assert interpolate_linear(axis, values, 10.0) == 2.0


def test_structure_rows():
    table = read_structure_rows(read_table(STRUCTURE.encode()), "s")
    assert table["frame"] == "primary_mirror_frame"
    assert table["columns"][:5] == ["id", "group", "shape", "diameter", "x1"]
    mast, plate = table["rows"]
    assert mast["id"] == "mast-0" and mast["shape"] == "cylinder" and mast["diameter"] == 0.1
    assert math.isnan(mast["x3"]) and math.isnan(plate["diameter"])
    assert math.isclose(plate["z4"], 3.2)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        (STRUCTURE.replace("diameter, unit: m", "diameter, unit: cm"), "metres"),
        (STRUCTURE.replace("#   coordinate_frame: primary_mirror_frame\n", ""), "coordinate_frame"),
        (STRUCTURE.replace("0.1 0.0 1.6", "inf 0.0 1.6"), "infinite"),
    ],
)
def test_structure_rows_are_checked(text, message):
    with pytest.raises(ModelError, match=message):
        read_structure_rows(read_table(text.encode()), "s")
