"""Reader of resolved simulation-model bundles (synthetic bundles only)."""

import hashlib
import json

import numpy as np
import pytest
from obdeect.stream.model_bundle import BundleError, ModelBundle, convert, read_table

TABLE = """# %ECSV 1.0
# ---
# datatype:
# - {name: id, datatype: string, description: "Element name."}
# - {name: diameter, unit: cm, datatype: float64, description: "Diameter."}
# - {name: enabled, datatype: string}
# meta:
#   coordinate_frame: primary_mirror_frame
id diameter enabled
mast 10.0 True
plate 250.0 False
"""


def write_bundle(root, parameters, *, version="1.4.0", absent=(), tables=None):
    root.mkdir(parents=True, exist_ok=True)
    document = {
        "format": "ctao.simulation-model.resolved",
        "format_version": version,
        "instrument": "TEST-01",
        "model_version": "1.2.3",
        "design": "TEST-design",
        "absent": list(absent),
        "parameters": {
            path: {
                "owner": "TEST-design",
                "parameter_version": f"{index + 1}.0.0",
                "schema_version": "1.0.0",
                "value": value,
            }
            for index, (path, value) in enumerate(parameters.items())
        },
    }
    (root / "model.json").write_text(json.dumps(document), encoding="utf-8")
    for relative, text in (tables or {}).items():
        target = root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")
    return root


@pytest.fixture
def bundle_dir(tmp_path):
    return write_bundle(
        tmp_path / "bundle",
        {
            "telescope.optics.focal_length": {"value": 2.5, "unit": "m"},
            "telescope.optics.focus_offset": {
                "axial_offset": {"value": 12.0, "unit": "cm"},
            },
            "telescope.camera.trigger.logic": {
                "type": "digital_sum",
                "threshold": {"unit": "count", "value": 62},
                "shaping": {"table": "assets/TEST-design/dsum_shaping-1.0.0.ecsv"},
                "nested": [{"deep": {"table": "assets/TEST-design/structure.ecsv"}}],
            },
            "telescope.camera.trigger.pixel.maximum_current": {"value": 4.0, "unit": "uA"},
            "telescope.optics.primary.segmented.mirror_panel": {"table": "assets/x.ecsv"},
        },
        absent=["telescope.mono_event_selection"],
        tables={
            "assets/TEST-design/dsum_shaping-1.0.0.ecsv": (
                "# %ECSV 1.0\n# ---\n# datatype:\n"
                "# - {name: sample, unit: ns, datatype: int64}\n"
                "# - {name: weight, datatype: float64}\n"
                "# - {name: flag, datatype: string}\n"
                "sample weight flag\n0 0.5 True\n1 1.5 False\n"
            ),
            "assets/TEST-design/structure.ecsv": TABLE,
            "assets/x.ecsv": (
                "# %ECSV 1.0\n# ---\n# datatype:\n# - {name: a, datatype: float64}\na\n1\n"
            ),
        },
    )


def test_convert_explicit_units_and_arrays():
    assert convert(2.0, "m", "m") == 2.0
    assert convert(250.0, "cm", "m") == pytest.approx(2.5)
    assert convert(3.0, "V", "mV") == pytest.approx(3000.0)
    assert convert(None, None, "count") is None
    np.testing.assert_allclose(convert(np.array([1.0, 2.0]), "cm", "m"), [0.01, 0.02])


def test_convert_rejects_unknown_units_and_dimension_changes():
    with pytest.raises(BundleError, match="Cannot convert"):
        convert(1.0, "parsec", "m")
    with pytest.raises(BundleError, match="Cannot convert"):
        convert(1.0, "ns", "m")
    with pytest.raises(BundleError, match="Cannot convert"):
        convert(1.0, None, "m")


def test_rejects_other_formats_and_major_versions(tmp_path):
    write_bundle(tmp_path / "major", {}, version="2.0.0")
    with pytest.raises(BundleError, match="format_version"):
        ModelBundle(tmp_path / "major")
    other = write_bundle(tmp_path / "other", {})
    document = json.loads((other / "model.json").read_text())
    document["format"] = "something-else"
    (other / "model.json").write_text(json.dumps(document))
    with pytest.raises(BundleError, match="not a resolved"):
        ModelBundle(other)


def test_bundle_identity_must_be_named(tmp_path):
    root = write_bundle(tmp_path / "bundle", {})
    document = json.loads((root / "model.json").read_text())
    del document["instrument"]
    (root / "model.json").write_text(json.dumps(document))
    with pytest.raises(BundleError, match="instrument must be a non-empty string"):
        ModelBundle(root)


@pytest.mark.parametrize(
    ("record", "message"),
    [
        (None, "must be a record"),
        ({"owner": "x", "schema_version": "1.0.0", "value": 1}, "parameter_version"),
        (
            {"owner": "x", "parameter_version": 3, "schema_version": "1.0.0", "value": 1},
            "parameter_version",
        ),
        ({"owner": "x", "parameter_version": "1", "schema_version": "1"}, "no value"),
    ],
)
def test_parameter_records_are_validated(tmp_path, record, message):
    root = write_bundle(tmp_path / "bundle", {})
    document = json.loads((root / "model.json").read_text())
    document["parameters"]["p"] = record
    (root / "model.json").write_text(json.dumps(document))
    with pytest.raises(BundleError, match=message):
        ModelBundle(root)


def test_absent_paths_are_validated_and_cannot_overlap(tmp_path):
    root = write_bundle(tmp_path / "bundle", {"p": 1}, absent=["p"])
    with pytest.raises(BundleError, match="also declared absent"):
        ModelBundle(root)
    document = json.loads((root / "model.json").read_text())
    document["absent"] = "p"
    (root / "model.json").write_text(json.dumps(document))
    with pytest.raises(BundleError, match="absent must be a list"):
        ModelBundle(root)


def test_values_records_and_provenance(bundle_dir):
    bundle = ModelBundle(bundle_dir)
    assert bundle.instrument == "TEST-01"
    assert bundle.model_version == "1.2.3"
    assert bundle.design == "TEST-design"
    assert bundle.has("telescope.optics.focal_length")
    assert not bundle.has("telescope.camera.trigger.nothing")
    assert bundle.paths("telescope.camera.trigger.") == [
        "telescope.camera.trigger.logic",
        "telescope.camera.trigger.pixel.maximum_current",
    ]
    assert bundle.provenance() == {}
    assert bundle.value("telescope.mono_event_selection") is None
    assert bundle.is_absent("telescope.mono_event_selection")
    assert bundle.record("telescope.camera.trigger.pixel.maximum_current")["owner"] == "TEST-design"
    assert bundle.value("telescope.camera.trigger.logic", "threshold") == {
        "unit": "count",
        "value": 62,
    }
    assert bundle.provenance() == {
        "telescope.camera.trigger.logic": "3.0.0",
        "telescope.camera.trigger.pixel.maximum_current": "4.0.0",
    }


def test_missing_parameters_and_fields_are_errors(bundle_dir):
    bundle = ModelBundle(bundle_dir)
    with pytest.raises(BundleError, match="missing parameter"):
        bundle.value("telescope.camera.trigger.unknown")
    with pytest.raises(BundleError, match="missing field"):
        bundle.value("telescope.camera.trigger.logic", "clipping")


def test_quantities_convert_to_the_target_unit(bundle_dir):
    bundle = ModelBundle(bundle_dir)
    focal_length = bundle.value("telescope.optics.focal_length")
    axial_offset = bundle.value("telescope.optics.focus_offset", "axial_offset")
    assert bundle.quantity(focal_length, "m") == 2.5
    assert bundle.quantity(axial_offset, "m") == pytest.approx(0.12)
    assert bundle.quantity({"value": 62}, "count") == 62.0
    with pytest.raises(BundleError, match="finite number"):
        bundle.quantity({"value": True, "unit": "m"}, "m")
    with pytest.raises(BundleError, match="finite number"):
        bundle.quantity({"value": float("nan"), "unit": "m"}, "m")
    with pytest.raises(BundleError, match="Cannot convert"):
        bundle.quantity({"value": 1.0, "unit": "ns"}, "m")


def test_integer_column_rejects_fractional_values():
    table = read_table(
        b"# %ECSV 1.0\n# ---\n# datatype:\n# - {name: n, datatype: float64}\nn\n1.0\n2.5\n"
    )
    with pytest.raises(BundleError, match="not an integer"):
        table.integers("n")
    invalid = read_table(b"n\nTrue\n")
    with pytest.raises(BundleError, match="not an integer"):
        invalid.integers("n")
    with pytest.raises(BundleError, match="non-numeric"):
        invalid.values("n")


def test_table_reference_at_any_depth_resolves_relative_to_the_bundle(bundle_dir):
    bundle = ModelBundle(bundle_dir)
    shaping = bundle.value("telescope.camera.trigger.logic", "shaping")
    table = bundle.table(shaping)
    assert table.names == ("sample", "weight", "flag")
    assert table.unit("sample") == "ns"
    assert table.unit("weight") is None
    np.testing.assert_allclose(table.values("weight"), [0.5, 1.5])
    assert table.integers("sample") == [0, 1]
    assert table.booleans("flag") == [True, False]
    assert len(table) == 2
    # A parameter path whose value is the reference, and a deeper reference.
    deep = bundle.value("telescope.camera.trigger.logic", "nested")[0]["deep"]
    assert bundle.table(deep).meta == {"coordinate_frame": "primary_mirror_frame"}
    assert bundle.table("telescope.optics.primary.segmented.mirror_panel").column("a") == ["1"]


def test_table_values_convert_declared_units(bundle_dir):
    bundle = ModelBundle(bundle_dir)
    table = bundle.table(bundle.value("telescope.camera.trigger.logic", "nested")[0]["deep"])
    np.testing.assert_allclose(table.values("diameter", "m"), [0.1, 2.5])
    with pytest.raises(BundleError, match="Cannot convert"):
        table.values("diameter", "V")


def test_table_hash_is_the_sha256_of_the_file(bundle_dir):
    bundle = ModelBundle(bundle_dir)
    table = bundle.table("telescope.optics.primary.segmented.mirror_panel")
    data = (bundle_dir / "assets/x.ecsv").read_bytes()
    assert table.sha256 == hashlib.sha256(data).hexdigest()


def test_table_references_must_stay_inside_the_bundle(tmp_path):
    outside = tmp_path / "outside.ecsv"
    outside.write_text("a\n1\n")
    root = write_bundle(
        tmp_path / "b",
        {
            "p.escape": {"table": "../outside.ecsv"},
            "p.absolute": {"table": str(outside)},
            "p.wrong_folder": {"table": "data/x.ecsv"},
            "p.missing": {"table": "assets/missing.ecsv"},
            "p.not_a_reference": {"table": "assets/x.ecsv", "extra": 1},
        },
    )
    bundle = ModelBundle(root)
    for path in ("p.escape", "p.absolute", "p.wrong_folder", "p.missing", "p.not_a_reference"):
        with pytest.raises(BundleError):
            bundle.table(path)


def test_table_parsing_rejects_ragged_rows_and_duplicate_columns():
    with pytest.raises(BundleError, match="values, expected"):
        read_table(b"a b\n1\n")
    with pytest.raises(BundleError, match="duplicate"):
        read_table(b"a a\n1 2\n")
    with pytest.raises(BundleError, match="no column header"):
        read_table(b"# only comments\n")


def test_booleans_must_be_written_as_true_or_false():
    table = read_table(b"flag\nyes\n")
    with pytest.raises(BundleError, match="not boolean"):
        table.booleans("flag")
    with pytest.raises(BundleError, match="no column"):
        table.column("other")


@pytest.mark.parametrize("delimiter", [" ", ","])
def test_quoted_columns_and_percentages(delimiter):
    text = (
        f"# delimiter: '{delimiter}'\n"
        "# - {name: response, unit: '%', datatype: float64}\n"
        f"name{delimiter}response\n"
        f'"camera ""support"""{delimiter}50\n'
    )
    table = read_table(text.encode())
    assert table.column("name") == ['camera "support"']
    assert table.values("response", "1").tolist() == [0.5]
    assert convert(0.5, None, "%") == 50


def test_unclosed_quote_is_rejected():
    with pytest.raises(BundleError, match="Invalid ECSV"):
        read_table(b'name value\n"unclosed 1\n')
