"""In-telescope path length from an optical model (synthetic test geometry, not CTAO)."""

from pathlib import Path

import pytest
from obdeect.propagation.optics_path import _path_m, in_telescope_path_m
from telescope_bundles import compile_telescope, dual, segmented


def build(telescope, directory: Path):
    return compile_telescope(telescope, directory / "bundle")


def test_path_single_mirror_formula():
    # Focal length from the primary vertex to the focus: |f0 - p0|.
    assert _path_m(0.5, None, 8.5) == pytest.approx(8.0)
    assert _path_m(8.5, None, 0.5) == pytest.approx(8.0)


def test_path_dual_mirror_formula():
    # |p0 - s0| + |s0 - f0| with the secondary between primary and focus.
    assert _path_m(0.0, 3.0, 2.5) == pytest.approx(3.5)
    # Secondary beyond the focus: the formula uses absolute distances.
    assert _path_m(0.0, 3.0, 4.0) == pytest.approx(4.0)


@pytest.mark.parametrize("mirror_offset_m", [0.0, -0.5])
def test_dual_mirror_model(mirror_offset_m, tmp_path):
    # Primary vertex 0 (shifted by the mirror offset), secondary 3.0 m, focus 2.5 m.
    # The mirror offset moves all three positions equally, so the path is 3.5 m.
    model = build(dual(mirror_offset_m=mirror_offset_m), tmp_path)
    assert in_telescope_path_m(model) == pytest.approx(3.5)


def test_dual_mirror_model_from_file(tmp_path):
    model = build(dual(), tmp_path)
    path = tmp_path / "model.json"
    model.save(path)
    assert in_telescope_path_m(str(path)) == pytest.approx(in_telescope_path_m(model))
    assert in_telescope_path_m(path) == pytest.approx(3.5)


@pytest.mark.parametrize("mirror_offset_m", [0.0, -0.5, 0.3])
def test_segmented_single_mirror_model(mirror_offset_m, tmp_path):
    # Compiled single mirror with facets: the dish vertex is at -mirror_offset, the focus at the
    # focal length above it, so the path is the focal length (8 m) for any offset.
    model = build(segmented(mirror_offset_m=mirror_offset_m), tmp_path)
    assert model.document["optics"]["primary"]["vertex_z_m"] == pytest.approx(-mirror_offset_m)
    assert in_telescope_path_m(model) == pytest.approx(8.0)


def test_segmented_model_from_file(tmp_path):
    model = build(segmented(), tmp_path)
    path = tmp_path / "segmented.json"
    model.save(path)
    assert in_telescope_path_m(path) == pytest.approx(8.0)


def test_pathlen_command_prints_metres(tmp_path, capsys):
    from obdeect.propagation.optics_path import main

    model = build(segmented(), tmp_path)
    path = tmp_path / "segmented.json"
    model.save(path)
    assert main([str(path)]) == 0
    assert float(capsys.readouterr().out) == pytest.approx(8.0)


def test_pathlen_command_reports_missing_file(tmp_path, capsys):
    from obdeect.propagation.optics_path import main

    assert main([str(tmp_path / "missing.json")]) == 1
    assert capsys.readouterr().err.startswith("obdeect propagation pathlen: ")


def test_model_without_optics_section_is_not_an_optical_model(tmp_path):
    model = build(segmented(), tmp_path)
    document = {key: value for key, value in model.document.items() if key != "optics"}
    model._document = document  # the compiled document, without its optics section
    with pytest.raises(ValueError, match="has no 'optics' section: it is not an optical model"):
        in_telescope_path_m(model)


def test_exported_from_the_package():
    import obdeect.propagation as propagation

    assert propagation.in_telescope_path_m is in_telescope_path_m


def test_rejects_unsupported_argument():
    with pytest.raises(TypeError):
        in_telescope_path_m(3.5)
