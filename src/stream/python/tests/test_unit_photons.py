"""obdeect stream to-photons: Python API and command line."""

import subprocess

import numpy as np
import obdeect.stream as obdeect_stream
import pytest
from obdeect.stream.cli import find_program

ROWS = 2000
WEIGHT = 4.0


def _write_weighted(path, cx=0.0, cy=0.0):
    columns = {
        "x": np.full(ROWS, 1.0, np.float32),
        "y": np.full(ROWS, 2.0, np.float32),
        "cx": np.full(ROWS, cx, np.float32),
        "cy": np.full(ROWS, cy, np.float32),
        "t": np.arange(ROWS, dtype=np.float32),
        "w": np.full(ROWS, WEIGHT, np.float32),
    }
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", {"run_number": 1, "observation_level_m": 2000.0})
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1, "frame": "ground"})
        writer.write_photons(1, "ground", 0, columns)
        writer.write("telescope_end", {"telescope_id": 1})
        writer.write("event_end", {})
        writer.write("run_end", {})


def _read(path):
    rows, weights, fraction = 0, [], None
    for record in obdeect_stream.Reader(str(path)):
        if record["type"] == "run":
            fraction = record["metadata"].get("photon_fraction")
        columns = record.get("columns")
        if record["type"] == "photons" and columns:
            rows += len(columns["w"])
            weights.append(np.asarray(columns["w"]))
    return rows, np.concatenate(weights) if weights else np.array([]), fraction


def test_mean_is_weight_times_keep(tmp_path):
    _write_weighted(tmp_path / "w.pst")
    count = obdeect_stream.stream_to_photons(tmp_path / "w.pst", tmp_path / "u.pst", keep=0.5)
    rows, weights, fraction = _read(tmp_path / "u.pst")
    expected = ROWS * WEIGHT * 0.5
    assert rows == count
    assert abs(rows - expected) < 5 * np.sqrt(expected)
    assert np.all(weights == 1.0)
    assert fraction == 0.5


def test_field_of_view_and_azimuth(tmp_path):
    # Light travelling towards -x and down at zenith 30 comes from the north: a telescope
    # pointing north (azimuth 0) at zenith 30 sees it, one pointing south does not.
    _write_weighted(tmp_path / "w.pst", cx=-0.5)
    seen = obdeect_stream.stream_to_photons(
        tmp_path / "w.pst",
        tmp_path / "north.pst",
        fov_radius_deg=5.0,
        telescope_zenith_deg=30.0,
        telescope_azimuth_deg=0.0,
    )
    assert seen > 0
    missed = obdeect_stream.stream_to_photons(
        tmp_path / "w.pst",
        tmp_path / "south.pst",
        fov_radius_deg=5.0,
        telescope_zenith_deg=30.0,
        telescope_azimuth_deg=180.0,
    )
    assert missed == 0


def test_errors(tmp_path):
    _write_weighted(tmp_path / "w.pst")
    with pytest.raises((RuntimeError, ValueError), match="fraction"):
        obdeect_stream.stream_to_photons(tmp_path / "w.pst", tmp_path / "u.pst", keep=0.0)
    with pytest.raises((RuntimeError, ValueError), match="pointing"):
        obdeect_stream.stream_to_photons(tmp_path / "w.pst", tmp_path / "u.pst", fov_radius_deg=5.0)
    with pytest.raises(RuntimeError, match="max-photons"):
        obdeect_stream.stream_to_photons(tmp_path / "w.pst", tmp_path / "u.pst", max_photons=10)


@pytest.mark.skipif(
    find_program("obdeect.stream", "obdeect-stream-to-photons") is None,
    reason="obdeect stream to-photons is not installed",
)
def test_cli_matches_python(tmp_path):
    _write_weighted(tmp_path / "w.pst")
    obdeect_stream.stream_to_photons(tmp_path / "w.pst", tmp_path / "py.pst", keep=0.5, seed=3)
    subprocess.run(
        [
            find_program("obdeect.stream", "obdeect-stream-to-photons"),
            "--keep",
            "0.5",
            "--seed",
            "3",
            "-o",
            str(tmp_path / "cli.pst"),
            str(tmp_path / "w.pst"),
        ],
        capture_output=True,
        check=True,
        text=True,
    )
    assert _read(tmp_path / "cli.pst")[0] == _read(tmp_path / "py.pst")[0]
