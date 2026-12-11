"""obdeect stream to-grisu: Python API and command line."""

import subprocess

import numpy as np
import obdeect.stream as obdeect_stream
import pytest
from obdeect.stream.cli import find_program


def _write_stream(path, weight=1.0, atmosphere="applied", wavelength=400.0, shower=True):
    efficiency_status = {
        "factors": "atmosphere",
        "atmosphere.state": atmosphere,
        "atmosphere.source": "pytest",
    }
    columns = {
        "x": np.array([1.5], np.float32),
        "y": np.array([0.5], np.float32),
        "cx": np.array([0.0], np.float32),
        "cy": np.array([0.5], np.float32),
        "t": np.array([12.5], np.float32),
        "w": np.array([weight], np.float32),
        "zem": np.array([20000.0], np.float32),
        "wavelength": np.array([wavelength], np.float32),
    }
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write(
            "run",
            {
                "run_number": 5,
                "observation_level_m": 2200.0,
                "telescope_x_m": np.array([10.0]),
                "telescope_y_m": np.array([20.0]),
            },
        )
        writer.write("efficiency_status", efficiency_status)
        event = {"event_number": 1}
        if shower:
            event.update({
                "primary_id": 14,
                "energy_gev": 1000.0,
                "zenith_rad": np.pi / 2,
                "azimuth_rad": 0.0,
                "first_interaction_m": 25000.0,
                "core_x_m": np.array([100.0]),
                "core_y_m": np.array([50.0]),
            })
        writer.write("event", event)
        writer.write("telescope", {"telescope_id": 1, "frame": "ground", "array_index": 0})
        writer.write_photons(1, "ground", 0, columns)
        writer.write("telescope_end", {"telescope_id": 1})
        writer.write("event_end", {})
        writer.write("run_end", {})


def _body(text):
    return text.split("* DATAF  <-- end of header flag\n", 1)[1]


def test_stream_to_grisu_text(tmp_path):
    stream = tmp_path / "run.pst"
    _write_stream(stream)
    config = tmp_path / "TLLOC.dat"
    config.write_text("* a comment\n* TLLOC 4 -20.1 -10.0 0 0 0 0\n")
    out = tmp_path / "run.grisu"
    obdeect_stream.stream_to_grisu(stream, out, config, qe=0.5, event_details=True)
    text = out.read_text()
    assert text.startswith("* HEADF  <-- Start of header flag\n")
    assert _body(text) == (
        "R 0.5\nH 2200\n"
        "S 1 -50 -100 0 -1 25000 -1 -1 -1\n"
        "C 25000 -1 1\n"
        "P -20.5 -11.5 -0.5 +0 +20000 +12.5 400 3 4\n"
    )


def test_unmatched_telescope_warns(tmp_path):
    stream = tmp_path / "run.pst"
    _write_stream(stream)
    config = tmp_path / "TLLOC.dat"
    config.write_text("* TLLOC 4 100 100 0 0 0 0\n")
    with pytest.warns(UserWarning, match="skipped 1 telescope"):
        obdeect_stream.stream_to_grisu(stream, tmp_path / "run.grisu", config)
    assert "P " not in (tmp_path / "run.grisu").read_text()


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({"weight": 2.0}, "above 1"),
        ({"weight": 0.5}, "below 1"),
        ({"atmosphere": "pending"}, "atmosphere"),
        ({"wavelength": 0.0}, "wavelength"),
    ],
)
def test_errors(tmp_path, options, message):
    stream = tmp_path / "run.pst"
    _write_stream(stream, **options)
    with pytest.raises(RuntimeError, match=message):
        obdeect_stream.stream_to_grisu(stream, tmp_path / "run.grisu")


def test_expand_bunches(tmp_path):
    stream = tmp_path / "run.pst"
    _write_stream(stream, weight=3.0)
    obdeect_stream.stream_to_grisu(stream, tmp_path / "run.grisu", expand_bunches=True)
    assert (tmp_path / "run.grisu").read_text().count("\nP ") == 3


@pytest.mark.skipif(
    find_program("obdeect.stream", "obdeect-stream-to-grisu") is None,
    reason="obdeect stream to-grisu is not installed",
)
def test_cli_matches_python(tmp_path):
    stream = tmp_path / "run.pst"
    _write_stream(stream)
    obdeect_stream.stream_to_grisu(stream, tmp_path / "py.grisu")
    result = subprocess.run(
        [find_program("obdeect.stream", "obdeect-stream-to-grisu"), str(stream)],
        capture_output=True,
        check=True,
        text=True,
    )
    # Headers differ only in the producer line.
    assert _body(result.stdout) == _body((tmp_path / "py.grisu").read_text())
    failure = subprocess.run(
        [
            find_program("obdeect.stream", "obdeect-stream-to-grisu"),
            "--telescope-config",
            str(tmp_path / "missing"),
            str(stream),
        ],
        capture_output=True,
        check=False,
        text=True,
    )
    assert failure.returncode == 1
    assert "cannot open telescope config" in failure.stderr


def test_light_source_options_supply_the_event_keys(tmp_path):
    stream = tmp_path / "run.pst"
    _write_stream(stream, shower=False)
    config = tmp_path / "TLLOC.dat"
    config.write_text("* TLLOC 4 -20.1 -10.0 0 0 0 0\n")
    out = tmp_path / "run.grisu"
    with pytest.raises(RuntimeError, match="energy_gev"):
        obdeect_stream.stream_to_grisu(stream, out, config)
    obdeect_stream.stream_to_grisu(
        stream,
        out,
        config,
        primary_id=1,
        energy_gev=1.0,
        telescope_zenith_deg=15.0,
        telescope_azimuth_deg=270.0,
        first_interaction_m=0.0,
    )
    text = out.read_text()
    assert "PTYPE: 1\n* DATAF" in text
    assert "* Primary zenith [deg]: 15\n" in text
    assert _body(text).splitlines()[2] == "S 0.001 0 0 0.258819045 0 0 -1 -1 -1"


@pytest.mark.parametrize("value", ["1.5", "-1", "9223372036854775808"])
def test_cli_rejects_invalid_primary_id(value):
    program = find_program("obdeect.stream", "obdeect-stream-to-grisu")
    if program is None:
        pytest.skip("obdeect stream to-grisu is not installed")
    result = subprocess.run([program, "--primary-id", value], capture_output=True, text=True)
    assert result.returncode != 0
    assert "--primary-id" in result.stderr
