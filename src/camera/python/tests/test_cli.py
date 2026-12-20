"""``obdeect camera check`` and ``obdeect camera run``."""

import copy
import json
import math
import os
import re
import struct
import subprocess
from threading import Event
from types import SimpleNamespace

import numpy as np
import obdeect.stream as obdeect_stream
import pytest
from obdeect.camera import cli, eventio, simulate
from obdeect.camera.cli import run
from obdeect.stream.cli import find_program


def test_check(tmp_path, model, capsys):
    path = tmp_path / "camera.json"
    path.write_text(json.dumps(model), encoding="utf-8")
    assert cli.check([str(path), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["pixels"] == 7


def test_check_reports_errors(tmp_path, model, capsys):
    model["pixels"]["qe_scale"] = [1.0]
    path = tmp_path / "camera.json"
    path.write_text(json.dumps(model), encoding="utf-8")
    assert cli.check([str(path)]) == 1
    assert "qe_scale" in capsys.readouterr().err


def _columns(n, x=0.0, w=2000.0, wavelength=400.0, frame_cz=1.0):
    """Camera-frame photons at (x, 0) moving at the camera (cx = cy = 0, cz = 1)."""
    return {
        "x": np.full(n, x, np.float32),
        "y": np.zeros(n, np.float32),
        "cx": np.zeros(n, np.float32),
        "cy": np.zeros(n, np.float32),
        "cz": np.full(n, frame_cz, np.float32),
        "t": np.zeros(n, np.float32),
        "w": np.full(n, w, np.float32),
        "wavelength": np.full(n, wavelength, np.float32),
    }


def _write_stream(path, frame="camera"):
    """Two events. Event 1: telescope 1 bright in two chunks (first_index 0 and 2), telescope 2 in
    a gap. Event 2: telescope 1 without photons, telescope 2 bright."""
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", {"run_number": 1})
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1, "frame": frame})
        writer.write_photons(1, frame, 0, _columns(2))
        writer.write_photons(1, frame, 2, _columns(1))
        writer.write("telescope_end", {"telescope_id": 1, "photons": 6000.0})
        writer.write("telescope", {"telescope_id": 2, "frame": frame})
        writer.write_photons(2, frame, 0, _columns(2, x=5.0, w=100.0))
        writer.write("telescope_end", {"telescope_id": 2, "photons": 200.0})
        writer.write("event_end", {})
        writer.write("event", {"event_number": 2})
        writer.write("telescope", {"telescope_id": 1, "frame": frame})
        writer.write("telescope_end", {"telescope_id": 1, "photons": 0.0})
        writer.write("telescope", {"telescope_id": 2, "frame": frame})
        writer.write_photons(2, frame, 0, _columns(1))
        writer.write("telescope_end", {"telescope_id": 2, "photons": 2000.0})
        writer.write("event_end", {})
        writer.write("run_end", {})


@pytest.fixture
def model_file(tmp_path, model):
    path = tmp_path / "camera.json"
    path.write_text(json.dumps(model), encoding="utf-8")
    return path


def test_run_writes_npz(tmp_path, model, model_file):
    stream = tmp_path / "photons.pst"
    output = tmp_path / "out.npz"
    _write_stream(stream)
    assert (
        run([
            str(model_file),
            str(stream),
            "--seed",
            "9",
            "--output",
            str(output),
        ])
        == 0
    )

    with np.load(output) as data:
        assert sorted(data.files) == sorted([
            "seed",
            "realized",
            "run",
            "nsb_scale",
            "camera_name",
            "pixel_id",
            "event",
            "telescope",
            "reuse",
            "pedestal",
            "triggered",
            "skipped",
            "time_origin",
            "trigger_time",
            "first_group",
            "group_fired",
            "group_time",
            "rows",
            "weight_in",
            "weight_gap",
            "weight_masked",
            "weight_back",
            "photoelectrons_primary",
            "photoelectrons_nsb",
            "pe_pixel",
            "pe_nsb_pixel",
            "pe_first_time",
            "readout_start",
            "readout_forced",
            "readout_index",
            "samples",
        ])
        assert int(data["seed"]) == 9
        assert bool(data["realized"]) is True
        assert int(data["run"]) == 1
        assert str(data["camera_name"]) == "test-hex7"
        assert data["event"].tolist() == [1, 1, 2, 2]
        assert data["telescope"].tolist() == [1, 2, 1, 2]
        assert data["reuse"].tolist() == [0, 0, 0, 0]
        assert data["triggered"].tolist() == [True, False, False, True]
        assert data["group_fired"].shape == (4, 1)
        assert data["group_time"].shape == (4, 1)
        assert data["rows"].tolist() == [3, 2, 0, 1]
        assert data["weight_gap"][1] == pytest.approx(200.0)
        assert data["photoelectrons_nsb"].tolist() == [0, 0, 0, 0]
        assert data["readout_index"].tolist() == [0, -1, -1, 1]
        assert data["samples"].dtype == np.uint16
        assert data["samples"].shape == (2, 2, 7, 40)
        assert np.isnan(data["trigger_time"][1])
        assert np.isfinite(data["readout_start"][0])
        assert np.isnan(data["readout_start"][2])

        # Per-pixel truth: light only in the centre pixel (0) of the hex7 model; the gap photons
        # of event 1, telescope 2 give no photoelectrons.
        assert data["pe_pixel"].dtype == np.uint32
        assert data["pe_pixel"].shape == (4, 7)
        assert data["pe_nsb_pixel"].dtype == np.uint32
        assert data["pe_nsb_pixel"].shape == (4, 7)
        assert data["pe_first_time"].dtype == np.float32
        assert data["pe_first_time"].shape == (4, 7)
        assert data["pe_pixel"][:, 0].tolist() == data["photoelectrons_primary"].tolist()
        assert not data["pe_pixel"][:, 1:].any()
        assert not data["pe_nsb_pixel"].any()
        assert np.isfinite(data["pe_first_time"][0, 0])
        assert np.isnan(data["pe_first_time"][0, 1:]).all()
        assert np.isnan(data["pe_first_time"][1]).all()

        # The two chunks of event 1, telescope 1 are one telescope block: same result as one call.
        camera = simulate.compile_camera(model)
        photons = {
            name: np.concatenate([_columns(2)[name], _columns(1)[name]])
            for name in simulate.REQUIRED_PHOTON_COLUMNS
        }
        expected = simulate.simulate_telescope(
            camera, photons, seed=9, event=1, telescope=1, first_index=0
        )
        assert data["trigger_time"][0] == pytest.approx(expected.time)
        assert data["photoelectrons_primary"][0] == expected.photoelectrons_primary
        assert np.array_equal(data["samples"][0], expected.samples)


def test_run_telescope_selection(tmp_path, model_file, capsys):
    stream = tmp_path / "photons.pst"
    output = tmp_path / "out.npz"
    _write_stream(stream)
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "1",
            "--telescope",
            "2",
            "--output",
            str(output),
        ])
        == 0
    )
    with np.load(output) as data:
        assert data["telescope"].tolist() == [2, 2]
        assert data["triggered"].tolist() == [False, True]
        assert data["readout_index"].tolist() == [-1, 0]
    assert "telescope events" in capsys.readouterr().out


def test_run_rejects_non_camera_frame(tmp_path, model_file, capsys):
    stream = tmp_path / "ground.pst"
    output = tmp_path / "out.npz"
    _write_stream(stream, frame="ground")
    assert cli.run([str(model_file), str(stream), "--seed", "1", "--output", str(output)]) == 1
    err = capsys.readouterr().err
    assert "ground frame" in err
    assert "camera-frame" in err
    assert not output.exists()


def _qe_variations(sigma):
    """Run-level variations with only the QE spread (event-level keys are required but zero)."""
    return {
        "qe_relative_sigma": sigma,
        "gain_relative_sigma": 0.0,
        "voltage_relative_sigma": 0.0,
        "sensitivity_relative_sigma": [],
        "pedestal_sigma": [],
        "discriminator_threshold_sigma": 0.0,
        "discriminator_gate_length_sigma": 0.0,
        "discriminator_time_over_threshold_sigma": 0.0,
        "transit_time_sigma": 0.0,
        "pedestal_event_sigma": [],
        "flatfielding": True,
        "voltage": {
            "transit_time": 20.0,
            "transit_time_first_dynode": 9.7,
            "first_dynode_fraction": 0.27,
            "gain_index": 4.0,
        },
    }


def _grid_model(model, nx=50, ny=40, sigma=None):
    """Square camera of nx x ny (default 2000) pixels, 0.02 m pitch, one group of all pixels."""
    model = copy.deepcopy(model)
    n = nx * ny
    xs = [(i % nx - (nx - 1) / 2) * 0.02 for i in range(n)]
    ys = [(i // nx - (ny - 1) / 2) * 0.02 for i in range(n)]
    model["pixel_shape"] = "square"
    model["pixel_size"] = 0.02
    model["pixels"] = {
        "x": xs,
        "y": ys,
        "z": [0.0] * n,
        "nx": [0.0] * n,
        "ny": [0.0] * n,
        "nz": [1.0] * n,
        "id": list(range(n)),
        "module": [0] * n,
        "enabled": [1] * n,
        "qe_scale": [1.0] * n,
        "gain_scale": [1.0] * n,
        "nsb_rate": [0.0] * n,
        "time_offset": [0.0] * n,
    }
    model["trigger"]["groups"] = [
        {"pixels": list(range(n)), "required": [0] * n, "multiplicity": 2}
    ]
    if sigma is not None:
        model["variations"] = _qe_variations(sigma)
    return model


def _grid_stream(path, model, run_number=7, weight=2000.0):
    """One event, one telescope: uniform light, one photon row of `weight` at each pixel centre."""
    x = np.asarray(model["pixels"]["x"], np.float32)
    y = np.asarray(model["pixels"]["y"], np.float32)
    n = x.size
    columns = {
        "x": x,
        "y": y,
        "cx": np.zeros(n, np.float32),
        "cy": np.zeros(n, np.float32),
        "cz": np.ones(n, np.float32),
        "t": np.zeros(n, np.float32),
        "w": np.full(n, weight, np.float32),
        "wavelength": np.full(n, 400.0, np.float32),
    }
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        # A run record without run_number when run_number is None (a stream needs a run record).
        writer.write("run", {} if run_number is None else {"run_number": run_number})
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1, "frame": "camera"})
        writer.write_photons(1, "camera", 0, columns)
        writer.write("telescope_end", {"telescope_id": 1, "photons": float(n * weight)})
        writer.write("event_end", {})
        writer.write("run_end", {})


def _run_grid(tmp_path, model, *, run_number=7, options=()):
    """Run ``obdeect camera run`` on the grid model and its stream; returns (status, output)."""
    model_path = tmp_path / "grid.json"
    model_path.write_text(json.dumps(model), encoding="utf-8")
    stream = tmp_path / "grid.pst"
    output = tmp_path / "grid.npz"
    _grid_stream(stream, model, run_number=run_number)
    args = [str(model_path), str(stream), "--seed", "3", "--output", str(output)]
    return run(args + list(options)), output


def test_run_realizes_per_pixel_qe_spread(tmp_path, model):
    # Uniform light: each pixel gets 2000 photons at QE 0.3 (hex7 table at 400 nm), so the
    # binomial spread is sqrt(0.7 / 600) ~ 0.034. The QE variation adds sigma = 0.1 per pixel.
    grid = _grid_model(model, sigma=0.1)
    status, output = _run_grid(tmp_path, grid)
    assert status == 0
    with np.load(output) as data:
        assert bool(data["realized"]) is True
        assert int(data["run"]) == 7
        pe = data["pe_pixel"][0].astype(np.float64)
    assert pe.shape == (2000,)
    relative_sd = pe.std(ddof=1) / pe.mean()
    expected = math.hypot(0.1, math.sqrt(0.7 / 600.0))
    assert relative_sd == pytest.approx(expected, abs=0.01)


def test_run_nominal_has_no_qe_spread(tmp_path, model):
    grid = _grid_model(model, sigma=0.1)
    status, output = _run_grid(tmp_path, grid, options=["--nominal"])
    assert status == 0
    with np.load(output) as data:
        assert bool(data["realized"]) is False
        pe = data["pe_pixel"][0].astype(np.float64)
    relative_sd = pe.std(ddof=1) / pe.mean()
    assert relative_sd == pytest.approx(math.sqrt(0.7 / 600.0), abs=0.01)


def test_run_variations_need_a_run_number(tmp_path, model, capsys):
    grid = _grid_model(model, sigma=0.1)
    status, output = _run_grid(tmp_path, grid, run_number=None)
    assert status == 1
    assert "seed, run and telescope are required" in capsys.readouterr().err
    assert not output.exists()


_EVTH = {
    "primary_id": 14,
    "energy_gev": 2.5,
    "first_interaction_m": 9000.0,
    "core_x_m": np.array([3.0]),
    "core_y_m": np.array([-4.0]),
    "array_rotation_rad": 0.0,
}


def _write_array_stream(path, with_evth=False):
    """Two events with positions (x_m, y_m, z_m). The telescopes point at 20 deg zenith and 1.0 rad
    azimuth (run keys); the shower direction of the events (CORSIKA: 0.5 rad) differs on purpose.
    Event 1: telescope 1 triggers, telescope 2 sees light in a gap.
    Event 2: telescope 2 triggers. ``with_evth`` adds the shower values (EVTH) to the events.
    Returns the photon columns written per (event number, telescope id)."""
    zenith = {"zenith_rad": math.radians(20.0), "azimuth_rad": 0.5}
    if with_evth:
        zenith = {**zenith, **_EVTH}
    else:
        # A partial set of the MC truth keys is an error: without EVTH, the direction is kept
        # under the keys of a record that has no MC truth at all.
        zenith = {"shower_zenith": zenith["zenith_rad"], "shower_azimuth": zenith["azimuth_rad"]}
    run = {
        "run_number": 7,
        "telescope_pointing_zenith_rad": math.radians(20.0),
        "telescope_pointing_azimuth_rad": 1.0,
    }
    written = {}
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", run)
        writer.write("event", {"event_number": 1, **zenith})
        writer.write(
            "telescope", {"telescope_id": 1, "frame": "camera", "x_m": 0.0, "y_m": 0.0, "z_m": 0.0}
        )
        written[(1, 1)] = _columns(4, w=2000.0)
        writer.write_photons(1, "camera", 0, written[(1, 1)])
        writer.write("telescope_end", {"telescope_id": 1, "photons": 8000.0})
        writer.write(
            "telescope",
            {"telescope_id": 2, "frame": "camera", "x_m": 100.0, "y_m": 0.0, "z_m": 0.0},
        )
        written[(1, 2)] = _columns(1, x=5.0, w=100.0)
        writer.write_photons(2, "camera", 0, written[(1, 2)])
        writer.write("telescope_end", {"telescope_id": 2, "photons": 100.0})
        writer.write("event_end", {})
        writer.write("event", {"event_number": 2, **zenith})
        writer.write(
            "telescope",
            {"telescope_id": 2, "frame": "camera", "x_m": 100.0, "y_m": 0.0, "z_m": 0.0},
        )
        written[(2, 2)] = _columns(2, w=2000.0)
        writer.write_photons(2, "camera", 0, written[(2, 2)])
        writer.write("telescope_end", {"telescope_id": 2, "photons": 4000.0})
        writer.write("event_end", {})
        writer.write("run_end", {})
    return written


def _write_reuse_stream(path, event_2_reuses=3):
    """Shower 1 with three reuses (array index 0 to 2): telescope 1 sees light in reuse 0 and 2.
    Shower 2 has three reuses and no telescope event at all (no photons reach a telescope)."""
    evth = {
        **_EVTH,
        "zenith_rad": math.radians(20.0),
        "azimuth_rad": 0.5,
        "core_x_m": np.array([3.0, 4.0, 5.0]),
        "core_y_m": np.array([-4.0, -5.0, -6.0]),
    }
    run = {
        "run_number": 7,
        "telescope_pointing_zenith_rad": math.radians(20.0),
        "telescope_pointing_azimuth_rad": 1.0,
    }
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", run)
        writer.write("event", {"event_number": 1, **evth})
        for reuse in (0, 2):
            writer.write(
                "telescope",
                {
                    "telescope_id": 1,
                    "frame": "camera",
                    "array_index": reuse,
                    "x_m": 0.0,
                    "y_m": 0.0,
                    "z_m": 0.0,
                },
            )
            writer.write_photons(1, "camera", 0, _columns(4, w=2000.0))
            writer.write("telescope_end", {"telescope_id": 1, "photons": 8000.0})
        writer.write("event_end", {})
        writer.write(
            "event",
            {
                "event_number": 2,
                **evth,
                "core_x_m": evth["core_x_m"][:event_2_reuses],
                "core_y_m": evth["core_y_m"][:event_2_reuses],
            },
        )
        writer.write("event_end", {})
        writer.write("run_end", {})


def _mc_blocks(path):
    """(type, identifier) of the MC shower (2020) and MC event (2021) blocks of an EventIO file."""
    from eventio import EventIOFile

    with EventIOFile(str(path)) as f:
        return [(o.header.type, o.header.id) for o in f if o.header.type in (2020, 2021)]


def _qe_table(model, wavelength):
    """photons_atm_qe weight (numpy): the quantum efficiency of the model table (linear between
    the nodes, zero outside) times the angle-independent filter cover (the maximum over the
    incidence angle of the filter table, linear in wavelength; 1 without a filter)."""
    table = model["detection"]["quantum_efficiency"]
    x = np.asarray(table["x"], float)
    y = np.asarray(table["y"], float)
    inside = (wavelength >= x[0]) & (wavelength <= x[-1])
    qe = np.where(inside, np.interp(wavelength, x, y), 0.0)
    camera_filter = model["detection"].get("filter")
    if camera_filter is None:
        return qe
    v = np.asarray(camera_filter["v"], float)
    values = np.asarray(camera_filter["values"], float).reshape(len(camera_filter["u"]), v.size)
    return qe * np.interp(wavelength, v, values.max(axis=0))


def test_run_nsb_scale_and_zenith(tmp_path, model, capsys):
    lstn = copy.deepcopy(model)
    lstn["pixels"]["nsb_rate"] = [0.2] * 7
    lstn["electronics"]["nsb_autoscale_airmass"] = [0.84, 0.29]
    model_path = tmp_path / "lstn.json"
    model_path.write_text(json.dumps(lstn), encoding="utf-8")
    stream = tmp_path / "photons.pst"
    _write_stream(stream)
    output = tmp_path / "out.npz"
    base = [str(model_path), str(stream), "--seed", "3", "--nsb", "--output", str(output)]
    # Explicit scale, recorded in the npz.
    assert cli.run([*base, "--nsb-scale", "0.5"]) == 0
    with np.load(output) as data:
        assert np.all(data["nsb_scale"] == 0.5)
    # Zenith auto-scale of the model, 20 deg: 1.033.
    assert cli.run([*base, "--zenith-deg", "20"]) == 0
    with np.load(output) as data:
        assert np.allclose(data["nsb_scale"], 1.033, atol=5e-4)
    # The two options conflict; the auto-scale needs a zenith (this stream has no pointing).
    assert cli.run([*base, "--zenith-deg", "20", "--nsb-scale", "1"]) == 1
    assert "conflict" in capsys.readouterr().err
    assert cli.run(base) == 1
    assert "auto-scale" in capsys.readouterr().err


def test_run_zenith_from_stream_pointing(tmp_path, model, capsys):
    lstn = copy.deepcopy(model)
    lstn["electronics"]["nsb_autoscale_airmass"] = [0.84, 0.29]
    model_path = tmp_path / "lstn.json"
    model_path.write_text(json.dumps(lstn), encoding="utf-8")
    stream = tmp_path / "array.pst"
    _write_array_stream(stream)
    output = tmp_path / "out.npz"
    assert cli.run([str(model_path), str(stream), "--seed", "3", "--output", str(output)]) == 0
    with np.load(output) as data:
        assert np.allclose(data["nsb_scale"], 1.033, atol=5e-4)


def test_run_readout_all(tmp_path, model_file):
    stream = tmp_path / "photons.pst"
    output = tmp_path / "out.npz"
    _write_stream(stream)
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "2",
            "--readout-all",
            "--output",
            str(output),
        ])
        == 0
    )
    with np.load(output) as data:
        # Rows: (event 1, tel 1) triggered, (1, 2) and (2, 1) untriggered, (2, 2) triggered.
        assert data["readout_index"].tolist() == [0, 1, 2, 3]
        assert data["readout_forced"].tolist() == [False, True, True, False]
        # Trace start -20 ns from the time origin; the event grid is shifted by the clock phase
        # (|phase| <= 0.5 ns). readout_start is in the photon frame (time origin added).
        assert data["readout_start"][1] - data["time_origin"][1] == pytest.approx(-20.0, abs=0.5)
        assert data["pedestal"].tolist() == [False] * 4


def test_run_forced_readout_time_needs_a_mode(tmp_path, model_file, capsys):
    stream = tmp_path / "photons.pst"
    _write_stream(stream)
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "2",
            "--forced-readout-time",
            "5",
            "--output",
            str(tmp_path / "out.npz"),
        ])
        == 1
    )
    assert "needs --readout-all or --pedestal-events" in capsys.readouterr().err


def test_run_pedestal_events(tmp_path, model_file, capsys):
    stream = tmp_path / "photons.pst"
    output = tmp_path / "out.npz"
    _write_stream(stream)
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "4",
            "--telescope",
            "2",
            "--pedestal-events",
            "3",
            "--output",
            str(output),
        ])
        == 0
    )
    with np.load(output) as data:
        assert data["pedestal"].tolist() == [False, False, True, True, True]
        assert data["event"].tolist() == [1, 2, 0, 1, 2]
        assert data["telescope"].tolist() == [2, 2, 2, 2, 2]
        assert not data["triggered"][2:].any()
        assert data["readout_forced"][2:].all()
        # No photons and no NSB in this model: pedestal samples only.
        assert np.all(data["samples"][data["readout_index"][2:]] == 400)
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "4",
            "--pedestal-events",
            "2",
            "--output",
            str(output),
        ])
        == 1
    )
    assert "needs --telescope" in capsys.readouterr().err


def test_run_eventio_matches_npz(tmp_path, model, model_file, capsys):
    stream = tmp_path / "array.pst"
    _write_array_stream(stream)
    output = tmp_path / "out.npz"
    simtel = tmp_path / "out.simtel"
    assert cli.run([str(model_file), str(stream), "--seed", "5", "--output", str(output)]) == 0
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--output",
            str(output),
            "--eventio",
            str(simtel),
        ])
        == 1
    )  # the model has no optics section: a focal length is required
    assert "focal length" in capsys.readouterr().err
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--output",
            str(output),
            "--eventio",
            str(simtel),
            "--focal-length",
            "28",
        ])
        == 0
    )
    assert simtel.stat().st_size > 0

    data = eventio.read(simtel)
    assert data["skipped"] == {}
    assert data["unsupported"] == {}
    # Event numbers 100 * shower + array index: shower 1 (index 0) and shower 2 (index 0).
    assert [event["event_id"] for event in data["events"]] == [100, 200]
    with np.load(output) as npz:
        samples = npz["samples"]
        readout = npz["readout_index"]
    # Rows of the npz: (1, 1) and (2, 2) are read out, in that order.
    assert sorted(data["events"][0]["telescopes"]) == [1]
    assert sorted(data["events"][1]["telescopes"]) == [2]
    np.testing.assert_array_equal(
        data["events"][0]["telescopes"][1]["adc_samples"]["samples"], samples[readout[0]]
    )
    np.testing.assert_array_equal(
        data["events"][1]["telescopes"][2]["adc_samples"]["samples"], samples[readout[2]]
    )
    # Pixel positions of the model.
    for telescope in (1, 2):
        camera = data["telescopes"][telescope]["camera"]
        np.testing.assert_allclose(camera["pixel_x"], model["pixels"]["x"], atol=1e-6)
        np.testing.assert_allclose(camera["pixel_y"], model["pixels"]["y"], atol=1e-6)
        np.testing.assert_allclose(camera["pixel_size"], model["pixel_size"], atol=1e-7)


def _write_stereo_stream(path, telescope_pointing=(0.0, 0.0), *, split=False):
    """Telescopes pointing at zenith (run keys; no wavefront offset between telescopes 1 and 2 at
    x = 0 and 100 m; None: no pointing in the run record). The shower direction of the events
    (0.3 rad, 1.0 rad) is not the telescope pointing. Event 1: telescopes 1 and 2 both trigger.
    Event 2: only telescope 1 triggers."""
    run = {"run_number": 7}
    if telescope_pointing is not None:
        run["telescope_pointing_zenith_rad"], run["telescope_pointing_azimuth_rad"] = (
            telescope_pointing
        )
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", run)
        for event, w2 in ((1, 2000.0), (2, 100.0)):
            writer.write(
                "event", {"event_number": event, "zenith_rad": 0.3, "azimuth_rad": 1.0, **_EVTH}
            )
            writer.write(
                "telescope",
                {"telescope_id": 1, "frame": "camera", "x_m": 0.0, "y_m": 0.0, "z_m": 0.0},
            )
            if split:
                writer.write_photons(1, "camera", 0, _columns(1))
                writer.write_photons(1, "camera", 1, _columns(3))
            else:
                writer.write_photons(1, "camera", 0, _columns(4))
            writer.write("telescope_end", {"telescope_id": 1, "photons": 8000.0})
            writer.write(
                "telescope",
                {"telescope_id": 2, "frame": "camera", "x_m": 100.0, "y_m": 0.0, "z_m": 0.0},
            )
            # One photon of weight 100 in the gap between pixels (x = 5 m) does not trigger.
            n2, x2 = (4, 0.0) if w2 > 1000.0 else (1, 5.0)
            writer.write_photons(2, "camera", 0, _columns(n2, x=x2, w=w2))
            writer.write("telescope_end", {"telescope_id": 2, "photons": n2 * w2})
            writer.write("event_end", {})
        writer.write("run_end", {})


def _array_config(multiplicity=2, window=10.0, min_separation=0.0, **extra):
    """Array configuration (schema obdeect.camera.array_trigger) of two telescopes 100 m apart."""
    config = {
        "schema": "obdeect.camera.array_trigger",
        "schema_version": cli.ARRAY_SCHEMA_VERSION,
        "telescopes": [
            {"telescope": 1, "name": "LSTN-01", "x": 0.0, "y": 0.0, "z": 0.0, "delay": 0.0},
            {"telescope": 2, "name": "LSTN-02", "x": 100.0, "y": 0.0, "z": 0.0, "delay": 0.0},
        ],
        "groups": [
            {
                "telescopes": [1, 2],
                "multiplicity": multiplicity,
                "window": window,
                "hard_stereo": False,
                "min_separation": min_separation,
            }
        ],
        **extra,
    }
    return config


def _write_config(tmp_path, config, name="array.json"):
    path = tmp_path / name
    path.write_text(json.dumps(config), encoding="utf-8")
    return path


def _run_with_array(tmp_path, model_file, stream, config_path, *extra):
    output = tmp_path / "out.npz"
    code = cli.run([
        str(model_file),
        str(stream),
        "--seed",
        "5",
        "--output",
        str(output),
        "--array-config",
        str(config_path),
        *extra,
    ])
    return code, output


def test_run_array_decision_fields(tmp_path, model_file):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=2))
    code, output = _run_with_array(tmp_path, model_file, stream, config)
    assert code == 0
    with np.load(output) as npz:
        # Rows: event 1 telescope 1, event 1 telescope 2, event 2 telescope 1, event 2 telescope 2.
        np.testing.assert_array_equal(npz["array_accepted"], [True, True, False, False])
        np.testing.assert_array_equal(npz["array_in_coincidence"], [True, True, False, False])
        np.testing.assert_array_equal(npz["array_readout"], [True, True, False, False])
        central = npz["array_central_time"]
        assert np.isfinite(central[:3]).all()
        assert np.isnan(central[3])
        # Central times relative to the earliest triggered telescope of each array event.
        assert min(central[:2]) == pytest.approx(0.0)
        assert central[2] == pytest.approx(0.0)
        # Event 2 telescope 1 triggered but is not read out: its samples are dropped.
        np.testing.assert_array_equal(npz["readout_index"], [0, 1, -1, -1])
        assert npz["samples"].shape[0] == 2
        assert np.isnan(npz["readout_start"][2])


@pytest.mark.parametrize("workers", [2, 4])
def test_run_workers_and_chunking_preserve_array_output(tmp_path, model_file, workers):
    serial = tmp_path / "serial.pst"
    split = tmp_path / "split.pst"
    _write_stereo_stream(serial)
    _write_stereo_stream(split, split=True)
    config = _write_config(tmp_path, _array_config())
    simtel = tmp_path / "out.simtel"
    extra = ("--eventio", str(simtel), "--focal-length", "28")
    code, output = _run_with_array(tmp_path, model_file, serial, config, *extra)
    assert code == 0
    with np.load(output) as data:
        expected = dict(data)
    expected_eventio = simtel.read_bytes()
    code, output = _run_with_array(
        tmp_path, model_file, split, config, *extra, "--workers", str(workers)
    )
    assert code == 0
    with np.load(output) as data:
        assert data.files == list(expected)
        for key, value in expected.items():
            np.testing.assert_array_equal(data[key], value, err_msg=key)
    assert simtel.read_bytes() == expected_eventio


def test_run_workers_keep_stream_order_when_a_later_telescope_finishes_first(
    tmp_path, model_file, monkeypatch
):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    config = _write_config(tmp_path, _array_config())
    second_finished = Event()
    original = simulate.simulate_telescope

    def simulate_out_of_order(camera, photons, **options):
        if options["event"] == 1 and options["telescope"] == 1:
            assert second_finished.wait(timeout=10)
        result = original(camera, photons, **options)
        if options["event"] == 1 and options["telescope"] == 2:
            second_finished.set()
        return result

    monkeypatch.setattr(simulate, "simulate_telescope", simulate_out_of_order)
    code, output = _run_with_array(tmp_path, model_file, stream, config, "--workers", "2")
    assert code == 0
    with np.load(output) as data:
        np.testing.assert_array_equal(data["event"], [1, 1, 2, 2])
        np.testing.assert_array_equal(data["telescope"], [1, 2, 1, 2])
        np.testing.assert_array_equal(data["array_readout"], [True, True, False, False])


def test_run_rejects_nonpositive_worker_count(tmp_path, model_file, capsys):
    assert (
        cli.run([
            str(model_file),
            str(tmp_path / "unused.pst"),
            "--seed",
            "5",
            "--workers",
            "0",
            "--output",
            str(tmp_path / "out.npz"),
        ])
        == 1
    )
    assert "--workers must be at least 1" in capsys.readouterr().err


def test_run_array_readout_follows_group_multiplicity(tmp_path, model_file):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=1))
    code, output = _run_with_array(tmp_path, model_file, stream, config)
    assert code == 0
    with np.load(output) as npz:
        # A single triggered telescope satisfies the group: event 2 is accepted through telescope 1
        # (accepted is per array event), and telescope 1 of event 2 is read out. Telescope 2 of
        # event 2 did not trigger.
        np.testing.assert_array_equal(npz["array_accepted"], [True, True, True, True])
        np.testing.assert_array_equal(npz["array_readout"], [True, True, True, False])
        np.testing.assert_array_equal(npz["readout_index"], [0, 1, 2, -1])


def test_run_array_minimum_separation(tmp_path, model_file):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    # The members are 100 m apart: a 200 m minimum separation leaves no separated member.
    config = _write_config(tmp_path, _array_config(min_separation=200.0))
    code, output = _run_with_array(tmp_path, model_file, stream, config)
    assert code == 0
    with np.load(output) as npz:
        assert not npz["array_accepted"].any()
        assert not npz["array_readout"].any()
    # A 50 m minimum separation is met by the 100 m pair.
    config = _write_config(tmp_path, _array_config(min_separation=50.0), "sep.json")
    code, output = _run_with_array(tmp_path, model_file, stream, config)
    assert code == 0
    with np.load(output) as npz:
        np.testing.assert_array_equal(npz["array_accepted"], [True, True, False, False])


def test_run_without_array_config_has_no_decision_fields(tmp_path, model_file):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    output = tmp_path / "out.npz"
    assert cli.run([str(model_file), str(stream), "--seed", "5", "--output", str(output)]) == 0
    with np.load(output) as npz:
        assert "array_accepted" not in npz.files


def test_run_eventio_reads_out_the_array_decision_only(tmp_path, model_file):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=2))
    simtel = tmp_path / "out.simtel"
    code, _ = _run_with_array(
        tmp_path, model_file, stream, config, "--eventio", str(simtel), "--focal-length", "28"
    )
    assert code == 0
    data = eventio.read(simtel)
    assert sorted(data["events"][0]["telescopes"]) == [1, 2]
    assert len(data["events"][1]["telescopes"]) == 0


def test_run_eventio_time_frames(tmp_path, model_file):
    """EventIO time frames: readout_time is the photon-frame readout start (t0 + the trace-grid
    readout start); the local trigger is relative_trigger_time after that readout start, so
    readout_time - t0 + relative_trigger_time is the npz trigger time (ADC frame from t0; with
    trace_start 0 this is start_readout x sample interval plus relative_trigger_time); the central
    event times are relative to the earliest triggered telescope."""
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=2))
    simtel = tmp_path / "out.simtel"
    code, output = _run_with_array(
        tmp_path, model_file, stream, config, "--eventio", str(simtel), "--focal-length", "28"
    )
    assert code == 0
    event = eventio.read(simtel)["events"][0]
    central = event["central"]
    trigger_times = dict(zip(central["triggered_telescopes"], central["trigger_times"]))
    assert min(trigger_times.values()) == pytest.approx(0.0, abs=1e-6)
    with np.load(output) as npz:
        rows = {(int(e), int(t)): i for i, (e, t) in enumerate(zip(npz["event"], npz["telescope"]))}
        for telescope in event["telescopes"]:
            header = event["telescopes"][telescope]["header"]
            row = rows[(1, telescope)]
            local = (
                header["readout_time"] - npz["time_origin"][row] + header["relative_trigger_time"]
            )
            assert local == pytest.approx(npz["trigger_time"][row], abs=1e-3)
            assert header["readout_time"] == pytest.approx(npz["readout_start"][row], abs=1e-3)
            assert trigger_times[telescope] == pytest.approx(
                npz["array_central_time"][row], abs=1e-3
            )


def test_run_array_config_is_validated(tmp_path, model_file, capsys):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    cases = {
        "schema": _array_config() | {"schema": "other"},
        "version": _array_config() | {"schema_version": "1.0.0"},
        "unknown": _array_config(surprise=1),
        "pointing": _array_config(pointing_zenith=0.1),
    }
    for name, config in cases.items():
        path = _write_config(tmp_path, config, f"{name}.json")
        code, _ = _run_with_array(tmp_path, model_file, stream, path)
        assert code == 1, name
    err = capsys.readouterr().err
    assert "schema must be 'obdeect.camera.array_trigger'" in err
    assert "unsupported schema_version '1.0.0'" in err
    assert "unknown keys ['surprise']" in err
    assert "must be given together" in err


def test_run_array_config_must_list_stream_telescopes(tmp_path, model_file, capsys):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    config = _array_config()
    config["telescopes"] = config["telescopes"][:1]
    path = _write_config(tmp_path, config)
    code, _ = _run_with_array(tmp_path, model_file, stream, path)
    assert code == 1
    assert "lacks telescopes [2]" in capsys.readouterr().err


def test_run_array_config_conflicts_with_readout_all(tmp_path, model_file, capsys):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    path = _write_config(tmp_path, _array_config())
    code, _ = _run_with_array(tmp_path, model_file, stream, path, "--readout-all")
    assert code == 1
    assert "conflicts with --readout-all" in capsys.readouterr().err


def test_load_array_config_accepts_pointing_and_delays(tmp_path):
    config = _array_config(pointing_zenith=0.3, pointing_azimuth=1.0, wavefront_speed=0.3)
    config["telescopes"][1]["delay"] = -12.5
    path = _write_config(tmp_path, config)
    loaded = cli.load_array_config(path)
    assert loaded.pointing == (0.3, 1.0)
    assert loaded.delays == {1: 0.0, 2: -12.5}
    assert loaded.decide["wavefront_speed"] == 0.3
    assert loaded.decide["groups"][0]["min_separation"] == 0.0
    assert "delay" not in loaded.decide["telescopes"][0]


def test_run_eventio_focal_length_from_the_model_optics(tmp_path, model, capsys):
    stream = tmp_path / "stereo.pst"
    _write_stereo_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=2))
    optics = {**model, "optics": {"focal_length": 28.0, "effective_focal_length": 29.237}}
    model_path = tmp_path / "camera-optics.json"
    model_path.write_text(json.dumps(optics), encoding="utf-8")
    simtel = tmp_path / "optics.simtel"
    code, _ = _run_with_array(tmp_path, model_path, stream, config, "--eventio", str(simtel))
    assert code == 0
    for telescope in eventio.read(simtel)["telescopes"].values():
        assert telescope["camera"]["focal_length"] == pytest.approx(28.0)
        assert telescope["camera"]["effective_focal_length"] == pytest.approx(29.237, abs=1e-6)
    code, _ = _run_with_array(
        tmp_path, model_path, stream, config, "--eventio", str(simtel), "--focal-length", "28"
    )
    assert code == 0
    code, _ = _run_with_array(
        tmp_path, model_path, stream, config, "--eventio", str(simtel), "--focal-length", "27"
    )
    assert code == 1
    assert "disagrees" in capsys.readouterr().err


def test_run_array_decision_needs_telescope_pointing(tmp_path, model_file, capsys):
    """The shower direction (event records) is not the telescope pointing: without a pointing in
    the run record, the command line or the array configuration, the array decision fails."""
    stream = tmp_path / "no-pointing.pst"
    _write_stereo_stream(stream, telescope_pointing=None)
    config = _write_config(tmp_path, _array_config(multiplicity=2))
    code, _ = _run_with_array(tmp_path, model_file, stream, config)
    assert code == 1
    error = capsys.readouterr().err
    assert "needs the telescope pointing" in error
    assert "shower direction" in error
    code, _ = _run_with_array(
        tmp_path, model_file, stream, config, "--eventio", str(tmp_path / "x")
    )
    assert code == 1


def test_run_pointing_from_command_line_equals_run_keys(tmp_path, model_file):
    """--pointing-zenith-deg/--pointing-azimuth-deg give the same array decision as the run keys."""
    keys = tmp_path / "keys.pst"
    _write_stereo_stream(keys, telescope_pointing=(math.radians(30.0), math.radians(90.0)))
    bare = tmp_path / "bare.pst"
    _write_stereo_stream(bare, telescope_pointing=None)
    config = _write_config(tmp_path, _array_config(multiplicity=2))
    code, from_keys = _run_with_array(tmp_path, model_file, keys, config)
    assert code == 0
    code, from_flags = _run_with_array(
        tmp_path,
        model_file,
        bare,
        config,
        "--pointing-zenith-deg",
        "30",
        "--pointing-azimuth-deg",
        "90",
    )
    assert code == 0
    with np.load(from_keys) as a, np.load(from_flags) as b:
        np.testing.assert_array_equal(a["array_central_time"], b["array_central_time"])
        np.testing.assert_array_equal(a["array_accepted"], b["array_accepted"])


def test_run_pointing_azimuth_is_north_through_east(tmp_path, model_file):
    """Telescope 2 is 100 m north of telescope 1 (x). With a pointing at 30 deg zenith the wavefront
    term (s . r) / c is 100 sin(30 deg) cos(azimuth) / c: 166.8 ns at azimuth 0 (north), 0 at 90 deg
    (east)."""
    stream = tmp_path / "bare.pst"
    _write_stereo_stream(stream, telescope_pointing=None)
    config = _write_config(tmp_path, _array_config(multiplicity=1, window=1000.0))
    times = {}
    for azimuth in ("0", "90"):
        code, output = _run_with_array(
            tmp_path,
            model_file,
            stream,
            config,
            "--pointing-zenith-deg",
            "30",
            "--pointing-azimuth-deg",
            azimuth,
        )
        assert code == 0
        with np.load(output) as data:
            # Event 1, telescope 2 (row 1); both telescopes triggered.
            times[azimuth] = float(data["array_central_time"][1])
    expected = 100.0 * math.sin(math.radians(30.0)) / 0.299792458
    assert abs(abs(times["0"] - times["90"]) - expected) < 0.5
    assert abs(times["90"] - times["0"]) > 100.0


def test_run_pointing_sources_are_explicit(tmp_path, model_file, capsys):
    stream = tmp_path / "bare.pst"
    _write_stereo_stream(stream, telescope_pointing=None)
    output = tmp_path / "out.npz"
    base = [str(model_file), str(stream), "--seed", "5", "--output", str(output)]
    assert cli.run([*base, "--pointing-zenith-deg", "10"]) == 1
    assert "both --pointing-zenith-deg and --pointing-azimuth-deg" in capsys.readouterr().err
    assert cli.run([*base, "--pointing-zenith-deg", "91", "--pointing-azimuth-deg", "0"]) == 1
    assert "must be from 0 to 90" in capsys.readouterr().err
    config = _write_config(
        tmp_path,
        _array_config(pointing_zenith=0.1, pointing_azimuth=0.2),
    )
    code, _ = _run_with_array(
        tmp_path,
        model_file,
        stream,
        config,
        "--pointing-zenith-deg",
        "10",
        "--pointing-azimuth-deg",
        "0",
    )
    assert code == 1
    assert "not both" in capsys.readouterr().err


def test_run_pointing_keys_must_come_in_pairs():
    with pytest.raises(ValueError, match="telescope_pointing_azimuth_rad"):
        cli._run_pointing({"telescope_pointing_zenith_rad": 0.1})
    assert cli._run_pointing({}) is None
    assert cli._run_pointing({
        "telescope_pointing_zenith_rad": 0.1,
        "telescope_pointing_azimuth_rad": 0.2,
    }) == (0.1, 0.2)


def test_explicit_pointing_converts_degrees(tmp_path):
    """Command-line degrees become radians in the simtools convention used by the array decision;
    the array configuration gives radians and is used when the command line does not."""
    import types

    args = types.SimpleNamespace(pointing_zenith_deg=40.0, pointing_azimuth_deg=180.0)
    assert cli._explicit_pointing(args, None) == pytest.approx((
        math.radians(40.0),
        math.radians(180.0),
    ))
    none = types.SimpleNamespace(pointing_zenith_deg=None, pointing_azimuth_deg=None)
    assert cli._explicit_pointing(none, None) is None
    config = types.SimpleNamespace(pointing=(0.3, 1.0))
    assert cli._explicit_pointing(none, config) == (0.3, 1.0)


def _write_runs(path, run_numbers):
    """One run record per entry (None: no run_number), each with one event of telescope 1."""
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        for number in run_numbers:
            writer.write("run", {} if number is None else {"run_number": number})
            writer.write("event", {"event_number": 1})
            writer.write("telescope", {"telescope_id": 1, "frame": "camera"})
            writer.write_photons(1, "camera", 0, _columns(1))
            writer.write("telescope_end", {"telescope_id": 1, "photons": 2000.0})
            writer.write("event_end", {})
            writer.write("run_end", {})


@pytest.mark.parametrize("run_numbers", [(7, 7), (None, None), (7, None)])
def test_run_rejects_more_than_one_run_record(tmp_path, model_file, capsys, run_numbers):
    stream = tmp_path / "runs.pst"
    _write_runs(stream, run_numbers)
    output = tmp_path / "out.npz"
    base = [str(model_file), str(stream), "--seed", "1", "--output", str(output)]
    # Counted in the stream, not among the selected telescopes: telescope 2 has no block here.
    for extra in ([], ["--telescope", "2"]):
        assert cli.run([*base, *extra]) == 1
        assert "more than one run" in capsys.readouterr().err
    assert not output.exists()


def test_run_pedestal_events_use_run_zenith_and_run_number(tmp_path, model, capsys):
    lstn = copy.deepcopy(model)
    lstn["electronics"]["nsb_autoscale_airmass"] = [0.84, 0.29]
    model_path = tmp_path / "lstn.json"
    model_path.write_text(json.dumps(lstn), encoding="utf-8")
    stream = tmp_path / "array.pst"
    _write_array_stream(stream)
    output = tmp_path / "out.npz"
    # Telescope 5 has no block in the stream: only its pedestal events are simulated. The zenith
    # (20 deg) and the run number come from the stream's run record.
    base = [str(model_path), str(stream), "--seed", "3", "--nsb", "--output", str(output)]
    pedestals = ["--telescope", "5", "--pedestal-events", "2"]
    assert cli.run([*base, *pedestals]) == 0
    with np.load(output) as data:
        assert data["run"] == 7
        assert data["pedestal"].tolist() == [True, True]
        assert data["telescope"].tolist() == [5, 5]
        assert np.allclose(data["nsb_scale"], 1.033, atol=5e-4)
    # The command line gives the same zenith and NSB scale.
    explicit = ["--pointing-zenith-deg", "20", "--pointing-azimuth-deg", "1"]
    assert (
        cli.run([
            str(model_path),
            str(stream),
            "--seed",
            "3",
            "--nsb",
            *explicit,
            *pedestals,
            "--output",
            str(output),
        ])
        == 0
    )
    with np.load(output) as data:
        assert np.allclose(data["nsb_scale"], 1.033, atol=5e-4)
    # Without any pointing the auto-scale still fails, as it does for stream telescopes.
    stream_free = tmp_path / "photons.pst"
    _write_stream(stream_free)
    assert (
        cli.run([
            str(model_path),
            str(stream_free),
            "--seed",
            "3",
            *pedestals,
            "--output",
            str(output),
        ])
        == 1
    )
    assert "auto-scale" in capsys.readouterr().err


def _status(**factors):
    """Efficiency status metadata. A factor is its state, or (state, wavelength_nm, bound)."""
    metadata = {"factors": ",".join(factors)}
    for name, entry in factors.items():
        if isinstance(entry, str):
            metadata[f"{name}.state"] = entry
        else:
            state, nodes, values = entry
            metadata[f"{name}.state"] = state
            metadata[f"{name}.wavelength_nm"] = nodes
            metadata[f"{name}.value"] = values
    return metadata


ATMOSPHERE = ("atmosphere", "applied")
QE_BOUND = ("envelope", [300.0, 600.0], [0.6, 0.6])  # QE at 400 nm is 0.3: the factor is 1 / 2


def _write_efficiency_stream(path, run_status=None, telescope_status=None, weights=None):
    """One event with telescopes 1 and 2: 50 photon rows at 400 nm on pixel 0 with the weights
    (default 2000 each). ``run_status`` is written before the event; ``telescope_status`` maps a
    telescope id to the status written after its telescope record."""
    telescope_status = telescope_status or {}
    columns = _columns(50, w=2000.0)
    if weights is not None:
        columns["w"] = np.asarray(weights, dtype=np.float32)
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", {"run_number": 7})
        if run_status is not None:
            writer.write("efficiency_status", run_status)
        writer.write("event", {"event_number": 1})
        for telescope in (1, 2):
            writer.write("telescope", {"telescope_id": telescope, "frame": "camera"})
            if telescope in telescope_status:
                writer.write("efficiency_status", telescope_status[telescope])
            writer.write_photons(telescope, "camera", 0, columns)
            writer.write(
                "telescope_end", {"telescope_id": telescope, "photons": float(columns["w"].sum())}
            )
        writer.write("event_end", {})
        writer.write("run_end", {})


def _photoelectrons(tmp_path, model_file, stream, capsys=None):
    """Primary photoelectrons per telescope of ``obdeect camera run`` (seed 5), or None on error."""
    output = tmp_path / "out.npz"
    if output.exists():
        output.unlink()
    code = cli.run([str(model_file), str(stream), "--seed", "5", "--output", str(output)])
    if code != 0:
        return None
    with np.load(output) as data:
        return {int(t): int(n) for t, n in zip(data["telescope"], data["photoelectrons_primary"])}


def test_run_efficiency_pending_and_absent_are_applied_in_full(tmp_path, model_file):
    stream = tmp_path / "plain.pst"
    _write_efficiency_stream(stream)
    full = _photoelectrons(tmp_path, model_file, stream)
    # Trials per telescope: 50 rows x 2000 photons, QE 0.3 at 400 nm: the mean is 30000.
    for count in full.values():
        assert abs(count - 30000) < 5 * math.sqrt(100000 * 0.3 * 0.7)
    # Pending factors and upstream factors that are applied leave the camera unchanged; the
    # random draws are keyed on the photons, so the counts are identical.
    pending = tmp_path / "pending.pst"
    _write_efficiency_stream(
        pending,
        run_status=_status(atmosphere=ATMOSPHERE[1], qe="pending", camera_filter="pending"),
        telescope_status={1: _status(mirror_reflectivity="applied", atmosphere="applied")},
    )
    assert _photoelectrons(tmp_path, model_file, pending) == full


def test_run_efficiency_envelope_gives_the_expected_mean(tmp_path, model_file):
    # The photons are thinned upstream with the bound (0.6 at 400 nm): each unit photon survived
    # with probability 0.6, so the row weights are Binomial(2000, 0.6). The camera applies
    # QE / bound = 0.3 / 0.6 = 0.5, so the primary photoelectrons of a telescope are
    # Binomial(W, 0.5), W the sum of the weights, and their mean equals the unthinned mean
    # (QE 0.3, 30000 per telescope).
    weights = np.random.default_rng(11).binomial(2000, 0.6, size=50)
    total = float(weights.sum())
    enveloped = tmp_path / "envelope.pst"
    _write_efficiency_stream(
        enveloped,
        run_status=_status(atmosphere=ATMOSPHERE[1], qe=QE_BOUND),
        weights=weights,
    )
    counts = _photoelectrons(tmp_path, model_file, enveloped)
    sigma = math.sqrt(total * 0.5 * 0.5)
    for telescope, count in counts.items():
        assert abs(count - total * 0.5) < 5 * sigma, (telescope, count)
        assert abs(count - 30000) < 5 * sigma + 5 * math.sqrt(100000 * 0.3 * 0.7)


def test_run_efficiency_telescope_status_overrides_run_status(tmp_path, model_file):
    # Run: QE envelope 0.6 (applied probability 0.5 at 400 nm, 50000 per telescope of unthinned
    # photons). Telescope 1 has its own envelope 1.2 (probability 0.25); telescope 2 keeps the run.
    stream = tmp_path / "override.pst"
    wide = ("envelope", [300.0, 600.0], [1.2, 1.2])
    _write_efficiency_stream(
        stream,
        run_status=_status(atmosphere=ATMOSPHERE[1], qe=QE_BOUND),
        telescope_status={1: _status(qe=wide)},
    )
    counts = _photoelectrons(tmp_path, model_file, stream)
    assert abs(counts[1] - 100000 * 0.25) < 5 * math.sqrt(100000 * 0.25 * 0.75)
    assert abs(counts[2] - 100000 * 0.5) < 5 * math.sqrt(100000 * 0.25)
    # A telescope status of pending overrides the run envelope: the full QE (30000) again.
    plain = tmp_path / "plain.pst"
    _write_efficiency_stream(plain)
    full = _photoelectrons(tmp_path, model_file, plain)
    pending = tmp_path / "pending.pst"
    _write_efficiency_stream(
        pending,
        run_status=_status(atmosphere=ATMOSPHERE[1], qe=QE_BOUND),
        telescope_status={1: _status(qe="pending")},
    )
    counts = _photoelectrons(tmp_path, model_file, pending)
    assert counts[1] == full[1]
    assert abs(counts[2] - 100000 * 0.5) < 5 * math.sqrt(100000 * 0.25)


def test_run_efficiency_applied_camera_factor_is_rejected(tmp_path, model_file, capsys):
    for factor in ("qe", "camera_filter"):
        stream = tmp_path / f"{factor}.pst"
        _write_efficiency_stream(
            stream, run_status=_status(atmosphere=ATMOSPHERE[1], **{factor: "applied"})
        )
        assert _photoelectrons(tmp_path, model_file, stream) is None
        assert f"{factor} is applied" in capsys.readouterr().err
    # Applied at telescope level is rejected as well, and the run status does not hide it.
    stream = tmp_path / "telescope.pst"
    _write_efficiency_stream(
        stream,
        run_status=_status(atmosphere=ATMOSPHERE[1], qe=QE_BOUND),
        telescope_status={2: _status(qe="applied")},
    )
    assert _photoelectrons(tmp_path, model_file, stream) is None
    assert "telescope 2" in capsys.readouterr().err


@pytest.mark.parametrize(
    ("status", "message"),
    [
        (_status(atmosphere="applied", qe=("envelope", [300.0, 600.0], [0.2, 0.2])), "exceeds 1"),
        (_status(atmosphere="applied", qe=("envelope", [500.0, 600.0], [0.6, 0.6])), "outside"),
        (_status(atmosphere="applied", qe=("envelope", [300.0, 600.0], [0.6, -0.6])), "positive"),
        (_status(atmosphere="applied", qe=("envelope", [600.0, 300.0], [0.6, 0.6])), "increasing"),
        (_status(atmosphere="applied", qe="envelope"), "wavelength_nm"),
        (_status(qe=QE_BOUND), "atmosphere"),
        (_status(atmosphere="pending", qe=QE_BOUND), "atmosphere is pending"),
        (_status(atmosphere="applied", mirror_reflectivity="pending"), "applied upstream"),
        (_status(atmosphere="applied", camera_window="pending"), "applied upstream"),
        (
            _status(atmosphere="applied", camera_transmission=QE_BOUND),
            "camera_transmission has an envelope",
        ),
        (_status(atmosphere="applied", camera_filter=QE_BOUND), "no filter"),
        (_status(atmosphere="applied", atmosphere_extra="applied"), "unknown efficiency factor"),
        (_status(atmosphere="applied", wavelength=QE_BOUND), "applied upstream"),
    ],
)
def test_run_efficiency_rejects_unsupported_status(tmp_path, model_file, capsys, status, message):
    stream = tmp_path / "bad.pst"
    _write_efficiency_stream(stream, run_status=status)
    assert _photoelectrons(tmp_path, model_file, stream) is None
    assert message in capsys.readouterr().err


def test_run_efficiency_upstream_applied_factors_are_accepted(tmp_path, model_file):
    plain = tmp_path / "plain.pst"
    _write_efficiency_stream(plain)
    full = _photoelectrons(tmp_path, model_file, plain)
    stream = tmp_path / "upstream.pst"
    _write_efficiency_stream(
        stream,
        run_status=_status(
            atmosphere="applied",
            camera_window="applied",
            mirror_reflectivity="applied",
            telescope_transmission="applied",
            wavelength="applied",
            scattering="applied",
            camera_transmission="applied",
        ),
    )
    assert _photoelectrons(tmp_path, model_file, stream) == full


@pytest.fixture
def transmission_model_file(tmp_path, model):
    """The model with a constant camera transmission of 0.5 (the factor the camera may apply)."""
    path = tmp_path / "camera_transmission.json"
    model = copy.deepcopy(model)
    model["detection"]["camera_transmission"] = 0.5
    path.write_text(json.dumps(model), encoding="utf-8")
    return path


def test_camera_transmission_applied_upstream_is_not_applied_again(
    tmp_path, transmission_model_file, model_file
):
    # Ray tracing applied the factor (applied): the camera uses 1, so the counts equal those of a
    # model without the factor, and the factor is not applied a second time.
    plain = tmp_path / "plain.pst"
    _write_efficiency_stream(plain)
    full = _photoelectrons(tmp_path, model_file, plain)
    applied = tmp_path / "applied.pst"
    _write_efficiency_stream(
        applied,
        run_status=_status(atmosphere=ATMOSPHERE[1], camera_transmission="applied"),
        telescope_status={2: _status(camera_transmission="applied")},
    )
    assert _photoelectrons(tmp_path, transmission_model_file, applied) == full


def test_camera_transmission_pending_or_absent_is_applied_once(tmp_path, transmission_model_file):
    # Direct injection: the factor 0.5 is applied by the camera once. Mean 30000 * 0.5 = 15000.
    absent = tmp_path / "absent.pst"
    _write_efficiency_stream(absent, run_status=_status(atmosphere=ATMOSPHERE[1]))
    counts = _photoelectrons(tmp_path, transmission_model_file, absent)
    pending = tmp_path / "pending.pst"
    _write_efficiency_stream(
        pending,
        run_status=_status(atmosphere=ATMOSPHERE[1], camera_transmission="pending"),
        telescope_status={1: _status(camera_transmission="pending")},
    )
    # Same keyed draws and the same probability: pending and absent give identical counts.
    assert _photoelectrons(tmp_path, transmission_model_file, pending) == counts
    for count in counts.values():
        assert abs(count - 15000) < 5 * math.sqrt(100000 * 0.15 * 0.85)


def test_run_skipped_telescope_reaches_npz_and_array_decision(tmp_path, model, capsys):
    # Telescope events with fewer than 5 primary photoelectrons are skipped: telescope 2 of event 1
    # (one photon in the gap) and nothing else. Telescope 1 (bright) and telescope 2 of event 2
    # (bright) are kept. Multiplicity 1: each kept telescope is a satisfied group.
    model["trigger"]["min_photoelectrons"] = 5
    model_path = tmp_path / "skip.json"
    model_path.write_text(json.dumps(model), encoding="utf-8")
    stream = tmp_path / "stereo.pst"
    _write_array_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=1))
    code, output = _run_with_array(tmp_path, model_path, stream, config)
    assert code == 0
    with np.load(output) as npz:
        # Rows: event 1 telescope 1, event 1 telescope 2, event 2 telescope 2.
        np.testing.assert_array_equal(npz["skipped"], [False, True, False])
        np.testing.assert_array_equal(npz["triggered"], [True, False, True])
        np.testing.assert_array_equal(npz["array_readout"], [True, False, True])
        np.testing.assert_array_equal(npz["readout_forced"], [False, False, False])
        np.testing.assert_array_equal(npz["readout_index"], [0, -1, 1])
        assert np.isnan(npz["array_central_time"][1])
        assert npz["photoelectrons_primary"][1] < 5
    assert "1 skipped" in capsys.readouterr().out


@pytest.mark.parametrize("with_filter", [False, True])
def test_run_eventio_writes_mc_truth_from_event_records(
    tmp_path, model, camera_filter, with_filter
):
    """Events with shower values get MC truth: a data event whose photo-electron sums are the
    primary photo-electrons of the npz, per telescope (no night-sky background). With a 2-D camera
    filter, photons_atm_qe applies its cover."""
    if with_filter:
        model = copy.deepcopy(model)
        model["detection"]["filter"] = camera_filter
    model_file = tmp_path / "camera.json"
    model_file.write_text(json.dumps(model), encoding="utf-8")
    stream = tmp_path / "array.pst"
    written = _write_array_stream(stream, with_evth=True)
    output = tmp_path / "out.npz"
    simtel = tmp_path / "out.simtel"
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--output",
            str(output),
            "--eventio",
            str(simtel),
            "--focal-length",
            "28",
        ])
        == 0
    )
    data = eventio.read(simtel)
    with np.load(output) as npz:
        primary = dict(zip(zip(npz["event"], npz["telescope"]), npz["photoelectrons_primary"]))
    # Stream event numbers 1 and 2 are the array events 100 and 200 (100 * shower + index).
    for event_id, event in zip((1, 2), data["events"], strict=True):
        mc = event["mc"]
        assert mc is not None
        for index, telescope in enumerate((1, 2)):
            # a telescope without a read-out event has no primary photo-electrons
            expected = primary.get((event_id, telescope), 0)
            assert mc["pe_sum"]["num_pe"][index] == expected
            # sum(w * QE(wavelength)) over the photons the stream gives the telescope
            columns = written.get((event_id, telescope))
            expected_qe = 0.0
            if columns is not None:
                qe = _qe_table(model, columns["wavelength"].astype(float))
                expected_qe = np.sum(columns["w"].astype(float) * qe)
            assert mc["pe_sum"]["photons_atm_qe"][index] == pytest.approx(
                float(expected_qe), rel=1e-6, abs=1e-6
            )
    pytest.importorskip("eventio")
    from eventio import SimTelFile

    with SimTelFile(str(simtel)) as sf:
        events = list(sf)
    assert [event["type"] for event in events] == ["data", "data"]


def _write_reused_shower_stream(path):
    """Shower 1 with two array events: the first (reuse 0) triggers telescope 1, the reuse (array
    index 1, same shower) triggers telescope 2."""
    zenith = {"zenith_rad": math.radians(20.0), "azimuth_rad": 0.5, **_EVTH}
    # One shower core per array index of the event (reuse 0 and 1).
    reused = {
        **zenith,
        "core_x_m": np.array([3.0, 5.0]),
        "core_y_m": np.array([-4.0, 6.0]),
    }
    run = {
        "run_number": 7,
        "telescope_pointing_zenith_rad": math.radians(20.0),
        "telescope_pointing_azimuth_rad": 1.0,
    }
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", run)
        writer.write("event", {"event_number": 1, **reused})
        writer.write(
            "telescope", {"telescope_id": 1, "frame": "camera", "x_m": 0.0, "y_m": 0.0, "z_m": 0.0}
        )
        writer.write_photons(1, "camera", 0, _columns(4, w=2000.0))
        writer.write("telescope_end", {"telescope_id": 1, "photons": 8000.0})
        writer.write("event_end", {})
        writer.write("event", {"event_number": 1, **reused})
        writer.write(
            "telescope",
            {
                "telescope_id": 2,
                "frame": "camera",
                "x_m": 100.0,
                "y_m": 0.0,
                "z_m": 0.0,
                "array_index": 1,
            },
        )
        writer.write_photons(2, "camera", 0, _columns(4, w=2000.0))
        writer.write("telescope_end", {"telescope_id": 2, "photons": 8000.0})
        writer.write("event_end", {})
        writer.write("run_end", {})


def test_mc_truth_core_is_the_core_of_the_reuse():
    """The shower core of an array event is the core at its reuse index; a missing index is an
    error (one core per array index in the stream)."""
    record = {key: 0.0 for key in cli._EVENT_KEYS}
    record.update(
        primary_id=14,
        energy_gev=2.5,
        zenith_rad=0.3,
        azimuth_rad=0.5,
        array_rotation_rad=0.0,
        first_interaction_m=9000.0,
        core_x_m=np.array([3.0, 5.0]),
        core_y_m=np.array([-4.0, 6.0]),
    )
    events = {1: record}
    reuse_1 = SimpleNamespace(
        telescope=1, photoelectrons_primary=0, weight_in=0.0, weight_qe=0.0, reuse=1
    )
    truth = cli._mc_truth(1, [reuse_1], events)
    # hessio core: -TELOFF in m (the stream holds TELOFF / 100 m).
    assert truth["shower"]["core_x_m"] == pytest.approx(-5.0)
    assert truth["shower"]["core_y_m"] == pytest.approx(-6.0)
    reuse_2 = SimpleNamespace(
        telescope=1, photoelectrons_primary=0, weight_in=0.0, weight_qe=0.0, reuse=2
    )
    with pytest.raises(ValueError, match="array index 2 has no core_x_m"):
        cli._mc_truth(1, [reuse_2], events)


def test_sim_telarray_event_number_is_100_shower_plus_index():
    """Array event numbers as sim_telarray writes them: 100 * shower + array index."""
    assert cli._sim_telarray_event_number(3, 2) == 302
    assert cli._sim_telarray_event_number(1, 0) == 100
    assert cli._sim_telarray_event_number(0, 99) == 99
    assert cli._sim_telarray_event_number(21474836, 47) == 2**31 - 1
    with pytest.raises(ValueError, match="not below 100"):
        cli._sim_telarray_event_number(3, 100)
    with pytest.raises(ValueError, match="exceeds 2"):
        cli._sim_telarray_event_number(21474836, 48)


def test_run_eventio_writes_each_reused_shower_array_event(tmp_path, model_file):
    """A reuse of a shower is its own array event with its own event number (as in sim_telarray),
    and the shower carries the MC truth of both array events."""
    stream = tmp_path / "reuse.pst"
    _write_reused_shower_stream(stream)
    simtel = tmp_path / "reuse.simtel"
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--eventio",
            str(simtel),
            "--focal-length",
            "28",
        ])
        == 0
    )
    data = eventio.read(simtel)
    # Shower 1 with array index 0 is event 100 and its reuse (index 1) is event 101.
    assert [event["event_id"] for event in data["events"]] == [100, 101]
    for event in data["events"]:
        assert event["mc"] is not None


def test_run_eventio_writes_mc_run_header_and_tev_energies(tmp_path, model_file):
    """The EventIO file has the MC run header (sim_telarray's shower count and energy range, TeV)
    and the MC shower energies in TeV."""
    pytest.importorskip("eventio")
    from eventio import SimTelFile

    stream = tmp_path / "array.pst"
    _write_array_stream(stream, with_evth=True)
    simtel = tmp_path / "out.simtel"
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--eventio",
            str(simtel),
            "--focal-length",
            "28",
        ])
        == 0
    )
    with SimTelFile(str(simtel), skip_non_triggered=False) as sf:
        run_header = sf.mc_run_headers[0]
        energies = [event["mc_shower"]["energy"] for event in sf]
    assert run_header["n_showers"] == 2
    assert run_header["n_use"] == 1  # one core position per event record
    assert run_header["E_range"] == pytest.approx([0.0025, 0.0025], rel=1e-6)
    assert energies == pytest.approx([0.0025, 0.0025], rel=1e-6)


def test_run_eventio_writes_metadata_as_history(tmp_path, model_file):
    """--metadata is written as sim_telarray history: global values (identifier -1) first, then
    the telescope values of each telescope id; null values are left out."""
    pytest.importorskip("eventio")
    from eventio import EventIOFile
    from eventio.simtel import HistoryMeta

    stream = tmp_path / "array.pst"
    _write_array_stream(stream, with_evth=True)
    metadata = tmp_path / "metadata.json"
    metadata.write_text(
        json.dumps({
            "global": {
                "array_config_name": "CTAO-North-Alpha",
                "nsb_integrated_flux": 1.5,
                "not_set": None,
            },
            "telescopes": {"1": {"optics_config_variant": "LSTN-01"}},
        }),
        encoding="utf-8",
    )
    simtel = tmp_path / "out.simtel"
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--eventio",
            str(simtel),
            "--focal-length",
            "28",
            "--metadata",
            str(metadata),
        ])
        == 0
    )
    with EventIOFile(str(simtel)) as f:
        history = [(o.header.id, o.parse()) for o in f if isinstance(o, HistoryMeta)]
    assert [ident for ident, _ in history] == [-1, 1]
    assert history[0][1] == {
        b"array_config_name": b"CTAO-North-Alpha",
        b"nsb_integrated_flux": b"1.5",
    }
    assert history[1][1] == {b"optics_config_variant": b"LSTN-01"}


def test_run_eventio_writes_an_mc_event_for_every_reuse(tmp_path, model_file):
    """As sim_telarray, every reuse of every shower has an MC event (event 100 x shower + array
    index) after the MC shower of its shower, also reuses and showers without telescope events;
    the readers of the file (simtools) take the core of each reuse from them."""
    pytest.importorskip("eventio")
    stream = tmp_path / "reuse.pst"
    _write_reuse_stream(stream)
    simtel = tmp_path / "out.simtel"
    args = [str(model_file), str(stream), "--seed", "5", "--focal-length", "28"]
    assert cli.run([*args, "--eventio", str(simtel)]) == 0
    blocks = _mc_blocks(simtel)
    assert [b for b in blocks if b[0] == 2020] == [(2020, 1), (2020, 2)]
    assert sorted(b[1] for b in blocks if b[0] == 2021) == [100, 101, 102, 200, 201, 202]
    # Each MC event follows the MC shower of its shower, before the next shower.
    shower_of = None
    for kind, identifier in blocks:
        if kind == 2020:
            shower_of = identifier
        else:
            assert identifier // 100 == shower_of
    from eventio import SimTelFile

    with SimTelFile(str(simtel), skip_non_triggered=False) as sim_file:
        run_header = sim_file.mc_run_headers[0]
    # The reuse factor of the header is the number of MC events of each shower.
    assert (run_header["n_showers"], run_header["n_use"]) == (2, 3)
    native = tmp_path / "native.simtel"
    done = subprocess.run(
        [_native_run(), *args, "--eventio", str(native)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    assert native.read_bytes() == simtel.read_bytes()


def test_run_eventio_rejects_showers_with_different_numbers_of_reuses(tmp_path, model_file):
    """The MC run header has one reuse factor n_use: showers with different numbers of core
    positions cannot be written consistently (Python and native)."""
    stream = tmp_path / "reuse.pst"
    _write_reuse_stream(stream, event_2_reuses=2)
    args = [str(model_file), str(stream), "--seed", "5", "--focal-length", "28"]
    message = "different numbers of core positions"
    assert cli.run([*args, "--eventio", str(tmp_path / "python.simtel")]) == 1
    done = subprocess.run(
        [_native_run(), *args, "--eventio", str(tmp_path / "native.simtel")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode != 0
    assert message in done.stderr


def _array_config_stream(tmp_path, model_file, multiplicity):
    stream = tmp_path / "array.pst"
    _write_array_stream(stream, with_evth=True)
    config = _write_config(tmp_path, _array_config(multiplicity=multiplicity))
    return stream, config


@pytest.mark.parametrize("multiplicity", [1, 2])
def test_native_run_frees_unwritten_data_without_changing_the_output(
    tmp_path, model_file, multiplicity
):
    """Without --output the native run frees what the EventIO output does not read while it runs
    (telescopes that the array decision does not read out: multiplicity 2 leaves the lone
    telescope events unread). The EventIO file and the report are those of --keep-all-events and
    of the Python reference; --output (the npz) keeps all measurements as before."""
    stream, config = _array_config_stream(tmp_path, model_file, multiplicity)
    args = ["--seed", "5", "--focal-length", "28", "--array-config", str(config)]
    python_simtel = tmp_path / "python.simtel"
    assert cli.run([str(model_file), str(stream), *args, "--eventio", str(python_simtel)]) == 0

    def native(name, *extra):
        out = tmp_path / name
        done = subprocess.run(
            [_native_run(), str(model_file), str(stream), *args, "--eventio", str(out), *extra],
            capture_output=True,
            text=True,
            check=False,
        )
        assert done.returncode == 0, done.stderr
        return out.read_bytes(), done.stdout.replace(str(out), "OUT")

    freed, freed_text = native("freed.simtel")
    kept, kept_text = native("kept.simtel", "--keep-all-events")
    assert freed == kept == python_simtel.read_bytes()
    assert freed_text == kept_text
    # With --output every measurement stays: the npz is that of the Python run.
    npz = tmp_path / "native.npz"
    both, _ = native("both.simtel", "--output", str(npz))
    assert both == freed
    python_npz = tmp_path / "python.npz"
    assert cli.run([str(model_file), str(stream), *args, "--output", str(python_npz)]) == 0
    with np.load(python_npz) as expected, np.load(npz) as actual:
        for key in expected.files:
            np.testing.assert_array_equal(expected[key], actual[key], err_msg=key)


def _write_returning_stream(path):
    """Shower 1, shower 2, then shower 1 again (another telescope)."""
    zenith = {"zenith_rad": math.radians(20.0), "azimuth_rad": 0.5, **_EVTH}
    run_record = {
        "run_number": 7,
        "telescope_pointing_zenith_rad": math.radians(20.0),
        "telescope_pointing_azimuth_rad": 1.0,
    }
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", run_record)
        for event, telescope in ((1, 1), (2, 1), (1, 2)):
            writer.write("event", {"event_number": event, **zenith})
            writer.write(
                "telescope",
                {"telescope_id": telescope, "frame": "camera", "x_m": 0.0, "y_m": 0.0, "z_m": 0.0},
            )
            writer.write_photons(telescope, "camera", 0, _columns(4, w=2000.0))
            writer.write("telescope_end", {"telescope_id": telescope, "photons": 8000.0})
            writer.write("event_end", {})
        writer.write("run_end", {})


def _write_updated_shower_stream(path):
    """Showers 1 and 2 with telescope events, then another event record of shower 1."""
    run_record = {
        "run_number": 7,
        "telescope_pointing_zenith_rad": math.radians(20.0),
        "telescope_pointing_azimuth_rad": 1.0,
    }
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", run_record)
        for event, azimuth, with_telescope in ((1, 0.5, True), (2, 0.5, True), (1, 0.6, False)):
            writer.write(
                "event",
                {
                    "event_number": event,
                    "zenith_rad": math.radians(20.0),
                    "azimuth_rad": azimuth,
                    **_EVTH,
                },
            )
            if with_telescope:
                writer.write(
                    "telescope",
                    {"telescope_id": 1, "frame": "camera", "x_m": 0.0, "y_m": 0.0, "z_m": 0.0},
                )
                writer.write_photons(1, "camera", 0, _columns(4, w=2000.0))
                writer.write("telescope_end", {"telescope_id": 1, "photons": 8000.0})
            writer.write("event_end", {})
        writer.write("run_end", {})


def test_native_run_needs_buffered_for_an_updated_shower(tmp_path, model_file):
    """A second event record of a shower with other metadata, after the shower was written, is
    an error in the streaming run (its MC blocks would carry the old metadata, the run header the
    new one); --buffered takes the last record for both, as the Python run does."""
    stream = tmp_path / "updated.pst"
    _write_updated_shower_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=1))
    args = [
        _native_run(),
        str(model_file),
        str(stream),
        *("--seed", "5", "--focal-length", "28", "--array-config", str(config)),
    ]
    failed = subprocess.run(
        [*args, "--eventio", str(tmp_path / "failed.simtel")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert failed.returncode != 0
    assert "a second event record with other metadata; run with --buffered" in failed.stderr
    assert not (tmp_path / "failed.simtel").exists()
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".obdeect")]
    buffered = subprocess.run(
        [*args, "--eventio", str(tmp_path / "buffered.simtel"), "--buffered"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert buffered.returncode == 0, buffered.stderr
    assert cli.run([*args[1:], "--eventio", str(tmp_path / "python.simtel")]) == 0
    assert (tmp_path / "buffered.simtel").read_bytes() == (tmp_path / "python.simtel").read_bytes()


def test_native_run_needs_buffered_for_a_shower_that_returns(tmp_path, model_file):
    """The native run with --array-config decides each shower when the next one starts: telescope
    events of one shower must follow each other. --buffered (the path that holds all telescope
    events, as the Python run does) takes a stream where a shower comes back."""
    stream = tmp_path / "returns.pst"
    _write_returning_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=1))
    args = [
        _native_run(),
        str(model_file),
        str(stream),
        *("--seed", "5", "--focal-length", "28", "--array-config", str(config)),
    ]
    for extra in ([], ["--keep-all-events"]):
        failed = subprocess.run(
            [*args, "--eventio", str(tmp_path / "failed.simtel"), *extra],
            capture_output=True,
            text=True,
            check=False,
        )
        assert failed.returncode != 0
        assert "not contiguous in the stream; run with --buffered" in failed.stderr
    assert not (tmp_path / "failed.simtel").exists()
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".obdeect")]
    buffered = subprocess.run(
        [*args, "--eventio", str(tmp_path / "buffered.simtel"), "--buffered"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert buffered.returncode == 0, buffered.stderr
    assert (
        cli.run(
            [*args[1:], "--eventio", str(tmp_path / "python.simtel")],
        )
        == 0
    )
    assert (tmp_path / "buffered.simtel").read_bytes() == (tmp_path / "python.simtel").read_bytes()


def _native_files(tmp_path, model_file, stream, args, name, *extra):
    simtel, npz = tmp_path / f"{name}.simtel", tmp_path / f"{name}.npz"
    done = subprocess.run(
        [_native_run(), str(model_file), str(stream), *args, *extra],
        capture_output=True,
        text=True,
        check=False,
        env={**os.environ, "TMPDIR": str(tmp_path / "scratch")},
    )
    assert done.returncode == 0, done.stderr
    return done.stdout.replace(str(simtel), "SIMTEL").replace(str(npz), "NPZ")


def test_native_streaming_output_is_the_buffered_output(tmp_path, model_file):
    """With --array-config the native run writes each shower as it is complete and spools the npz
    columns; the files are those of --buffered and of the Python run. The stream has showers
    without telescope events (an MC shower and an MC event for every reuse remain), a reuse
    without a telescope event, and pedestal events (npz rows without array fields)."""
    stream = tmp_path / "reuse.pst"
    _write_reuse_stream(stream)
    (tmp_path / "scratch").mkdir()
    config = _write_config(tmp_path, _array_config(multiplicity=1))
    base = ["--seed", "5", "--focal-length", "28", "--array-config", str(config)]
    base += ["--pedestal-events", "2", "--telescope", "1"]
    outs = {}
    for name, extra in (
        ("stream", []),
        ("buffered", ["--buffered"]),
        ("keep", ["--keep-all-events"]),
    ):
        simtel, npz = tmp_path / f"{name}.simtel", tmp_path / f"{name}.npz"
        text = _native_files(
            tmp_path,
            model_file,
            stream,
            base,
            name,
            "--eventio",
            str(simtel),
            "--output",
            str(npz),
            *extra,
        )
        outs[name] = (simtel.read_bytes(), npz.read_bytes(), text.replace(name, "X"))
    assert outs["stream"] == outs["buffered"] == outs["keep"]
    python_simtel, python_npz = tmp_path / "python.simtel", tmp_path / "python.npz"
    assert (
        cli.run([
            str(model_file),
            str(stream),
            *base,
            "--eventio",
            str(python_simtel),
            "--output",
            str(python_npz),
        ])
        == 0
    )
    assert outs["stream"][0] == python_simtel.read_bytes()
    with np.load(python_npz) as expected, np.load(tmp_path / "stream.npz") as actual:
        assert set(expected.files) == set(actual.files)
        for key in expected.files:
            np.testing.assert_array_equal(expected[key], actual[key], err_msg=key)
    # No temporary files are left, and --tmpdir is where they are made.
    assert list((tmp_path / "scratch").iterdir()) == []
    pytest.importorskip("eventio")
    blocks = _mc_blocks(tmp_path / "stream.simtel")
    assert sorted(b[1] for b in blocks if b[0] == 2021) == [100, 101, 102, 200, 201, 202]


def test_native_streaming_writes_to_a_pipe_and_removes_temporary_files(tmp_path, model_file):
    """The output is written in one sequential pass at the end, so a named pipe works. A bad
    --tmpdir is an error; the failed run leaves no file."""
    stream = tmp_path / "reuse.pst"
    _write_reuse_stream(stream)
    config = _write_config(tmp_path, _array_config(multiplicity=1))
    args = [
        _native_run(),
        str(model_file),
        str(stream),
        *("--seed", "5", "--focal-length", "28", "--array-config", str(config)),
    ]
    expected = tmp_path / "expected.simtel"
    assert (
        subprocess.run(
            [*args, "--eventio", str(expected)], check=False, capture_output=True
        ).returncode
        == 0
    )
    fifo = tmp_path / "pipe.simtel"
    os.mkfifo(fifo)
    with subprocess.Popen([*args, "--eventio", str(fifo)], stdout=subprocess.DEVNULL) as writer:
        data = fifo.read_bytes()
    assert writer.returncode == 0
    assert data == expected.read_bytes()
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".obdeect")]
    bad = subprocess.run(
        [*args, "--eventio", str(tmp_path / "x.simtel"), "--tmpdir", str(tmp_path / "missing")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad.returncode != 0
    assert "cannot create a temporary directory" in bad.stderr
    assert not (tmp_path / "x.simtel").exists()


def test_native_run_keep_all_events_conflicts_with_trigger_only(tmp_path, model_file):
    stream = tmp_path / "array.pst"
    _write_array_stream(stream)
    args = [str(model_file), str(stream), "--seed", "5", "--trigger-only", "--keep-all-events"]
    assert cli.run(args) == 1
    done = subprocess.run([_native_run(), *args], capture_output=True, text=True, check=False)
    assert done.returncode != 0
    assert "--keep-all-events conflicts with --trigger-only" in done.stderr


def test_native_run_has_the_options_of_the_python_run(capsys, monkeypatch):
    """`obdeect camera run` starts the native program, so every option of the Python reference
    `run` must exist there and the other way round (an option only in Python is rejected by the
    installed command: "unknown option")."""
    monkeypatch.setenv("COLUMNS", "1000")  # no wrapping inside an option name
    with pytest.raises(SystemExit):
        cli.run(["--help"])
    python_options = set(re.findall(r"--[a-z][a-z-]*", capsys.readouterr().out))
    done = subprocess.run([_native_run(), "--help"], capture_output=True, text=True, check=False)
    native_options = set(re.findall(r"--[a-z][a-z-]*", done.stderr + done.stdout))
    ignored = {"--help", "--version"}
    assert python_options - ignored == native_options - ignored


def test_native_run_writes_metadata_like_python(tmp_path, model_file):
    """`obdeect camera run` is the native program: --metadata gives the same EventIO bytes as the
    Python reference (values as Python str(): 2.0, 1.5, 3, True; null left out)."""
    stream = tmp_path / "array.pst"
    _write_array_stream(stream, with_evth=True)
    metadata = tmp_path / "metadata.json"
    metadata.write_text(
        json.dumps({
            "global": {
                "name": "CTAO-North-Alpha",
                "flux": 1.5,
                "whole": 2.0,
                "n": 3,
                "on": True,
                "not_set": None,
            },
            "telescopes": {"12": {"variant": "MSTN-01"}, "1": {"variant": "LSTN-01"}},
        }),
        encoding="utf-8",
    )
    args = ["--seed", "5", "--focal-length", "28", "--metadata", str(metadata)]
    python_simtel, native_simtel = tmp_path / "python.simtel", tmp_path / "native.simtel"
    assert cli.run([str(model_file), str(stream), *args, "--eventio", str(python_simtel)]) == 0
    done = subprocess.run(
        [_native_run(), str(model_file), str(stream), *args, "--eventio", str(native_simtel)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    assert native_simtel.read_bytes() == python_simtel.read_bytes()
    assert b"CTAO-North-Alpha" in native_simtel.read_bytes()


def test_native_run_writes_numbers_and_telescope_ids_like_python(tmp_path, model_file):
    """Number text follows Python str(): float repr at the notation boundaries, -0.0, integers
    above 2^53 exactly; telescope ids are plain decimal digits ("01", "12", "10")."""
    stream = tmp_path / "array.pst"
    _write_array_stream(stream, with_evth=True)
    metadata = tmp_path / "metadata.json"
    metadata.write_text(
        '{"global": {"a": 1000000000000000.0, "b": 1e16, "c": -0.0, "d": 1e-5, "e": 0.0001,'
        ' "f": 123456789012345678, "g": -9007199254740993, "h": 0.1, "i": 1.5e300,'
        ' "j": 12345678.5, "k": 1E2, "l": -0},'
        ' "telescopes": {"01": {"v": "A"}, "12": {"v": "B"}, "10": {"v": "C"}}}',
        encoding="utf-8",
    )
    args = ["--seed", "5", "--focal-length", "28", "--metadata", str(metadata)]
    python_simtel, native_simtel = tmp_path / "python.simtel", tmp_path / "native.simtel"
    assert cli.run([str(model_file), str(stream), *args, "--eventio", str(python_simtel)]) == 0
    done = subprocess.run(
        [_native_run(), str(model_file), str(stream), *args, "--eventio", str(native_simtel)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    assert native_simtel.read_bytes() == python_simtel.read_bytes()
    assert b"-9007199254740993" in native_simtel.read_bytes()
    assert b"1e+16" in native_simtel.read_bytes()


@pytest.mark.parametrize(
    ("document", "extra", "message"),
    [
        ({"global": {}, "telescopes": {}}, [], "--metadata needs --eventio"),
        ({"global": {}}, ["--eventio", "out.simtel"], "exactly the keys 'global' and 'telescopes'"),
        (
            {"global": {"a": [1]}, "telescopes": {}},
            ["--eventio", "out.simtel"],
            "must be a scalar",
        ),
        (
            {"global": {}, "telescopes": {"32768": {}}},
            ["--eventio", "out.simtel"],
            "outside 0 to 32767",
        ),
        (
            {"global": {}, "telescopes": {"x": {}}},
            ["--eventio", "out.simtel"],
            "is not an integer",
        ),
    ],
)
def test_native_run_rejects_bad_metadata(tmp_path, model_file, document, extra, message):
    """The native program checks --metadata as the Python command does, before the simulation."""
    stream = tmp_path / "array.pst"
    _write_array_stream(stream, with_evth=True)
    metadata = tmp_path / "metadata.json"
    metadata.write_text(json.dumps(document), encoding="utf-8")
    extra = [str(tmp_path / a) if a == "out.simtel" else a for a in extra]
    done = subprocess.run(
        [
            _native_run(),
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--focal-length",
            "28",
            "--metadata",
            str(metadata),
            *extra,
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode != 0
    assert message in done.stderr


@pytest.mark.parametrize(
    "document",
    [
        {},
        {"global": {}},
        {"telescopes": {}},
        {"global": {}, "telescopes": {}, "other": {}},
        [],
    ],
)
def test_read_history_requires_both_sections(tmp_path, document):
    path = tmp_path / "metadata.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="exactly the keys 'global' and 'telescopes'"):
        cli._read_history(path)


def test_read_history_rejects_non_scalar_values(tmp_path):
    path = tmp_path / "metadata.json"
    path.write_text(json.dumps({"global": {"a": [1, 2]}, "telescopes": {}}), encoding="utf-8")
    with pytest.raises(ValueError, match="must be a scalar"):
        cli._read_history(path)


@pytest.mark.parametrize("telescope", ["-1", "32768", "4294967295", "x"])
def test_read_history_rejects_telescope_ids_outside_small_ids(tmp_path, telescope):
    path = tmp_path / "metadata.json"
    path.write_text(
        json.dumps({"global": {}, "telescopes": {telescope: {"a": "1"}}}), encoding="utf-8"
    )
    with pytest.raises(ValueError):
        cli._read_history(path)


@pytest.mark.parametrize("telescope", [0, 1, 1000, 32767])
def test_read_history_accepts_telescope_ids_in_range(tmp_path, telescope):
    path = tmp_path / "metadata.json"
    path.write_text(
        json.dumps({"global": {}, "telescopes": {str(telescope): {"a": "1"}}}), encoding="utf-8"
    )
    assert cli._read_history(path)["telescopes"] == {telescope: {"a": "1"}}


def test_run_mixed_array_uses_each_telescopes_model(tmp_path, model, model_file):
    """Telescope 2 has its own camera model (a shorter readout window): its EventIO readout has
    that window, telescope 1 keeps the positional model. A mixed array writes no npz."""
    other = copy.deepcopy(model)
    other["name"] = "other-camera"
    other["electronics"]["n_samples"] = 20
    other_file = tmp_path / "other.json"
    other_file.write_text(json.dumps(other))
    stream = tmp_path / "array.pst"
    _write_array_stream(stream, with_evth=True)
    simtel = tmp_path / "out.simtel"
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--telescope-model",
            f"2={other_file}",
            "--eventio",
            str(simtel),
            "--focal-length",
            "28",
        ])
        == 0
    )
    data = eventio.read(simtel)
    assert data["events"][0]["telescopes"][1]["adc_samples"]["samples"].shape[-1] == 40
    assert data["events"][1]["telescopes"][2]["adc_samples"]["samples"].shape[-1] == 20


def test_run_mixed_array_npz_output_is_refused(tmp_path, model_file, model, capsys):
    other = copy.deepcopy(model)
    other["electronics"]["n_samples"] = 20
    other_file = tmp_path / "other.json"
    other_file.write_text(json.dumps(other))
    stream = tmp_path / "array.pst"
    _write_array_stream(stream)
    output = tmp_path / "out.npz"
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--telescope-model",
            f"2={other_file}",
            "--output",
            str(output),
        ])
        == 1
    )
    assert "one camera model" in capsys.readouterr().err
    assert not output.exists()


def _native_run():
    """Path of the native `obdeect-camera-run`.

    Missing: skipped, or failed with OBDEECT_REQUIRE_TOOLS=1.
    """
    exe = find_program("obdeect.camera", "obdeect-camera-run")
    if exe is None:
        message = "obdeect-camera-run not installed"
        if os.environ.get("OBDEECT_REQUIRE_TOOLS") == "1":
            pytest.fail(message)
        pytest.skip(message)
    return exe


@pytest.mark.parametrize("input_form", ["positional", "option"])
def test_native_run_matches_python(tmp_path, model, input_form):
    """The native program gives the same arrays as the Python reference `run`.

    The positional form (MODEL INPUT) is the one `obdeect camera run` passes on.
    """
    grid = _grid_model(model, sigma=0.1)
    model_path = tmp_path / "grid.json"
    model_path.write_text(json.dumps(grid), encoding="utf-8")
    stream = tmp_path / "grid.pst"
    _grid_stream(stream, grid, run_number=7)
    python_out, native_out = tmp_path / "python.npz", tmp_path / "native.npz"
    assert run([str(model_path), str(stream), "--seed", "3", "--output", str(python_out)]) == 0
    if input_form == "positional":
        inputs = [str(model_path), str(stream)]
    else:
        inputs = [str(model_path), "-i", str(stream)]
    native_cmd = [_native_run(), *inputs, "--seed", "3"]
    done = subprocess.run(
        [*native_cmd, "--output", str(native_out)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    with np.load(python_out) as expected, np.load(native_out) as actual:
        assert set(expected.files) == set(actual.files)
        for key in expected.files:
            assert expected[key].dtype == actual[key].dtype, key
            np.testing.assert_array_equal(expected[key], actual[key], err_msg=key)


def _trigger_only_inputs(tmp_path, model):
    grid = _grid_model(model, sigma=0.1)
    model_path = tmp_path / "grid.json"
    model_path.write_text(json.dumps(grid), encoding="utf-8")
    stream = tmp_path / "grid.pst"
    _grid_stream(stream, grid, run_number=7)
    return model_path, stream


def _assert_trigger_only(full, reduced):
    """The trigger-only npz has the trigger results of the full npz, without the readout data."""
    assert not {"pe_pixel", "pe_nsb_pixel", "pe_first_time"} & set(reduced.files)
    assert set(reduced.files) | {"pe_pixel", "pe_nsb_pixel", "pe_first_time"} == set(full.files)
    for key in reduced.files:
        if key in ("samples", "readout_index", "readout_start", "readout_forced"):
            continue
        np.testing.assert_array_equal(full[key], reduced[key], err_msg=key)
    assert reduced["samples"].shape[0] == 0
    assert reduced["samples"].shape[1:] == full["samples"].shape[1:]
    assert np.all(reduced["readout_index"] == -1)
    assert np.all(np.isnan(reduced["readout_start"]))
    assert not reduced["readout_forced"].any()


def test_run_trigger_only_keeps_the_trigger_results(tmp_path, model):
    model_path, stream = _trigger_only_inputs(tmp_path, model)
    full_out, reduced_out = tmp_path / "full.npz", tmp_path / "trigger_only.npz"
    base = [str(model_path), str(stream), "--seed", "3", "--nsb"]
    assert run([*base, "--output", str(full_out)]) == 0
    assert run([*base, "--trigger-only", "--output", str(reduced_out)]) == 0
    with np.load(full_out) as full, np.load(reduced_out) as reduced:
        assert full["triggered"].any(), "the test needs triggered events"
        assert full["samples"].shape[0] > 0
        _assert_trigger_only(full, reduced)


def test_run_trigger_only_with_workers_is_the_same(tmp_path, model):
    model_path, stream = _trigger_only_inputs(tmp_path, model)
    one, many = tmp_path / "one.npz", tmp_path / "many.npz"
    base = [str(model_path), str(stream), "--seed", "3", "--nsb", "--trigger-only"]
    assert run([*base, "--output", str(one)]) == 0
    assert run([*base, "--workers", "3", "--output", str(many)]) == 0
    with np.load(one) as expected, np.load(many) as actual:
        assert set(expected.files) == set(actual.files)
        for key in expected.files:
            np.testing.assert_array_equal(expected[key], actual[key], err_msg=key)


@pytest.mark.parametrize(
    "extra, message",
    [
        (["--readout-all"], "--readout-all"),
        (["--pedestal-events", "2", "--telescope", "1"], "--pedestal-events"),
        (["--eventio", "out.simtel"], "--eventio"),
        (["--array-config", "array.json"], "--array-config"),
    ],
)
def test_run_trigger_only_conflicts(tmp_path, model, capsys, extra, message):
    model_path, stream = _trigger_only_inputs(tmp_path, model)
    argv = [str(model_path), str(stream), "--seed", "3", "--trigger-only", *extra]
    assert run(argv) == 1
    error = capsys.readouterr().err
    assert "--trigger-only conflicts" in error and message in error


def test_native_run_trigger_only_matches_python(tmp_path, model):
    model_path, stream = _trigger_only_inputs(tmp_path, model)
    python_out, native_out, full_out = (tmp_path / f"{n}.npz" for n in ("py", "native", "full"))
    base = [str(model_path), str(stream), "--seed", "3", "--nsb"]
    assert run([*base, "--trigger-only", "--output", str(python_out)]) == 0
    done = subprocess.run(
        [_native_run(), *base, "--trigger-only", "--output", str(native_out)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    assert "0 read out" in done.stdout
    assert run([*base, "--output", str(full_out)]) == 0
    with (
        np.load(python_out) as expected,
        np.load(native_out) as actual,
        np.load(full_out) as full,
    ):
        assert set(expected.files) == set(actual.files)
        for key in expected.files:
            assert expected[key].dtype == actual[key].dtype, key
            np.testing.assert_array_equal(expected[key], actual[key], err_msg=key)
        _assert_trigger_only(full, actual)


@pytest.mark.parametrize(
    "extra",
    [
        ["--readout-all"],
        ["--pedestal-events", "2", "--telescope", "1"],
        ["--eventio", "x.simtel"],
        ["--array-config", "array.json"],
    ],
)
def test_native_run_trigger_only_conflicts(tmp_path, model, extra):
    model_path, stream = _trigger_only_inputs(tmp_path, model)
    done = subprocess.run(
        [_native_run(), str(model_path), str(stream), "--seed", "3", "--trigger-only", *extra],
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode != 0
    assert "--trigger-only conflicts" in done.stderr


def _write_fiducial_stream(path):
    """One event, three telescopes of photons of weight 2 (weight sums 10, 10 and 20).

    Telescope 1 has photons_fiducial 25 (kept at min_photons 20, though its weight sum is 10).
    Telescope 2 has no key: its weight sum 10 decides (skipped). Telescope 3 has weight sum 20 and
    photons_fiducial 10 (skipped although the weight sum reaches the minimum).
    """
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", {"run_number": 1})
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1, "frame": "camera"})
        writer.write_photons(1, "camera", 0, _columns(5, w=2.0))
        writer.write(
            "telescope_end", {"telescope_id": 1, "photons": 10.0, "photons_fiducial": 25.0}
        )
        writer.write("telescope", {"telescope_id": 2, "frame": "camera"})
        writer.write_photons(2, "camera", 0, _columns(5, w=2.0))
        writer.write("telescope_end", {"telescope_id": 2, "photons": 10.0})
        writer.write("telescope", {"telescope_id": 3, "frame": "camera"})
        writer.write_photons(3, "camera", 0, _columns(10, w=2.0))
        writer.write(
            "telescope_end", {"telescope_id": 3, "photons": 20.0, "photons_fiducial": 10.0}
        )
        writer.write("event_end", {})
        writer.write("run_end", {})


@pytest.mark.parametrize("engine", ["python", "native"])
def test_run_photons_fiducial_sets_the_skip_cut(tmp_path, model, model_file, engine):
    model["trigger"]["min_photons"] = 20.0
    model_path = tmp_path / "fiducial.json"
    model_path.write_text(json.dumps(model), encoding="utf-8")
    stream = tmp_path / "fiducial.pst"
    _write_fiducial_stream(stream)
    output = tmp_path / f"{engine}.npz"
    args = [str(model_path), str(stream), "--seed", "3", "--output", str(output)]
    if engine == "python":
        assert run(args) == 0
    else:
        done = subprocess.run([_native_run(), *args], capture_output=True, text=True, check=False)
        assert done.returncode == 0, done.stderr
    with np.load(output) as npz:
        np.testing.assert_array_equal(npz["telescope"], [1, 2, 3])
        np.testing.assert_array_equal(npz["skipped"], [False, True, True])
        np.testing.assert_allclose(npz["weight_in"], [10.0, 10.0, 20.0])
        np.testing.assert_allclose(npz["photons_fiducial"][[0, 2]], [25.0, 10.0])
        assert math.isnan(npz["photons_fiducial"][1])


def test_run_without_photons_fiducial_writes_no_such_array(tmp_path, model_file):
    stream = tmp_path / "plain.pst"
    _write_stream(stream)
    output = tmp_path / "plain.npz"
    assert run([str(model_file), str(stream), "--seed", "9", "--output", str(output)]) == 0
    with np.load(output) as npz:
        assert "photons_fiducial" not in npz.files


@pytest.mark.parametrize("value", [-5.0, "many"])
def test_run_rejects_bad_photons_fiducial(tmp_path, model_file, capsys, value):
    stream = tmp_path / "bad.pst"
    with obdeect_stream.Writer(str(stream), "pytest") as writer:
        writer.write("run", {"run_number": 1})
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1, "frame": "camera"})
        writer.write_photons(1, "camera", 0, _columns(2))
        writer.write("telescope_end", {"telescope_id": 1, "photons_fiducial": value})
        writer.write("event_end", {})
        writer.write("run_end", {})
    output = tmp_path / "bad.npz"
    assert run([str(model_file), str(stream), "--seed", "1", "--output", str(output)]) == 1
    assert "photons_fiducial" in capsys.readouterr().err
    assert not output.exists()


def _eventio_block(eventio_type, version, ident, body):
    """A top-level EventIO block: sync tag, item header, body (a multiple of 4 bytes)."""
    assert len(body) % 4 == 0
    header = struct.pack("<III", eventio_type | (version << 20), ident, len(body))
    return struct.pack("<I", 0xD41F8A37) + header + body


def _top_level_blocks(data):
    """(eventio_type, raw block) of the top-level blocks of an EventIO file (no extended length)."""
    blocks = []
    pos = 0
    while pos < len(data):
        assert data[pos : pos + 4] == struct.pack("<I", 0xD41F8A37)
        type_version, _, length = struct.unpack_from("<III", data, pos + 4)
        end = pos + 16 + length
        blocks.append((type_version & 0xFFFF, data[pos:end]))
        pos = end
    return blocks


def test_run_eventio_writes_input_blocks_verbatim(tmp_path, model_file):
    """Blob records 1212 (InputCard) and 1216 (AtmosphericProfile) of the stream are written
    verbatim after the run header, InputCard first; other blobs are not written."""
    card = _eventio_block(1212, 0, 0, b"USER HOST: test run\x00")
    profile = _eventio_block(1216, 1, 1, bytes(range(16)) * 2)
    other = _eventio_block(1204, 0, 0, b"\x00" * 8)
    stream = tmp_path / "in.pst"
    with obdeect_stream.Writer(str(stream), "pytest") as writer:
        writer.write(
            "run",
            {
                "run_number": 1,
                "telescope_pointing_zenith_rad": 0.1,
                "telescope_pointing_azimuth_rad": 0.2,
            },
        )
        writer.write_blob(1216, 1, profile)
        writer.write_blob(1204, 0, other)
        writer.write_blob(1212, 0, card)
        writer.write("event", {"event_number": 1})
        writer.write(
            "telescope",
            {"telescope_id": 1, "frame": "camera", "x_m": 0.0, "y_m": 0.0, "z_m": 0.0},
        )
        writer.write_photons(1, "camera", 0, _columns(2))
        writer.write("telescope_end", {"telescope_id": 1, "photons": 4000.0})
        writer.write("event_end", {})
        writer.write("run_end", {})
    simtel = tmp_path / "out.simtel"
    args = [str(model_file), str(stream), "--seed", "5", "--eventio", str(simtel)]
    assert run([*args, "--focal-length", "28"]) == 0
    data = simtel.read_bytes()
    blocks = _top_level_blocks(data)
    assert [eventio_type for eventio_type, _ in blocks[:3]] == [2000, 1212, 1216]
    assert blocks[1][1] == card
    assert blocks[2][1] == profile
    assert other not in data


def test_run_eventio_without_input_blocks_writes_none(tmp_path, model_file):
    stream = tmp_path / "in.pst"
    _write_array_stream(stream)
    simtel = tmp_path / "out.simtel"
    args = [str(model_file), str(stream), "--seed", "5", "--eventio", str(simtel)]
    assert run([*args, "--focal-length", "28"]) == 0
    types = [eventio_type for eventio_type, _ in _top_level_blocks(simtel.read_bytes())]
    assert not set(types) & {1212, 1216}


QE_HALF = ("envelope", [300.0, 600.0], [0.5, 0.5])
FILTER_BOUND = ("envelope", [300.0, 600.0], [0.5, 0.5])


def _write_thinned_stream(path, status, telescopes=((3.0, 5), (2.0, 5)), wavelength=400.0):
    """One event; per telescope (weight, rows) of photons at ``wavelength`` nm.

    ``status`` is the efficiency status of the run (None: unthinned stream).
    """
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", {"run_number": 7})
        if status is not None:
            writer.write("efficiency_status", status)
        writer.write("event", {"event_number": 1})
        for telescope, (weight, rows) in enumerate(telescopes, start=1):
            writer.write("telescope", {"telescope_id": telescope, "frame": "camera"})
            writer.write_photons(
                telescope, "camera", 0, _columns(rows, w=weight, wavelength=wavelength)
            )
            writer.write("telescope_end", {"telescope_id": telescope})
        writer.write("event_end", {})
        writer.write("run_end", {})


def _skip_cut_model(tmp_path, model, min_photons=20.0, camera_filter=None):
    model = copy.deepcopy(model)
    model["trigger"]["min_photons"] = min_photons
    if camera_filter is not None:
        model["detection"]["filter"] = camera_filter
    model_path = tmp_path / "thinned.json"
    model_path.write_text(json.dumps(model), encoding="utf-8")
    return model_path


def _run_engine(engine, args):
    """Run ``obdeect camera run`` with the Python or the native engine; returns (ok, stderr)."""
    if engine == "python":
        return run(args) == 0, ""
    done = subprocess.run([_native_run(), *args], capture_output=True, text=True, check=False)
    return done.returncode == 0, done.stderr


@pytest.mark.parametrize("engine", ["python", "native"])
@pytest.mark.parametrize(
    ("status", "with_filter", "telescopes", "skipped"),
    [
        # unthinned: the weight sums 15 and 10 are below 20
        (None, False, ((3.0, 5), (2.0, 5)), [True, True]),
        # QE bound 0.6: 15 / 0.6 = 25 is kept, 10 / 0.6 = 16.7 is not
        (
            _status(atmosphere=ATMOSPHERE[1], qe=QE_BOUND),
            False,
            ((3.0, 5), (2.0, 5)),
            [False, True],
        ),
        # strict minimum at the boundary, QE bound 0.5: 10 / 0.5 = 20 is kept, 9 / 0.5 = 18 is not
        (_status(atmosphere=ATMOSPHERE[1], qe=QE_HALF), False, ((2.0, 5), (1.8, 5)), [False, True]),
        # filter bound alone, 0.5: 15 / 0.5 = 30 is kept, 9 / 0.5 = 18 is not
        (
            _status(atmosphere=ATMOSPHERE[1], camera_filter=FILTER_BOUND),
            True,
            ((3.0, 5), (1.8, 5)),
            [False, True],
        ),
        # QE 0.6 x filter 0.5 = 0.3: 7 / 0.3 = 23.3 is kept, 5 / 0.3 = 16.7 is not
        (
            _status(atmosphere=ATMOSPHERE[1], qe=QE_BOUND, camera_filter=FILTER_BOUND),
            True,
            ((1.4, 5), (1.0, 5)),
            [False, True],
        ),
    ],
)
def test_run_skip_cut_counts_photons_before_thinning(
    tmp_path, model, camera_filter, engine, status, with_filter, telescopes, skipped
):
    model_path = _skip_cut_model(
        tmp_path, model, camera_filter=camera_filter if with_filter else None
    )
    stream = tmp_path / "thinned.pst"
    _write_thinned_stream(stream, status, telescopes)
    output = tmp_path / "out.npz"
    # Efficiency-corrected (fractional) weights need --allow-weighted.
    args = [
        str(model_path),
        str(stream),
        "--seed",
        "3",
        "--allow-weighted",
        "--output",
        str(output),
    ]
    ok, err = _run_engine(engine, args)
    assert ok, err
    with np.load(output) as npz:
        np.testing.assert_array_equal(npz["telescope"], [1, 2])
        np.testing.assert_array_equal(npz["skipped"], skipped)
        # The weight sum of the rows is reported as it is, not the corrected photon count.
        np.testing.assert_allclose(
            npz["weight_in"], [weight * rows for weight, rows in telescopes], rtol=1e-6
        )


@pytest.mark.parametrize("engine", ["python", "native"])
def test_run_skip_cut_never_skips_calibration_events(tmp_path, model, engine):
    """Pedestal (calibration) events are read out whatever their count; the telescope events
    below the cut are skipped."""
    model_path = _skip_cut_model(tmp_path, model, min_photons=1e9)
    stream = tmp_path / "unthinned.pst"
    _write_thinned_stream(stream, None)
    output = tmp_path / "out.npz"
    args = [
        str(model_path),
        str(stream),
        "--seed",
        "3",
        "--telescope",
        "1",
        "--pedestal-events",
        "2",
        "--output",
        str(output),
    ]
    ok, err = _run_engine(engine, args)
    assert ok, err
    with np.load(output) as npz:
        pedestal = npz["pedestal"]
        assert pedestal.sum() == 2
        assert npz["skipped"][~pedestal].all()
        assert not npz["skipped"][pedestal].any()


@pytest.mark.parametrize("engine", ["python", "native"])
def test_run_skip_cut_rejects_photons_outside_efficiency_bound(tmp_path, model, capsys, engine):
    """Photons at 400 nm outside the wavelength range of the QE bound (300 to 350 nm) are an
    error, not a silent count."""
    narrow = ("envelope", [300.0, 350.0], [0.5, 0.5])
    model_path = _skip_cut_model(tmp_path, model)
    stream = tmp_path / "narrow.pst"
    _write_thinned_stream(stream, _status(atmosphere=ATMOSPHERE[1], qe=narrow))
    output = tmp_path / "out.npz"
    args = [str(model_path), str(stream), "--seed", "3", "--output", str(output)]
    if engine == "python":
        assert run(args) == 1
        err = capsys.readouterr().err
    else:
        ok, err = _run_engine(engine, args)
        assert not ok
    assert "outside the envelope of qe" in err
    assert not output.exists()


MANY_TELESCOPES = 34  # more than the 32 bits of the trigger and data patterns


def _write_many_telescope_stream(path, n_telescopes, dark):
    """One event; telescope ids 1 to n on a line 100 m apart. Each sees light that triggers it,
    except the telescopes in ``dark`` (no photons)."""
    run = {
        "run_number": 7,
        "telescope_pointing_zenith_rad": 0.0,
        "telescope_pointing_azimuth_rad": 0.0,
    }
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", run)
        writer.write("event", {"event_number": 1, "zenith_rad": 0.0, "azimuth_rad": 0.0, **_EVTH})
        for telescope in range(1, n_telescopes + 1):
            writer.write(
                "telescope",
                {
                    "telescope_id": telescope,
                    "frame": "camera",
                    "x_m": 100.0 * telescope,
                    "y_m": 0.0,
                    "z_m": 0.0,
                },
            )
            if telescope in dark:
                writer.write("telescope_end", {"telescope_id": telescope, "photons": 0.0})
            else:
                writer.write_photons(telescope, "camera", 0, _columns(4, w=2000.0))
                writer.write("telescope_end", {"telescope_id": telescope, "photons": 8000.0})
        writer.write("event_end", {})
        writer.write("run_end", {})


@pytest.mark.parametrize("engine", ["python", "native"])
def test_run_eventio_array_of_more_than_32_telescopes(tmp_path, model_file, engine):
    """The patterns of the central event cover the first 32 telescopes; the lists and the
    telescope events of all of them are written."""
    dark = {3, 34}
    stream = tmp_path / "many.pst"
    _write_many_telescope_stream(stream, MANY_TELESCOPES, dark)
    config = _array_config(multiplicity=2, window=1000.0)
    config["telescopes"] = [
        {"telescope": t, "name": f"T{t}", "x": 100.0 * t, "y": 0.0, "z": 0.0, "delay": 0.0}
        for t in range(1, MANY_TELESCOPES + 1)
    ]
    config["groups"][0]["telescopes"] = list(range(1, MANY_TELESCOPES + 1))
    config_path = _write_config(tmp_path, config)
    simtel = tmp_path / "many.simtel"
    output = tmp_path / "many.npz"
    args = [
        str(model_file),
        str(stream),
        "--seed",
        "5",
        "--output",
        str(output),
        "--array-config",
        str(config_path),
        "--eventio",
        str(simtel),
        "--focal-length",
        "28",
    ]
    if engine == "python":
        assert run(args) == 0
    else:
        done = subprocess.run([_native_run(), *args], capture_output=True, text=True, check=False)
        assert done.returncode == 0, done.stderr

    lit = [t for t in range(1, MANY_TELESCOPES + 1) if t not in dark]
    with np.load(output) as npz:
        assert len(npz["telescope"]) == MANY_TELESCOPES
        assert bool(npz["array_accepted"].all())
        np.testing.assert_array_equal(npz["array_readout"], [t in lit for t in npz["telescope"]])
    data = eventio.read(simtel)
    assert len(data["events"]) == 1
    event = data["events"][0]
    central = event["central"]
    pattern = sum(1 << (t - 1) for t in lit if t <= 32)
    assert central["trigger_pattern"] == pattern
    assert central["data_pattern"] == pattern
    assert list(central["triggered_telescopes"]) == lit
    assert list(central["telescopes_with_data"]) == lit
    assert len(central["trigger_times"]) == len(lit)
    assert sorted(event["telescopes"]) == lit
    # The pointing of every telescope of the array is written, lit or not.
    assert sorted(event["tracking"]) == list(range(1, MANY_TELESCOPES + 1))


def _write_single_event_stream(path, event_number=1, telescope=1, status=None):
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", {"run_number": 1})
        if status is not None:
            writer.write("efficiency_status", status)
        writer.write("event", {"event_number": event_number})
        writer.write("telescope", {"telescope_id": telescope, "frame": "camera"})
        writer.write_photons(telescope, "camera", 0, _columns(2))
        writer.write("telescope_end", {"telescope_id": telescope, "photons": 4000.0})
        writer.write("event_end", {})
        writer.write("run_end", {})


def _native(args):
    return subprocess.run([_native_run(), *args], capture_output=True, text=True, check=False)


def test_native_run_rejects_stream_events_that_collide_with_pedestal_events(tmp_path, model_file):
    """Pedestal events use the event keys from 2^31, so a stream event number from 2^31 on is
    refused when pedestal events are requested."""
    stream = tmp_path / "late.pst"
    _write_single_event_stream(stream, event_number=2**31 + 1)
    output = tmp_path / "out.npz"
    base = [str(model_file), str(stream), "--seed", "3", "--output", str(output)]
    assert _native(base).returncode == 0
    done = _native([*base, "--telescope", "1", "--pedestal-events", "2"])
    assert done.returncode != 0
    assert "2^31" in done.stderr


def test_native_run_rejects_telescope_ids_above_the_random_number_key(tmp_path, model_file):
    stream = tmp_path / "big_id.pst"
    _write_single_event_stream(stream, telescope=70000)
    done = _native([
        str(model_file),
        str(stream),
        "--seed",
        "3",
        "--output",
        str(tmp_path / "o.npz"),
    ])
    assert done.returncode != 0
    assert "telescope_id" in done.stderr
    assert "65535" in done.stderr


def test_native_run_warns_about_a_stream_without_efficiency_status(tmp_path, model_file):
    plain = tmp_path / "plain.pst"
    _write_single_event_stream(plain)
    output = tmp_path / "out.npz"
    done = _native([str(model_file), str(plain), "--seed", "3", "--output", str(output)])
    assert done.returncode == 0
    assert "no efficiency status" in done.stderr
    with_status = tmp_path / "status.pst"
    _write_single_event_stream(with_status, status=_status(atmosphere="applied"))
    done = _native([str(model_file), str(with_status), "--seed", "3", "--output", str(output)])
    assert done.returncode == 0
    assert "efficiency status" not in done.stderr


def test_read_history_telescope_ids_are_plain_digits(tmp_path):
    path = tmp_path / "metadata.json"
    for key in (" 5", "5 ", "+5", "1_0", "٣"):
        path.write_text(
            json.dumps({"global": {}, "telescopes": {key: {"a": "1"}}}), encoding="utf-8"
        )
        with pytest.raises(ValueError, match="is not an integer"):
            cli._read_history(path)
