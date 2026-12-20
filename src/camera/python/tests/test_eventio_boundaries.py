"""Boundary and negative cases of the EventIO writer and of the MC truth written by the camera CLI.

The pixel normals (0, 0, 1), (0, 0, -1), a small tilt and nz = 0 are written through the native
writer and read back with obdeect.camera.eventio. The reuse index, missing energies, empty events,
zero photons and one core per reuse index are checked on the CLI helpers that build the MC truth
and the MC run header, with a real writer. Expected failures are matched on their messages.
Cases where the code's behaviour is a bug are strict xfail tests that keep the expected behaviour
as their assertion; the reason of each marker names the defect.
"""

import copy
import math
import re
from types import SimpleNamespace

import numpy as np
import pytest
from obdeect.camera import _core, cli, eventio, simulate

N_PIXELS = 7
FOCAL_LENGTH = 28.0
MC_RUN_HEADER = 2001
CONFIG = {
    "telescopes": [
        {"telescope": 1, "x": 0.0, "y": 0.0, "z": 0.0},
        {"telescope": 2, "x": 40.0, "y": 0.0, "z": 0.0},
    ],
    "groups": [{"telescopes": [1, 2], "multiplicity": 2, "window": 20.0, "hard_stereo": False}],
    "pointing_azimuth": 0.0,
    "pointing_zenith": 0.0,
}
DARK = [
    {"telescope": t, "triggered": False, "trigger_bits": 0, "time_origin": 0.0, "delay": 0.0}
    for t in (1, 2)
]
SHOWER = {
    "shower": 1,
    "primary_id": 14,
    "energy_gev": 2.5,
    "azimuth_rad": 0.5,
    "altitude_rad": 1.2,
    "first_interaction_m": 9000.0,
    "core_x_m": 1.0,
    "core_y_m": -0.5,
}
MC_TRUTH = {
    "shower": SHOWER,
    "telescopes": [1, 2],
    "npe": [0, 0],
    "photons": [0.0, 0.0],
    "photons_atm_qe": [0.0, 0.0],
}


def _without(mapping, key):
    return {k: v for k, v in mapping.items() if k != key}


def _with_normals(model, normals):
    """The camera model with the normal (nx, ny, nz) of each pixel."""
    camera = copy.deepcopy(model)
    camera["pixels"]["nx"] = [n[0] for n in normals]
    camera["pixels"]["ny"] = [n[1] for n in normals]
    camera["pixels"]["nz"] = [n[2] for n in normals]
    return camera


def _uniform(model, nx, ny, nz):
    return _with_normals(model, [(nx, ny, nz)] * N_PIXELS)


def _written_camera(path, camera):
    """Write the camera of telescope 1 and return the camera settings read back."""
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "t", "o", CONFIG)
        writer.write_telescope(camera, 1, FOCAL_LENGTH)
    finally:
        writer.close()
    return eventio.read(path)["telescopes"][1]["camera"]


def _write_events(path, events):
    """Write the run header and the given (event id, args) array events; return the file data."""
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "t", "o", CONFIG)
        for event_id, summaries, readouts, mc in events:
            writer.write_event(event_id, CONFIG, summaries, readouts, mc)
    finally:
        writer.close()
    return eventio.read(path)


def _result(telescope, reuse, photoelectrons=0, photons=0.0):
    """Telescope result as the CLI helpers read it."""
    return SimpleNamespace(
        telescope=telescope,
        photoelectrons_primary=photoelectrons,
        weight_in=photons,
        weight_qe=photons,
        reuse=reuse,
    )


def _record(**overrides):
    """Event record of the stream with one shower core per reuse index (three reuses)."""
    record = {
        "primary_id": 14,
        "energy_gev": 2.5,
        "zenith_rad": 0.3,
        "azimuth_rad": 0.5,
        "array_rotation_rad": 0.0,
        "first_interaction_m": 9000.0,
        "core_x_m": [3.0, 5.0, -2.0],
        "core_y_m": [4.0, 6.0, 8.0],
    }
    record.update(overrides)
    return record


def _one_photon():
    columns = {
        "x": np.zeros(1, np.float32),
        "y": np.zeros(1, np.float32),
        "cx": np.zeros(1, np.float32),
        "cy": np.zeros(1, np.float32),
        "cz": np.ones(1, np.float32),
        "t": np.zeros(1, np.float32),
        "w": np.ones(1, np.float32),
        "wavelength": np.full(1, 400.0, np.float32),
    }
    return columns


def _mc_run_header_count(path, events):
    """Write the MC run header for the array events of the stream (CLI helper); return the number
    of MC run headers read back."""
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "t", "o", CONFIG)
        cli._write_mc_run_header(writer, events)
    finally:
        writer.close()
    return eventio.read(path)["skipped"].get(MC_RUN_HEADER, 0)


# Pixel normals (writer, read back with the native reader).


def test_normal_along_plus_z_is_written_parallel(tmp_path, model):
    camera = _written_camera(tmp_path / "plus_z.simtel", _uniform(model, 0.0, 0.0, 1.0))
    assert camera["pixels_parallel"] == 1
    assert camera["pixel_nx"].size == 0
    assert camera["pixel_ny"].size == 0


@pytest.mark.parametrize(("nx", "ny"), [(0.1, 0.0), (0.0, -0.05), (0.05, -0.02)])
def test_small_tilt_is_written_as_normal_slopes(tmp_path, model, nx, ny):
    """Slopes are nx / nz and ny / nz, with nz = sqrt(1 - nx^2 - ny^2) for a unit normal."""
    nz = math.sqrt(1.0 - nx**2 - ny**2)
    camera = _written_camera(tmp_path / "tilt.simtel", _uniform(model, nx, ny, nz))
    assert camera["pixels_parallel"] == 0
    np.testing.assert_allclose(camera["pixel_nx"], nx / nz, rtol=1e-6, atol=1e-9)
    np.testing.assert_allclose(camera["pixel_ny"], ny / nz, rtol=1e-6, atol=1e-9)


def test_one_tilted_pixel_among_parallel_pixels(tmp_path, model):
    nx, ny = 0.1, 0.0
    nz = math.sqrt(1.0 - nx**2 - ny**2)
    normals = [(0.0, 0.0, 1.0)] * N_PIXELS
    normals[3] = (nx, ny, nz)
    camera = _written_camera(tmp_path / "one_tilt.simtel", _with_normals(model, normals))
    assert camera["pixels_parallel"] == 0
    expected = np.zeros(N_PIXELS)
    expected[3] = nx / nz
    np.testing.assert_allclose(camera["pixel_nx"], expected, rtol=1e-6, atol=1e-9)


def test_normal_along_minus_z_is_rejected(tmp_path, model):
    with pytest.raises(ValueError, match=re.escape("tilted pixel 0 needs nz > 0")):
        _written_camera(tmp_path / "minus_z.simtel", _uniform(model, 0.0, 0.0, -1.0))


def test_minus_z_normal_in_one_pixel_names_that_pixel(tmp_path, model):
    normals = [(0.0, 0.0, 1.0)] * N_PIXELS
    normals[5] = (0.0, 0.0, -1.0)
    with pytest.raises(ValueError, match=re.escape("tilted pixel 5 needs nz > 0")):
        _written_camera(tmp_path / "minus_z_pixel.simtel", _with_normals(model, normals))


@pytest.mark.parametrize(("nx", "ny"), [(1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)])
def test_normal_with_zero_nz_is_rejected(tmp_path, model, nx, ny):
    """nz = 0 is a unit normal in the sensor plane; the writer needs nz > 0 for the slopes."""
    with pytest.raises(ValueError, match=re.escape("tilted pixel 0 needs nz > 0")):
        _written_camera(tmp_path / "zero_nz.simtel", _uniform(model, nx, ny, 0.0))


@pytest.mark.parametrize("nz", [0.0, 2.0])
def test_zero_or_non_unit_normal_is_rejected_by_the_model(tmp_path, model, nz):
    """A zero or non-unit normal fails the camera model check before anything is written."""
    with pytest.raises(
        ValueError, match=re.escape("pixel 0 needs a finite position and a unit normal")
    ):
        _written_camera(tmp_path / "non_unit.simtel", _uniform(model, 0.0, 0.0, nz))


def test_mc_truth_photons_use_the_weight_sum_without_photons_fiducial():
    """Without photons_fiducial (light-source runs) the photons are the weight sum; the stream's
    photons_fiducial takes precedence."""
    truth = cli._mc_truth(7, [_result(1, 0, photons=12.5)], {7: _record()})
    assert truth["photons"] == [12.5]
    with_fiducial = _result(1, 0, photons=12.5)
    with_fiducial.photons_fiducial = 30.0
    assert cli._mc_truth(7, [with_fiducial], {7: _record()})["photons"] == [30.0]
    nan_fiducial = _result(1, 0, photons=12.5)
    nan_fiducial.photons_fiducial = float("nan")
    assert cli._mc_truth(7, [nan_fiducial], {7: _record()})["photons"] == [12.5]


def test_mc_truth_partial_keys_is_an_error_and_no_keys_is_no_truth():
    """No primary: no MC truth, also with direction and core keys (event geometry). With the
    primary, a missing key is an error naming it."""
    assert cli._mc_truth(7, [_result(1, 0)], {7: {"other": 1.0}}) is None
    geometry = {
        "zenith_rad": 0.1,
        "azimuth_rad": 0.0,
        "first_interaction_m": 2.0e4,
        "core_x_m": [3.0],
        "core_y_m": [0.0],
    }
    assert cli._mc_truth(7, [_result(1, 0)], {7: geometry}) is None
    with pytest.raises(ValueError, match="missing primary_id"):
        cli._mc_truth(7, [_result(1, 0)], {7: {"energy_gev": 2.5}})
    partial = {"primary_id": 14, "energy_gev": 2.5, "core_x_m": [3.0]}
    with pytest.raises(ValueError, match="missing zenith_rad, azimuth_rad, core_y_m$"):
        cli._mc_truth(7, [_result(1, 0)], {7: partial})


def test_mc_truth_without_first_interaction_has_unknown_height():
    """CORSIKA 8 streams have no first_interaction_m: the MC truth keeps the other values and
    has the height None (written as NaN)."""
    record = _record()
    del record["first_interaction_m"]
    truth = cli._mc_truth(7, [_result(1, 0)], {7: record})
    assert truth["shower"]["first_interaction_m"] is None
    expected = cli._mc_truth(7, [_result(1, 0)], {7: _record()})
    expected["shower"]["first_interaction_m"] = None
    assert truth == expected


# Reuse index and one shower core per reuse index.


@pytest.mark.parametrize(
    ("reuse", "core_x_m", "core_y_m"),
    [(0, -3.0, -4.0), (1, -5.0, -6.0), (2, 2.0, -8.0)],
)
def test_each_reuse_index_takes_its_own_core(reuse, core_x_m, core_y_m):
    """The hessio core is -TELOFF (m): the sign of the stream's core is flipped."""
    truth = cli._mc_truth(7, [_result(1, reuse)], {7: _record()})
    assert truth["shower"]["core_x_m"] == pytest.approx(core_x_m)
    assert truth["shower"]["core_y_m"] == pytest.approx(core_y_m)


@pytest.mark.parametrize("reuse", [3, 4, -1])
def test_reuse_index_without_a_core_is_rejected(reuse):
    with pytest.raises(
        ValueError,
        match=rf"event 7: array index {reuse} has no core_x_m \(the record has 3\)",
    ):
        cli._mc_truth(7, [_result(1, reuse)], {7: _record()})


def test_core_arrays_of_different_length_are_checked_per_key():
    """The core of y has two indices; reuse 2 exists for x but not for y."""
    record = _record(core_y_m=[4.0, 6.0])
    assert cli._mc_truth(7, [_result(1, 1)], {7: record})["shower"]["core_y_m"] == pytest.approx(
        -6.0
    )
    with pytest.raises(
        ValueError, match=r"event 7: array index 2 has no core_y_m \(the record has 2\)"
    ):
        cli._mc_truth(7, [_result(1, 2)], {7: record})


@pytest.mark.parametrize(
    ("azimuth", "rotation", "expected"),
    [
        (0.5, 0.0, math.pi - 0.5),  # 180 deg - azimuth (sim_skeleton.c:809)
        (0.5, 0.5, math.pi),  # the array x-direction along the shower: 180 deg (N->E)
        (-0.0753, -0.0753, math.pi),
        (0.5, 1.0, math.pi + 0.5),
        (-4.0, 0.0, math.pi + 4.0),  # above 2 pi: wrapped into [0, 2 pi)
    ],
)
def test_mc_truth_azimuth_is_north_to_east(azimuth, rotation, expected):
    record = _record(azimuth_rad=azimuth, array_rotation_rad=rotation)
    truth = cli._mc_truth(7, [_result(1, 0)], {7: record})
    assert truth["shower"]["azimuth_rad"] == pytest.approx(expected % (2 * math.pi), abs=1e-12)
    assert 0.0 <= truth["shower"]["azimuth_rad"] < 2 * math.pi


@pytest.mark.parametrize("reuse", [-1, 4096])
def test_reuse_outside_the_range_is_rejected_by_the_simulation(model, reuse):
    camera = simulate.compile_camera(model)
    with pytest.raises(ValueError, match=re.escape("reuse must be from 0 to 4095")):
        simulate.simulate_telescope(
            camera, _one_photon(), seed=11, event=1, telescope=3, reuse=reuse
        )


def test_largest_reuse_index_is_accepted_by_the_simulation(model):
    camera = simulate.compile_camera(model)
    simulate.simulate_telescope(camera, _one_photon(), seed=11, event=1, telescope=3, reuse=4095)


# Missing energies and shower values.


@pytest.mark.parametrize(
    "key",
    [
        "primary_id",
        "energy_gev",
        "zenith_rad",
        "azimuth_rad",
        "core_x_m",
        "core_y_m",
    ],
)
def test_record_missing_a_shower_value_is_an_error(key):
    record = _record()
    del record[key]
    with pytest.raises(ValueError, match=f"missing {key}$"):
        cli._mc_truth(7, [_result(1, 0)], {7: record})


def test_record_without_array_rotation_uses_zero_rotation():
    """Streams without array_rotation_rad (older producers) keep their MC truth, with the
    azimuth taken as in the array frame (rotation 0)."""
    record = _record(azimuth_rad=0.5)
    del record["array_rotation_rad"]
    truth = cli._mc_truth(7, [_result(1, 0)], {7: record})
    assert truth is not None
    assert truth["shower"]["azimuth_rad"] == pytest.approx(math.pi - 0.5)
    assert truth == cli._mc_truth(
        7, [_result(1, 0)], {7: _record(azimuth_rad=0.5, array_rotation_rad=0.0)}
    )


def test_event_without_a_record_has_no_mc_truth():
    assert cli._mc_truth(3, [_result(1, 0)], {7: _record()}) is None


@pytest.mark.parametrize(
    ("events", "headers"),
    [
        ({}, 0),
        ({1: {}}, 0),
        ({1: {"energy_gev": 2.0}, 2: {}}, 0),
        ({1: {"energy_gev": 2.0}, 2: {"energy_gev": None}}, 0),
        ({1: {"energy_gev": 2.0}, 2: {"energy_gev": 0.5}}, 1),
    ],
)
def test_mc_run_header_needs_every_shower_energy(tmp_path, events, headers):
    """The MC run header is written once, and only when every event has its energy."""
    assert _mc_run_header_count(tmp_path / "header.simtel", events) == headers


def test_mc_truth_with_energy_none_is_an_incomplete_record():
    with pytest.raises(ValueError, match="missing energy_gev"):
        cli._mc_truth(7, [_result(1, 0)], {7: _record(energy_gev=None)})


@pytest.mark.parametrize(
    ("mc", "message"),
    [
        (_without(MC_TRUTH, "telescopes"), "mc.telescopes: missing"),
        ({**MC_TRUTH, "npe": [0]}, "mc: one value per listed telescope is needed"),
        ({**MC_TRUTH, "extra": 1}, "mc: unknown key 'extra'"),
        (
            {**MC_TRUTH, "shower": _without(SHOWER, "energy_gev")},
            "mc.shower.energy_gev: missing",
        ),
        (
            {**MC_TRUTH, "shower": {**SHOWER, "energy_gev": math.nan}},
            "mc.shower.energy_gev: expected a finite number",
        ),
    ],
)
def test_mc_truth_with_invalid_fields_is_rejected(tmp_path, mc, message):
    writer = _core.EventioWriter(str(tmp_path / "invalid_mc.simtel"))
    try:
        writer.write_run(11, 1700000000, "t", "o", CONFIG)
        with pytest.raises(ValueError, match=re.escape(message)):
            writer.write_event(1, CONFIG, DARK, [], mc)
    finally:
        writer.close()


def test_mc_run_header_rejects_a_non_finite_energy_range(tmp_path):
    writer = _core.EventioWriter(str(tmp_path / "nan_header.simtel"))
    try:
        writer.write_run(11, 1700000000, "t", "o", CONFIG)
        with pytest.raises(
            ValueError, match=re.escape("MC run header energy range must be finite")
        ):
            writer.write_mc_run_header(2, math.nan, 2.0)
    finally:
        writer.close()


@pytest.mark.parametrize("n_use", [0, -1])
def test_mc_run_header_rejects_a_reuse_factor_below_one(tmp_path, n_use):
    writer = _core.EventioWriter(str(tmp_path / "n_use_header.simtel"))
    try:
        writer.write_run(11, 1700000000, "t", "o", CONFIG)
        with pytest.raises(ValueError, match="MC run header n_use must be at least 1"):
            writer.write_mc_run_header(2, 1.0, 2.0, n_use)
    finally:
        writer.close()


# Empty events and zero photons.


def test_file_without_array_events_has_no_events(tmp_path):
    data = _write_events(tmp_path / "empty.simtel", [])
    assert data["events"] == []
    assert data["telescopes"] == {}
    assert data["skipped"] == {}


def test_event_without_telescope_results_is_not_written(tmp_path):
    """An event without a triggered telescope has no array event (as sim_telarray)."""
    data = _write_events(tmp_path / "no_telescopes.simtel", [(1, [], [], None)])
    assert data["events"] == []
    assert data["mc_without_event"] == {}
    assert cli._summaries([], {}) == []


def test_zero_photon_mc_truth_round_trips(tmp_path):
    """Telescopes with no photo-electrons and no photons give zero MC sums, not missing ones."""
    results = [_result(1, 0), _result(2, 0)]
    truth = cli._mc_truth(7, results, {7: _record()})
    assert truth["npe"] == [0, 0]
    assert truth["photons"] == [0.0, 0.0]
    assert truth["photons_atm_qe"] == [0.0, 0.0]

    # A triggered telescope (multiplicity 1) makes the array event, with its photo-electron sum.
    config = {**CONFIG, "groups": [{**CONFIG["groups"][0], "multiplicity": 1}]}
    lit = [
        {
            "telescope": 1,
            "triggered": True,
            "trigger_bits": 2,
            "trigger_time": 10.0,
            "time_origin": 0.0,
            "delay": 0.0,
        },
        DARK[1],
    ]
    readouts = [
        {
            "telescope": 1,
            "local_count": 0,
            "start_bin": 0,
            "readout_time": 0.0,
            "relative_trigger_time": 10.0,
            "samples": np.zeros((2, N_PIXELS, 4), np.uint16),
        },
    ]
    path = tmp_path / "zero_photons.simtel"
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "t", "o", config)
        writer.write_event(1, config, lit, readouts, truth)
    finally:
        writer.close()
    pe_sum = eventio.read(path)["events"][0]["mc"]["pe_sum"]
    np.testing.assert_array_equal(pe_sum["num_pe"], [0, 0])
    np.testing.assert_array_equal(pe_sum["photons"], [0.0, 0.0])
    np.testing.assert_array_equal(pe_sum["photons_atm"], [0.0, 0.0])
    np.testing.assert_array_equal(pe_sum["photons_atm_qe"], [0.0, 0.0])


def test_untriggered_mc_truth_writes_no_pe_sum(tmp_path):
    """Without a triggered telescope the MC event has no array event and no photo-electron sum."""
    truth = cli._mc_truth(7, [_result(1, 0), _result(2, 0)], {7: _record()})
    data = _write_events(tmp_path / "untriggered.simtel", [(1, DARK, [], truth)])
    assert data["events"] == []
    assert data["mc_without_event"] == {}


def test_mc_telescope_outside_the_array_is_rejected(tmp_path):
    mc = {**MC_TRUTH, "telescopes": [1, 3], "npe": [5, 7], "photons": [1.0, 2.0]}
    writer = _core.EventioWriter(str(tmp_path / "unknown_telescope.simtel"))
    try:
        writer.write_run(11, 1700000000, "t", "o", CONFIG)
        with pytest.raises(ValueError, match=re.escape("telescope 3")):
            writer.write_event(1, CONFIG, DARK, [], mc)
    finally:
        writer.close()
