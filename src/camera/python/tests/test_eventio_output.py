"""EventIO instrument output: written by the native writer, read back with obdeect.camera.eventio.

The file holds the fixture camera (seven hexagonal pixels, two gains, 40 samples) of two telescopes
and two array events, written from known inputs. The tests compare what the native reader returns
with those inputs. One optional cross-check reads the same file with pyeventio (``SimTelFile``); it
is an external reference and is skipped when pyeventio is not importable, also under
OBDEECT_REQUIRE_TOOLS=1.
"""

import copy
import hashlib
import json
import math
import struct

import numpy as np
import pytest
from obdeect.camera import _core, eventio

N_PIXELS = 7
N_SAMPLES = 40
FOCAL_LENGTH = 28.0
TRIGGER_TIMES = {1: 10.0, 2: 12.5}
START_BIN = {1: 3, 2: 4}


def _config():
    return {
        "telescopes": [
            {"telescope": 1, "x": 0.0, "y": 0.0, "z": 0.0},
            {"telescope": 2, "x": 40.0, "y": 0.0, "z": 0.0},
        ],
        "groups": [{"telescopes": [1, 2], "multiplicity": 2, "window": 20.0, "hard_stereo": False}],
        "pointing_azimuth": 0.0,
        "pointing_zenith": 0.0,
    }


def _samples(telescope):
    """Pedestal 400 counts; a pulse in pixel 0 that is larger in the high gain (gain 0)."""
    samples = np.full((2, N_PIXELS, N_SAMPLES), 400, np.uint16)
    samples[0, 0, 5:10] = 480 + telescope
    samples[1, 0, 5:10] = 420
    return samples


@pytest.fixture
def written(tmp_path_factory, model):
    """The file of the fixture run and the inputs it was written from."""
    path = tmp_path_factory.mktemp("eventio") / "instrument_output.simtel"
    config = _config()
    lit = [
        {
            "telescope": t,
            "triggered": True,
            "trigger_bits": 2,
            "trigger_time": TRIGGER_TIMES[t],
            "time_origin": 0.0,
            "delay": 0.0,
        }
        for t in (1, 2)
    ]
    dark = [
        {"telescope": t, "triggered": False, "trigger_bits": 0, "time_origin": 0.0, "delay": 0.0}
        for t in (1, 2)
    ]
    readouts = [
        {
            "telescope": t,
            "local_count": 0,
            "start_bin": START_BIN[t],
            "readout_time": 5.0,
            "relative_trigger_time": TRIGGER_TIMES[t] - 5.0,
            "samples": _samples(t),
        }
        for t in (1, 2)
    ]
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "test-target", "test-observer", config)
        writer.write_telescope(model, 1, FOCAL_LENGTH)
        writer.write_telescope(model, 2, FOCAL_LENGTH)
        writer.write_event(1, config, lit, readouts)
        writer.write_event(2, config, dark, [])
    finally:
        writer.close()
    return path


@pytest.fixture
def data(written):
    return eventio.read(written)


def test_no_objects_skipped_or_unsupported(data):
    assert data["skipped"] == {}
    assert data["unsupported"] == {}
    assert [e["event_id"] for e in data["events"]] == [1]  # event 2 has no triggered telescope
    assert sorted(data["telescopes"]) == [1, 2]


def test_run_header(data):
    run = data["run"]
    assert run["run"] == 11
    assert run["time"] == 1700000000
    assert run["run_type"] == -1  # MC run
    assert run["tracking_mode"] == 0
    assert list(run["telescope_ids"]) == [1, 2]
    np.testing.assert_allclose(run["telescope_positions"], [[0.0, 0.0, 0.0], [40.0, 0.0, 0.0]])
    assert run["target"] == "test-target"
    assert run["observer"] == "test-observer"
    assert run["direction_altitude"] == pytest.approx(np.pi / 2, abs=1e-6)


def test_camera_settings_equal_the_model(data, model):
    for telescope in (1, 2):
        camera = data["telescopes"][telescope]["camera"]
        assert camera["n_pixels"] == N_PIXELS
        assert camera["focal_length"] == pytest.approx(FOCAL_LENGTH)
        np.testing.assert_allclose(
            camera["pixel_x"], model["camera"]["pixels"]["layout"]["x"], atol=1e-7
        )
        np.testing.assert_allclose(
            camera["pixel_y"], model["camera"]["pixels"]["layout"]["y"], atol=1e-7
        )
        np.testing.assert_allclose(camera["pixel_size"], model["camera"]["pixels"]["size"])
        assert np.all(camera["pixel_shape"] == 3)  # code 3: hexagon
        np.testing.assert_allclose(
            camera["pixel_area"],
            (model["camera"]["pixels"]["size"] ** 2 / 4.0) * 6.0 / np.sqrt(3.0),
            rtol=1e-6,
        )


def test_description_blocks(data, model):
    for telescope in (1, 2):
        desc = data["telescopes"][telescope]
        org = desc["organisation"]
        assert (org["n_pixels"], org["n_drawers"], org["n_gains"]) == (N_PIXELS, 1, 2)
        assert org["card"].shape == (N_PIXELS, 2)
        pixel = desc["pixel_settings"]
        assert pixel["time_slice"] == pytest.approx(1.0)  # ns, 1 GHz
        assert pixel["sum_bins"] == N_SAMPLES
        assert np.all(pixel["hv_dac"] == 0)  # not modelled
        # Reference pulse shape per gain: the model pulse at 0.1 ns, peak-normalised (half).
        assert pixel["ref_shapes"] == 2
        assert pixel["ref_step"] == pytest.approx(0.1)
        assert pixel["ref_shape_length"] == 81
        assert pixel["sum_offset"] == 0
        times = 0.1 * np.arange(81)
        pulse = model["camera"]["signal_chain"]["gain_channels"][0]["pulse_shape"]
        expected = np.interp(times, pulse["x"], pulse["y"])
        np.testing.assert_allclose(pixel["ref_shape"], np.tile(expected, (2, 1)), atol=1e-3)
        # Pedestal sums over the readout samples (400 counts x 40) and the noise of the model.
        monitoring = desc["monitoring"]
        assert monitoring["n_ped_slices"] == N_SAMPLES
        np.testing.assert_allclose(monitoring["pedestal"], 400.0 * N_SAMPLES)
        np.testing.assert_allclose(monitoring["noise"], 0.0)
        # Laser calibration: photoelectrons per summed count, 1 / (amplitude x pulse area).
        area = np.trapezoid(pulse["y"], pulse["x"])
        calibration = desc["laser_calibration"]
        gains = model["camera"]["signal_chain"]["gain_channels"]
        for gain in range(2):
            np.testing.assert_allclose(
                calibration["calib"][gain], 1.0 / (gains[gain]["amplitude"] * area), rtol=1e-6
            )
        np.testing.assert_allclose(calibration["tm_calib"], 0.0)
        np.testing.assert_allclose(calibration["flat_fielding"], 1.0)
        np.testing.assert_allclose(calibration["max_int_frac"], 1.0)
        assert desc["disabled_pixels"]["hv_disabled"].size == 0  # fixture pixels are enabled
        software = desc["software_settings"]
        assert software["data_red_mode"] == 0
        assert software["zero_sup_mode"] == 0
        assert desc["pointing_correction"]["function_type"] == 0
        assert desc["pointing_correction"]["n_parameters"] == 0
        assert desc["drive_settings"]["sign_az"] == pytest.approx(1.0)


def test_central_event_and_telescope_events(data):
    event = data["events"][0]
    central = event["central"]
    assert list(central["triggered_telescopes"]) == [1, 2]
    assert list(central["telescopes_with_data"]) == [1, 2]
    assert list(central["teltrg_type_mask"]) == [2, 2]  # analog sum (io_hess.h)
    assert central["trigger_pattern"] == 0b11
    assert central["data_pattern"] == 0b11
    # Central times are relative to the earliest triggered telescope (telescope 1 at 0 ns).
    np.testing.assert_allclose(
        central["trigger_times"], [0.0, TRIGGER_TIMES[2] - TRIGGER_TIMES[1]], atol=1e-6
    )
    assert central["azimuth"] == pytest.approx(0.0)
    assert central["altitude"] == pytest.approx(np.pi / 2, abs=1e-6)
    assert central["wavefront_speed"] == pytest.approx(29.9792458, rel=1e-6)

    for telescope in (1, 2):
        tel = event["telescopes"][telescope]
        header = tel["header"]
        assert header["local_count"] == 0
        assert header["global_count"] == 1
        assert header["trigger_source"] == 1
        assert header["start_readout"] == START_BIN[telescope]
        assert header["readout_time"] == pytest.approx(5.0)
        assert header["relative_trigger_time"] == pytest.approx(TRIGGER_TIMES[telescope] - 5.0)
        # The central trigger time is the readout start plus the relative trigger time.
        assert header["readout_time"] + header["relative_trigger_time"] == pytest.approx(
            TRIGGER_TIMES[telescope]
        )

        samples = tel["adc_samples"]["samples"]
        assert samples.shape == (2, N_PIXELS, N_SAMPLES)
        assert samples.dtype == np.uint16
        np.testing.assert_array_equal(samples, _samples(telescope))
        # ADC sums are not written (no sum-mode camera).
        assert tel["adc_sums"] is None

        track = event["tracking"][telescope]
        assert track["azimuth"] == pytest.approx(0.0)
        assert track["altitude"] == pytest.approx(np.pi / 2, abs=1e-6)


def test_event_without_trigger_is_not_written(data):
    """Event 2 has no triggered telescope: no array event (sim_telarray writes none)."""
    assert [e["event_id"] for e in data["events"]] == [1]
    assert 2 not in data["mc_without_event"]


def test_tracking_position_of_every_telescope(tmp_path, model):
    """One tracking position per telescope of the array in a written array event, also for a
    telescope without a telescope event (here telescope 2 does not trigger and is not read out)."""
    config = _config()
    config["groups"][0]["multiplicity"] = 1  # telescope 1 alone makes the array decision
    lit = [
        {
            "telescope": 1,
            "triggered": True,
            "trigger_bits": 2,
            "trigger_time": TRIGGER_TIMES[1],
            "time_origin": 0.0,
            "delay": 0.0,
        },
        {"telescope": 2, "triggered": False, "trigger_bits": 0, "time_origin": 0.0, "delay": 0.0},
    ]
    readout = [
        {
            "telescope": 1,
            "local_count": 0,
            "start_bin": START_BIN[1],
            "readout_time": 5.0,
            "relative_trigger_time": TRIGGER_TIMES[1] - 5.0,
            "samples": _samples(1),
        }
    ]
    path = tmp_path / "one_telescope.simtel"
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "t", "o", config)
        writer.write_telescope(model, 1, FOCAL_LENGTH)
        writer.write_telescope(model, 2, FOCAL_LENGTH)
        writer.write_event(1, config, lit, readout)
    finally:
        writer.close()
    event = eventio.read(path)["events"][0]
    assert sorted(event["telescopes"]) == [1]
    assert sorted(event["tracking"]) == [1, 2]
    for telescope in (1, 2):
        assert event["tracking"][telescope]["azimuth"] == pytest.approx(0.0)
        assert event["tracking"][telescope]["altitude"] == pytest.approx(np.pi / 2, abs=1e-6)


EVENTIO_SYNC = b"\x37\x8a\x1f\xd4"  # sync tag of a top-level block, little-endian 0xD41F8A37
CALIBRATION_TYPE = 2028
ARRAY_EVENT_TYPE = 2010


def _array_event_item(data: bytes) -> bytes:
    """The first array event (2010) of a file, as a sub-item: header and body, without sync tag."""
    pos = 0
    while pos < len(data):
        assert data[pos : pos + 4] == EVENTIO_SYNC, "top-level block without sync tag"
        type_version, _, length_word = struct.unpack_from("<III", data, pos + 4)
        extended = bool(length_word & 0x80000000)
        header = 16 if extended else 12
        length = (length_word & 0x3FFFFFFF) | (
            (struct.unpack_from("<I", data, pos + 16)[0] << 30) if extended else 0
        )
        if type_version & 0xFFFF == ARRAY_EVENT_TYPE:
            return data[pos + 4 : pos + 4 + header + length]
        pos += 4 + header + length
    raise AssertionError("no array event in the file")


def _calibration_block(calibration_type: int, version: int, item: bytes) -> bytes:
    """Top-level calibration event (2028): header with the calibration type as identifier, then the
    array event item (hessio write_simtel_calib_event; the sub-object bit 30 of the length word)."""
    assert len(item) % 4 == 0 and len(item) < 2**30
    return (
        EVENTIO_SYNC
        + struct.pack("<I", CALIBRATION_TYPE | (version << 20))
        + struct.pack("<I", calibration_type)
        + struct.pack("<I", len(item) | 0x40000000)
        + item
    )


def test_calibration_events_are_read_as_calibration_events(written, data, tmp_path):
    """A calibration event (2028) wraps an array event; it is read into calibration_events."""
    raw = written.read_bytes()
    item = _array_event_item(raw)
    # Pedestal (type 1) and dark (type 0) runs, each wrapping the same array event.
    extra = _calibration_block(1, 0, item) + _calibration_block(0, 0, item)
    path = tmp_path / "with_calibration.simtel"
    path.write_bytes(raw + extra)

    result = eventio.read(path)
    assert result["skipped"] == {}
    assert result["unsupported"] == {}
    assert [e["event_id"] for e in result["events"]] == [1]  # unchanged by the calibration events
    assert [c["calibration_type"] for c in result["calibration_events"]] == [1, 0]
    assert [c["calibration_name"] for c in result["calibration_events"]] == ["pedestal", "dark"]

    pedestal = result["calibration_events"][0]
    reference = data["events"][0]
    assert pedestal["event_id"] == reference["event_id"] == 1
    assert pedestal["mc"] is None
    np.testing.assert_allclose(
        pedestal["central"]["trigger_times"], reference["central"]["trigger_times"]
    )
    for telescope in (1, 2):
        tel = pedestal["telescopes"][telescope]
        np.testing.assert_array_equal(
            tel["adc_samples"]["samples"],
            reference["telescopes"][telescope]["adc_samples"]["samples"],
        )
        assert tel["adc_sums"] is None
        assert tel["header"]["start_readout"] == START_BIN[telescope]


def test_calibration_event_with_unsupported_version_is_rejected(written, tmp_path):
    raw = written.read_bytes()
    bad = tmp_path / "bad_version.simtel"
    bad.write_bytes(raw + _calibration_block(1, 1, _array_event_item(raw)))
    with pytest.raises(RuntimeError, match="2028"):
        eventio.read(bad)
    skipped = eventio.read(bad, skip_unsupported=True)
    assert skipped["calibration_events"] == []
    assert skipped["unsupported"] == {(2028, 1): 1}


def test_not_an_eventio_file_is_rejected(tmp_path):
    path = tmp_path / "garbage.simtel"
    path.write_bytes(b"not an EventIO file at all")
    with pytest.raises(RuntimeError, match="EventIO"):
        eventio.read(path)


def test_missing_file_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="cannot open"):
        eventio.read(tmp_path / "missing.simtel")


def test_pyeventio_cross_check(written, data):
    """Optional: the same file read with pyeventio's SimTelFile (external reference)."""
    eventio_ref = pytest.importorskip("eventio")
    with eventio_ref.SimTelFile(str(written)) as sf:
        events = list(sf)
        cameras = {t: dict(d)["camera_settings"] for t, d in sf.telescope_descriptions.items()}
    assert [event["event_id"] for event in events] == [1]  # event 2 has no triggered telescope
    first = events[0]
    for telescope in (1, 2):
        np.testing.assert_allclose(
            cameras[telescope]["pixel_x"], data["telescopes"][telescope]["camera"]["pixel_x"]
        )
        np.testing.assert_array_equal(
            first["telescope_events"][telescope]["adc_samples"],
            data["events"][0]["telescopes"][telescope]["adc_samples"]["samples"],
        )


def test_rotated_camera_written_in_hessio_layout(tmp_path, model):
    """pixel_rotation rho: positions rotated by -rho, cam_rot = rho, hexagon code 3, version 5."""
    rho = 0.19011871541974232  # value of a reference EventIO camera file
    rotated = copy.deepcopy(model)
    rotated["camera"]["pixels"]["rotation"] = rho
    path = tmp_path / "rotated.simtel"
    config = {
        "telescopes": [{"telescope": 1, "x": 0.0, "y": 0.0, "z": 0.0}],
        "groups": [{"telescopes": [1], "multiplicity": 1, "window": 20.0, "hard_stereo": False}],
        "pointing_azimuth": 0.0,
        "pointing_zenith": 0.0,
    }
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(1, 0, "", "", config)
        writer.write_telescope(rotated, 1, FOCAL_LENGTH)
    finally:
        writer.close()
    camera = eventio.read(path)["telescopes"][1]["camera"]
    x = np.asarray(model["camera"]["pixels"]["layout"]["x"])
    y = np.asarray(model["camera"]["pixels"]["layout"]["y"])
    np.testing.assert_allclose(camera["pixel_x"], np.cos(rho) * x + np.sin(rho) * y, atol=1e-6)
    np.testing.assert_allclose(camera["pixel_y"], -np.sin(rho) * x + np.cos(rho) * y, atol=1e-6)
    assert camera["camera_rotation"] == pytest.approx(rho, abs=1e-7)
    assert camera["effective_focal_length"] == pytest.approx(FOCAL_LENGTH)
    assert np.all(camera["pixel_shape"] == 3)


def _write_telescope(path, model, focal_length):
    """One telescope description (run header and camera settings) with the given focal length."""
    config = {
        "telescopes": [{"telescope": 1, "x": 0.0, "y": 0.0, "z": 0.0}],
        "groups": [{"telescopes": [1], "multiplicity": 1, "window": 20.0, "hard_stereo": False}],
        "pointing_azimuth": 0.0,
        "pointing_zenith": 0.0,
    }
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(1, 0, "", "", config)
        writer.write_telescope(model, 1, focal_length)
    finally:
        writer.close()
    return eventio.read(path)["telescopes"][1]["camera"]


def test_focal_lengths_from_the_optics_section(tmp_path, model):
    """flen and eff_flen come from optics; an unknown effective focal length (0) is written as the
    focal length; a given focal length is optional and must agree with optics."""
    optics = {"focal_length": 28.0, "effective_focal_length": 29.237}
    camera = _write_telescope(tmp_path / "optics.simtel", {**model, "optics": optics}, None)
    assert camera["focal_length"] == pytest.approx(28.0)
    assert camera["effective_focal_length"] == pytest.approx(29.237, abs=1e-6)

    camera = _write_telescope(tmp_path / "agree.simtel", {**model, "optics": optics}, 28.0)
    assert camera["effective_focal_length"] == pytest.approx(29.237, abs=1e-6)

    unknown = {"focal_length": 28.0, "effective_focal_length": 0.0}
    camera = _write_telescope(tmp_path / "unknown.simtel", {**model, "optics": unknown}, None)
    assert camera["effective_focal_length"] == pytest.approx(28.0)


def test_focal_length_disagreeing_with_optics_is_rejected(tmp_path, model):
    optics = {**model, "optics": {"focal_length": 28.0, "effective_focal_length": 29.237}}
    with pytest.raises(ValueError, match="disagrees"):
        _write_telescope(tmp_path / "bad.simtel", optics, 27.0)


def test_focal_length_is_required_without_optics(tmp_path, model):
    with pytest.raises(ValueError, match="give the focal length"):
        _write_telescope(tmp_path / "none.simtel", model, None)


MC_SHOWER = {
    "shower": 7,
    "primary_id": 0,
    "energy_gev": 1.5,
    "azimuth_rad": 0.25,
    "altitude_rad": 1.2,
    "first_interaction_m": 2.5e4,
    "core_x_m": 100.0,
    "core_y_m": -200.0,
}
MC_NPE = [30, 11]
MC_PHOTONS = [1200.0, 450.0]
MC_PHOTONS_QE = [30.0, 11.0]


@pytest.fixture
def written_with_mc(tmp_path_factory, model):
    """The fixture run with the MC truth of its first event (shower, photo-electron sums)."""
    path = tmp_path_factory.mktemp("eventio_mc") / "instrument_output_mc.simtel"
    return _write_with_mc(path, model, MC_SHOWER)


def _write_with_mc(path, model, shower):
    config = _config()
    lit = [
        {
            "telescope": t,
            "triggered": True,
            "trigger_bits": 2,
            "trigger_time": TRIGGER_TIMES[t],
            "time_origin": 0.0,
            "delay": 0.0,
        }
        for t in (1, 2)
    ]
    readouts = [
        {
            "telescope": t,
            "local_count": 0,
            "start_bin": START_BIN[t],
            "readout_time": 5.0,
            "relative_trigger_time": TRIGGER_TIMES[t] - 5.0,
            "samples": _samples(t),
        }
        for t in (1, 2)
    ]
    mc = {
        "shower": shower,
        "telescopes": [1, 2],
        "npe": MC_NPE,
        "photons": MC_PHOTONS,
        "photons_atm_qe": MC_PHOTONS_QE,
    }
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "test-target", "test-observer", config)
        writer.write_telescope(model, 1, FOCAL_LENGTH)
        writer.write_telescope(model, 2, FOCAL_LENGTH)
        writer.write_event(1, config, lit, readouts, mc)
    finally:
        writer.close()
    return path


def test_mc_truth_is_written_and_read_back(written_with_mc):
    data = eventio.read(written_with_mc)
    mc = data["events"][0]["mc"]
    assert mc is not None
    np.testing.assert_array_equal(mc["pe_sum"]["num_pe"], MC_NPE)
    np.testing.assert_allclose(mc["pe_sum"]["photons"], MC_PHOTONS, rtol=1e-6)
    np.testing.assert_allclose(mc["pe_sum"]["photons_atm_qe"], MC_PHOTONS_QE, rtol=1e-6)


def _top_level_bodies(path, object_type):
    """Bodies of the top-level EventIO objects of a type (little-endian, as the writer)."""
    data = path.read_bytes()
    bodies, at = [], 0
    while at < len(data):
        sync, type_word, _ident, length = struct.unpack_from("<IIII", data, at)
        assert sync == 0xD41F8A37
        at += 16
        if length & (1 << 31):  # extended length
            (extension,) = struct.unpack_from("<I", data, at)
            at += 4
            length = (length & 0x3FFFFFFF) | ((extension & 0xFFF) << 30)
        else:
            length &= 0x3FFFFFFF
        if type_word & 0xFFFF == object_type:
            bodies.append(data[at : at + length])
        at += length
    return bodies


def test_unknown_first_interaction_height_is_written_as_nan(tmp_path, model):
    """A stream without first_interaction_m (CORSIKA 8) gives MC truth with the height None,
    written as NaN in the MC shower (2020), ctapipe's value for an unknown height."""
    known = _top_level_bodies(_write_with_mc(tmp_path / "known.simtel", model, MC_SHOWER), 2020)
    unknown = _write_with_mc(
        tmp_path / "unknown.simtel", model, {**MC_SHOWER, "first_interaction_m": None}
    )
    (body,) = _top_level_bodies(unknown, 2020)
    assert struct.unpack_from("<f", known[0], 20)[0] == pytest.approx(2.5e4)
    assert math.isnan(struct.unpack_from("<f", body, 20)[0])
    np.testing.assert_array_equal(
        eventio.read(unknown)["events"][0]["mc"]["pe_sum"]["num_pe"], MC_NPE
    )
    without_key = {key: value for key, value in MC_SHOWER.items() if key != "first_interaction_m"}
    with pytest.raises(ValueError, match="first_interaction_m"):
        _write_with_mc(tmp_path / "missing.simtel", model, without_key)


def test_pyeventio_reads_mc_event_as_data_event_with_pe_sums(written_with_mc):
    """The external reader classifies the event by its shower block and returns the sums."""
    eventio_ref = pytest.importorskip("eventio")
    with eventio_ref.SimTelFile(str(written_with_mc)) as sf:
        events = list(sf)
    assert events[0]["type"] == "data"
    sums = events[0]["photoelectron_sums"]
    np.testing.assert_array_equal(sums["n_pe"], MC_NPE)
    np.testing.assert_allclose(sums["photons"], MC_PHOTONS, rtol=1e-6)
    np.testing.assert_allclose(sums["photons_atm_qe"], MC_PHOTONS_QE, rtol=1e-6)


def test_curved_tilted_camera_settings_round_trip(tmp_path, model):
    """A camera with a curved focal surface and tilted pixels: the settings carry the flags, the
    pixel heights and the normal slopes, and the reader returns them."""
    curved = json.loads(json.dumps(model))
    n = len(curved["camera"]["pixels"]["layout"]["x"])
    curved["camera"]["pixels"]["layout"]["z"] = [0.01 * (i + 1) for i in range(n)]
    nz = math.sqrt(1.0 - 0.1 * 0.1)  # unit normals: (0.1, 0, nz)
    curved["camera"]["pixels"]["layout"]["nz"] = [nz] * n
    curved["camera"]["pixels"]["layout"]["nx"] = [0.1] * n
    curved["camera"]["pixels"]["layout"]["ny"] = [0.0] * n
    path = tmp_path / "curved.simtel"
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "t", "o", _config())
        writer.write_telescope(curved, 1, FOCAL_LENGTH)
    finally:
        writer.close()
    camera = eventio.read(path)["telescopes"][1]["camera"]
    assert camera["curved_surface"] == 1
    assert camera["pixels_parallel"] == 0
    np.testing.assert_allclose(
        camera["pixel_z"], curved["camera"]["pixels"]["layout"]["z"], rtol=1e-6
    )
    np.testing.assert_allclose(camera["pixel_nx"], [0.1 / nz] * n, rtol=1e-6)


# Golden baseline of the camera settings written for the two mirror classes, recorded from the
# current writer. The mirror class itself (stream: 1 single mirror, 2 dual mirror, with the camera
# rotation) is not part of the camera model; the camera block is written from the pixel positions,
# the normals and pixel_rotation, so the inputs below are the camera-side inputs of each class.
# Seven pixels at asymmetric positions, so that x, y and the sign of the rotation all matter.
GOLDEN_X = [0.0, 0.11, -0.07, 0.23, 0.04, -0.19, 0.15]
GOLDEN_Y = [0.0, 0.05, 0.13, -0.09, 0.21, -0.02, -0.12]
GOLDEN_DUAL_ROTATION = 0.19011871541974232  # cam_rot of the dual-mirror camera (rad)
GOLDEN_DUAL_NORMAL_X = [0.0, 0.10, 0.0, -0.15, 0.0, 0.05, 0.0]
GOLDEN_DUAL_NORMAL_Y = [0.0, 0.0, -0.08, 0.0, 0.12, 0.0, 0.0]
# Pixel heights (m) of the dual-mirror camera: non-zero, so that the heights are written.
GOLDEN_DUAL_HEIGHT = [0.0, 0.021, -0.034, 0.047, 0.012, -0.008, 0.026]
# sha256 of the camera settings block (EventIO type 2002: sync tag, header and body) at focal
# length FOCAL_LENGTH, recorded with the writer before the T-frame change (obdeect main at
# 271317b); the dual-mirror value was re-recorded when the normal slopes were rotated with the
# pixel positions (the decoded slopes are checked independently in _assert_golden). Only this
# block depends on the pixel orientation; the other blocks of the file change with unrelated
# writer updates, so they are not part of the golden value.
GOLDEN_DUAL_SHA256 = "e380e7e1f6e21d7f3b9d4e40f12219a1f0ed2a972cf70098a22992c64d247d31"
GOLDEN_SINGLE_SHA256 = "8632fd17ec761314577cb2ae6ea84697cff0c516378da2ad14a9041a22eb9c83"
# Decoded values written for the dual-mirror camera (pixel_x, pixel_y in m) at pixels 1, 3 and 5.
GOLDEN_DUAL_PIXEL_X = {1: 0.1174667701125145, 3: 0.2088480293750763, 5: -0.19035604596138}
GOLDEN_DUAL_PIXEL_Y = {1: 0.02831178903579712, 3: -0.1318427175283432, 5: 0.01626570336520672}


def _golden_camera(model, rotation, normal_x, normal_y, height=None):
    camera = json.loads(json.dumps(model))
    pixels = camera["camera"]["pixels"]
    pixels["rotation"] = rotation
    layout = pixels["layout"]
    layout["x"] = GOLDEN_X
    layout["y"] = GOLDEN_Y
    layout["z"] = list(height) if height is not None else [0.0] * N_PIXELS
    layout["nx"] = normal_x
    layout["ny"] = normal_y
    layout["nz"] = [math.sqrt(1.0 - a * a - b * b) for a, b in zip(normal_x, normal_y)]
    return camera


def _write_golden(path, camera):
    config = {
        "telescopes": [{"telescope": 1, "x": 0.0, "y": 0.0, "z": 0.0}],
        "groups": [{"telescopes": [1], "multiplicity": 1, "window": 20.0, "hard_stereo": False}],
        "pointing_azimuth": 0.0,
        "pointing_zenith": 0.0,
    }
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_run(11, 1700000000, "golden", "golden-observer", config)
        writer.write_telescope(camera, 1, FOCAL_LENGTH)
    finally:
        writer.close()
    return path


def _camera_settings_sha256(path):
    """sha256 of the raw camera settings block (type 2002) of a file with one telescope."""
    data = path.read_bytes()
    blocks = []
    pos = 0
    while pos < len(data):
        assert data[pos : pos + 4] == struct.pack("<I", 0xD41F8A37), f"no sync tag at byte {pos}"
        type_version, _, length = struct.unpack_from("<III", data, pos + 4)
        assert not length & (1 << 31), "extended length is not expected here"
        end = pos + 16 + (length & 0x3FFFFFFF)
        if type_version & 0xFFFF == 2002:
            blocks.append(data[pos:end])
        pos = end
    assert len(blocks) == 1
    return hashlib.sha256(blocks[0]).hexdigest()


def _assert_golden(path, camera_in, expected_sha256):
    """Decoded values first (a moved pixel is named here), then the hash of the camera block."""
    rotation = camera_in["camera"]["pixels"]["rotation"]
    camera = eventio.read(path)["telescopes"][1]["camera"]
    x = np.asarray(camera_in["camera"]["pixels"]["layout"]["x"])
    y = np.asarray(camera_in["camera"]["pixels"]["layout"]["y"])
    c, s = np.cos(rotation), np.sin(rotation)
    np.testing.assert_allclose(camera["pixel_x"], c * x + s * y, atol=1e-6)
    np.testing.assert_allclose(camera["pixel_y"], -s * x + c * y, atol=1e-6)
    assert camera["camera_rotation"] == pytest.approx(rotation, abs=1e-7)
    assert camera["n_pixels"] == N_PIXELS
    assert np.all(camera["pixel_shape"] == 3)
    assert camera["n_mirrors"] == 0
    if camera["pixels_parallel"] == 0:
        # Tilted pixels: the normal slopes are in the same rotated file frame as the positions.
        nx = np.asarray(camera_in["camera"]["pixels"]["layout"]["nx"])
        ny = np.asarray(camera_in["camera"]["pixels"]["layout"]["ny"])
        nz = np.asarray(camera_in["camera"]["pixels"]["layout"]["nz"])
        np.testing.assert_allclose(camera["pixel_nx"], (c * nx + s * ny) / nz, atol=1e-6)
        np.testing.assert_allclose(camera["pixel_ny"], (-s * nx + c * ny) / nz, atol=1e-6)
    assert _camera_settings_sha256(path) == expected_sha256


def test_dual_mirror_camera_eventio_is_golden(tmp_path, model):
    """Dual-mirror camera: cam_rot and rotated positions at asymmetric pixels, tilted normals."""
    camera_in = _golden_camera(
        model,
        GOLDEN_DUAL_ROTATION,
        GOLDEN_DUAL_NORMAL_X,
        GOLDEN_DUAL_NORMAL_Y,
        GOLDEN_DUAL_HEIGHT,
    )
    path = _write_golden(tmp_path / "dual_mirror.simtel", camera_in)
    camera = eventio.read(path)["telescopes"][1]["camera"]
    np.testing.assert_allclose(camera["pixel_z"], GOLDEN_DUAL_HEIGHT, atol=1e-6)
    for pixel, value in GOLDEN_DUAL_PIXEL_X.items():
        assert camera["pixel_x"][pixel] == pytest.approx(value, abs=1e-6), f"pixel_x[{pixel}]"
    for pixel, value in GOLDEN_DUAL_PIXEL_Y.items():
        assert camera["pixel_y"][pixel] == pytest.approx(value, abs=1e-6), f"pixel_y[{pixel}]"
    assert camera["camera_rotation"] == pytest.approx(GOLDEN_DUAL_ROTATION, abs=1e-6)
    _assert_golden(path, camera_in, GOLDEN_DUAL_SHA256)


def _t_frame(camera, mirror_class):
    """The model as the telescope-aligned (T) frame gives it: for mirror class 2, the 180 deg
    rotation about x of the sim_telarray model (y, z, ny, nz and pixel_rotation negated; nx is
    kept); mirror class 1 is the same in both frames."""
    twin = json.loads(json.dumps(camera))
    pixels = twin["camera"]["pixels"]
    source = camera["camera"]["pixels"]
    if mirror_class == 2:
        pixels["rotation"] = -source["rotation"]
        for column in ("y", "z", "ny", "nz"):
            pixels["layout"][column] = [-v for v in source["layout"][column]]
    pixels["frame"] = "T"
    pixels["mirror_class"] = mirror_class
    return twin


def test_t_frame_twin_of_dual_mirror_camera_is_golden(tmp_path, model):
    """The T-frame twin of the dual-mirror golden model writes the same bytes."""
    camera_in = _golden_camera(
        model,
        GOLDEN_DUAL_ROTATION,
        GOLDEN_DUAL_NORMAL_X,
        GOLDEN_DUAL_NORMAL_Y,
        GOLDEN_DUAL_HEIGHT,
    )
    twin = _t_frame(camera_in, 2)
    assert twin["camera"]["pixels"]["rotation"] == -GOLDEN_DUAL_ROTATION
    assert twin["camera"]["pixels"]["layout"]["y"][1] == -GOLDEN_Y[1]
    path = _write_golden(tmp_path / "dual_mirror_t.simtel", twin)
    assert _camera_settings_sha256(path) == GOLDEN_DUAL_SHA256


def test_t_frame_single_mirror_camera_is_golden(tmp_path, model):
    """Mirror class 1 in the T frame is already in the sim_telarray orientation: no change."""
    camera_in = _golden_camera(model, 0.0, [0.0] * N_PIXELS, [0.0] * N_PIXELS)
    path = _write_golden(tmp_path / "single_mirror_t.simtel", _t_frame(camera_in, 1))
    assert _camera_settings_sha256(path) == GOLDEN_SINGLE_SHA256


def test_single_mirror_camera_eventio_is_golden(tmp_path, model):
    """Single-mirror camera: no rotation, parallel pixels, the same asymmetric positions."""
    camera_in = _golden_camera(model, 0.0, [0.0] * N_PIXELS, [0.0] * N_PIXELS)
    path = _write_golden(tmp_path / "single_mirror.simtel", camera_in)
    camera = eventio.read(path)["telescopes"][1]["camera"]
    assert camera["camera_rotation"] == 0.0
    assert camera["pixels_parallel"] == 1
    np.testing.assert_allclose(camera["pixel_x"], GOLDEN_X, atol=1e-6)
    np.testing.assert_allclose(camera["pixel_y"], GOLDEN_Y, atol=1e-6)
    _assert_golden(path, camera_in, GOLDEN_SINGLE_SHA256)


def test_write_blob_writes_the_block_verbatim(tmp_path):
    """write_blob writes a raw EventIO block unchanged; another type or id is rejected."""
    block = struct.pack("<I", 0xD41F8A37) + struct.pack("<III", 1212, 7, 8) + b"USER HOS"
    path = tmp_path / "blob.simtel"
    writer = _core.EventioWriter(str(path))
    try:
        writer.write_blob(1212, 7, block)
        with pytest.raises(ValueError, match="not an EventIO block of that type"):
            writer.write_blob(1216, 7, block)
        with pytest.raises(ValueError, match="not an EventIO block of that type"):
            writer.write_blob(1212, 8, block)
    finally:
        writer.close()
    assert path.read_bytes() == block


@pytest.mark.parametrize(
    ("block", "message"),
    [
        # body shorter than the length word says
        (
            struct.pack("<I", 0xD41F8A37) + struct.pack("<III", 1212, 7, 8) + b"USER",
            "does not match",
        ),
        # body longer than the length word says
        (
            struct.pack("<I", 0xD41F8A37) + struct.pack("<III", 1212, 7, 8) + b"USER HOS!!!!",
            "does not match",
        ),
        # extended-length flag set in the length word, but the extension is missing
        (
            struct.pack("<I", 0xD41F8A37) + struct.pack("<III", 1212 | 0x20000, 7, 0x80000008),
            "invalid EventIO block",
        ),
        # too short to hold a sync tag and a header
        (struct.pack("<I", 0xD41F8A37), "invalid EventIO block"),
    ],
)
def test_write_blob_rejects_a_block_whose_length_does_not_match(tmp_path, block, message):
    """write_blob checks the declared length (also the extended form) against the data."""
    path = tmp_path / "bad.simtel"
    writer = _core.EventioWriter(str(path))
    try:
        with pytest.raises(ValueError, match=message):
            writer.write_blob(1212, 7, block)
    finally:
        writer.close()
    assert path.read_bytes() == b""
