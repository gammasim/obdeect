"""Independent checks of the EventIO files written by ``obdeect camera run --eventio``.

Each file is read with pyeventio's ``SimTelFile`` (sim_telarray's reader, an external reference)
and with a raw block parser that follows the EventIO framing. The expected values are computed in
numpy from the photon stream and the quantum-efficiency table of the camera model, not from the
writer's own output. pyeventio is required: the tests fail instead of skipping when it is missing
and OBDEECT_REQUIRE_TOOLS=1 is set.
"""

import copy
import json
import math
import os
import struct
import subprocess
from types import SimpleNamespace

import numpy as np
import obdeect.stream as obdeect_stream
import pytest
from conftest import use_majority
from obdeect.camera import cli
from obdeect.stream.cli import find_program

SYNC = b"\x37\x8a\x1f\xd4"  # EventIO sync tag, little-endian 0xD41F8A37
SUBOBJECTS_FLAG = 0x40000000
EXTENDED_FLAG = 0x80000000
MC_SHOWER_TYPE = 2020
MC_EVENT_TYPE = 2021
MC_PE_SUM_TYPE = 2026
MC_RUN_HEADER_TYPE = 2001
ARRAY_EVENT_TYPE = 2010
CENTRAL_EVENT_TYPE = 2009

RADIUS_OF_PIXEL_CENTRE = 0.02  # m; pixel centres of the test camera are 0.05 m apart
BACK_PIXEL = 3
# Photon direction (cx, cy, cz) of a photon at the centre of BACK_PIXEL: cos to its normal
# (-0.6, 0, 0.8) is 0.9 * (-0.6) + 0.4359 * 0.8 < 0. Other photons travel along the camera axis.
BACK_DIRECTION = (0.9, 0.0, math.sqrt(1.0 - 0.81))
AXIS_DIRECTION = (0.0, 0.0, 1.0)


def _pyeventio():
    try:
        import eventio
    except ImportError:
        if os.environ.get("OBDEECT_REQUIRE_TOOLS") == "1":
            raise
        pytest.skip("pyeventio is not installed")
    return eventio


def _header(data, pos):
    """Item header at pos (after any sync tag): type, version, id, payload start and length."""
    type_version, item_id, length_word = struct.unpack_from("<III", data, pos)
    size = 16 if length_word & EXTENDED_FLAG else 12
    length = length_word & 0x3FFFFFFF
    if size == 16:
        length |= struct.unpack_from("<I", data, pos + 12)[0] << 30
    return {
        "type": type_version & 0xFFFF,
        "version": type_version >> 20,
        "id": item_id,
        "start": pos + size,
        "end": pos + size + length,
        "subobjects": bool(length_word & SUBOBJECTS_FLAG),
    }


def _top_level_blocks(data):
    """Top-level blocks of a file: (header, payload bytes) for each sync-tagged block."""
    blocks = []
    pos = 0
    while pos < len(data):
        assert data[pos : pos + 4] == SYNC, f"no sync tag at byte {pos}"
        header = _header(data, pos + 4)
        blocks.append((header, data[header["start"] : header["end"]]))
        pos = header["end"]
    return blocks


def _sub_items(payload):
    """Sub-items of a container payload as a tree: (header, children) per item."""
    items = []
    pos = 0
    while pos < len(payload):
        header = _header(payload, pos)
        children = (
            _sub_items(payload[header["start"] : header["end"]]) if header["subobjects"] else []
        )
        items.append((header, children))
        pos = header["end"]
    return items


def _flatten(items):
    """Depth-first (type, version, id, payload length) of sub-items and their children."""
    flat = []
    for header, children in items:
        flat.append((
            header["type"],
            header["version"],
            header["id"],
            header["end"] - header["start"],
        ))
        flat.extend(_flatten(children))
    return flat


def _count(blocks, item_type):
    return sum(1 for header, _ in blocks if header["type"] == item_type)


@pytest.fixture
def oracle_model(model):
    """The fixture camera with two non-nominal pixels: pixel 1 is disabled, and pixel 3 has a
    tilted normal (nx, nz) = (-0.6, 0.8). Photons at its centre travel along BACK_DIRECTION, so
    they arrive from behind its surface (cos < 0)."""
    model["camera"]["pixels"]["layout"]["enabled"][1] = 0
    model["camera"]["pixels"]["layout"]["nx"][3] = -0.6
    model["camera"]["pixels"]["layout"]["nz"][3] = 0.8
    return model


# Photons of one telescope of one array event: (x, y, wavelength nm, weight). Positions are
# pixel centres (pixel index in the comments) or a gap outside the camera (x = 5 m).
EVENT_1_TELESCOPE_1 = [
    (0, 350.0, 1500.0),  # pixel 0, QE in the lower linear segment
    (0, 400.0, 2001.0),  # pixel 0, QE at the node
    (0, 500.0, 3.0),  # pixel 0, QE between the nodes 400 and 600 nm
    ("gap", 400.0, 7.0),  # gap
    (1, 450.0, 11.0),  # disabled pixel 1
    (3, 400.0, 13.0),  # pixel 3 seen from behind (normal along the x axis)
    (0, 650.0, 40.0),  # pixel 0, beyond the QE table (QE 0)
]
EVENT_1_TELESCOPE_2 = [  # array event 2: the reuse of shower 1, telescope 2
    (0, 400.0, 2000.0),
    (0, 450.0, 1.0),
    ("gap", 600.0, 9.0),
]
EVENT_2_TELESCOPE_1 = [(0, 300.0, 2000.0), (0, 400.0, 500.0)]  # array event 3, shower 2

# Array events of the run in array-event-number order (ids 1, 2, 3): (stream event number, reuse
# index, telescope, photons). Event 1 and its reuse (array event 2) share one shower; the energies
# are in GeV in the stream.
ARRAY_EVENTS = [
    (1, 0, 1, EVENT_1_TELESCOPE_1),
    (1, 1, 2, EVENT_1_TELESCOPE_2),
    (2, 0, 1, EVENT_2_TELESCOPE_1),
]
SHOWER_ENERGY_GEV = {1: 2.5, 2: 10.0}
SHOWER_CORES_M = {1: ([3.0, 5.0], [-4.0, 6.0]), 2: ([1.0, 7.0], [2.0, -3.0])}  # one per reuse


def total_weight(points):
    return float(sum(p[2] for p in points))


def _positions(model, points):
    """Camera-frame positions (m) of photon points: pixel index or 'gap'."""
    xy = []
    for where, _, _ in points:
        if where == "gap":
            xy.append((5.0, 0.0))
        else:
            xy.append((
                model["camera"]["pixels"]["layout"]["x"][where],
                model["camera"]["pixels"]["layout"]["y"][where],
            ))
    return np.array(xy, dtype=np.float32)


def _direction(where):
    return BACK_DIRECTION if where == BACK_PIXEL else AXIS_DIRECTION


def _columns(model, points):
    xy = _positions(model, points)
    directions = np.array([_direction(p[0]) for p in points], np.float32)
    return {
        "x": xy[:, 0],
        "y": xy[:, 1],
        "cx": directions[:, 0],
        "cy": directions[:, 1],
        "cz": directions[:, 2],
        "t": np.zeros(len(points), np.float32),
        "w": np.array([p[2] for p in points], np.float32),
        "wavelength": np.array([p[1] for p in points], np.float32),
    }


def _write_stream(path, model):
    """Two showers: shower 1 has array events 1 (telescope 1) and 2 (reuse index 1, telescope 2);
    shower 2 has array event 3 (telescope 1). Telescope 2 sits 100 m east of telescope 1."""
    zenith = {"zenith_rad": math.radians(20.0), "azimuth_rad": 0.5, "array_rotation_rad": 0.0}
    run = {
        "run_number": 7,
        "telescope_pointing_zenith_rad": math.radians(20.0),
        "telescope_pointing_azimuth_rad": 1.0,
    }

    def shower_values(stream_event):
        cores_x, cores_y = SHOWER_CORES_M[stream_event]
        return {
            "primary_id": 14,
            "energy_gev": SHOWER_ENERGY_GEV[stream_event],
            "first_interaction_m": 9000.0,
            "core_x_m": np.array(cores_x),
            "core_y_m": np.array(cores_y),
        }

    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write("run", run)
        writer.write("event", {"event_number": 1, **zenith, **shower_values(1)})
        writer.write(
            "telescope",
            {"telescope_id": 1, "frame": "camera", "x_m": 0.0, "y_m": 0.0, "z_m": 0.0},
        )
        writer.write_photons(1, "camera", 0, _columns(model, EVENT_1_TELESCOPE_1))
        writer.write(
            "telescope_end",
            {
                "telescope_id": 1,
                "photons": total_weight(EVENT_1_TELESCOPE_1),
                "photons_fiducial": 2.0 * total_weight(EVENT_1_TELESCOPE_1),
            },
        )
        writer.write("event_end", {})
        writer.write("event", {"event_number": 1, **zenith, **shower_values(1)})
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
        writer.write_photons(2, "camera", 0, _columns(model, EVENT_1_TELESCOPE_2))
        writer.write(
            "telescope_end",
            {
                "telescope_id": 2,
                "photons": total_weight(EVENT_1_TELESCOPE_2),
                "photons_fiducial": 2.0 * total_weight(EVENT_1_TELESCOPE_2),
            },
        )
        writer.write("event_end", {})
        writer.write("event", {"event_number": 2, **zenith, **shower_values(2)})
        writer.write(
            "telescope",
            {"telescope_id": 1, "frame": "camera", "x_m": 0.0, "y_m": 0.0, "z_m": 0.0},
        )
        writer.write_photons(1, "camera", 0, _columns(model, EVENT_2_TELESCOPE_1))
        writer.write(
            "telescope_end",
            {
                "telescope_id": 1,
                "photons": total_weight(EVENT_2_TELESCOPE_1),
                "photons_fiducial": 2.0 * total_weight(EVENT_2_TELESCOPE_1),
            },
        )
        writer.write("event_end", {})
        writer.write("run_end", {})


def _run_camera(directory, model):
    """Run ``obdeect camera run --eventio`` for the stream above with the camera model."""
    model_file = directory / "camera.json"
    model_file.write_text(json.dumps(model), encoding="utf-8")
    stream = directory / "events.pst"
    _write_stream(stream, model)
    npz = directory / "out.npz"
    simtel = directory / "out.simtel"
    assert (
        cli.run([
            str(model_file),
            str(stream),
            "--seed",
            "5",
            "--output",
            str(npz),
            "--eventio",
            str(simtel),
            "--focal-length",
            "28",
        ])
        == 0
    )
    with np.load(npz) as data:
        rows = {key: data[key] for key in data.files}
    return SimpleNamespace(simtel=simtel, npz=rows, model=model)


@pytest.fixture
def run_output(tmp_path_factory, oracle_model):
    """Output of ``obdeect camera run --eventio`` for the stream above (npz and EventIO)."""
    return _run_camera(tmp_path_factory.mktemp("eventio_independent"), oracle_model)


@pytest.fixture
def filtered_run_output(tmp_path_factory, oracle_model, camera_filter):
    """The run of the oracle camera with a 2-D camera filter (photons_atm_qe applies its cover)."""
    model = copy.deepcopy(oracle_model)
    model["camera"]["entrance"]["window"] = {
        "type": "filter",
        "filter": {**camera_filter, "angle": "pixel_normal"},
    }
    return _run_camera(tmp_path_factory.mktemp("eventio_filter"), model)


@pytest.fixture
def sim_telarray_file(run_output):
    """The EventIO file read with pyeventio: run header, events and their MC truth."""
    eventio = _pyeventio()
    with eventio.SimTelFile(str(run_output.simtel), skip_non_triggered=False) as sf:
        events = list(sf)
        run_headers = list(sf.mc_run_headers)
        descriptions = {
            telescope: dict(desc) for telescope, desc in sf.telescope_descriptions.items()
        }
    return SimpleNamespace(events=events, run_headers=run_headers, descriptions=descriptions)


def _qe(model, wavelength):
    """Quantum efficiency of the model table: linear between the nodes, zero outside."""
    table = model["camera"]["photodetector"]["detection_efficiency"]
    x = np.asarray(table["x"], float)
    y = np.asarray(table["y"], float)
    inside = (wavelength >= x[0]) & (wavelength <= x[-1])
    return np.where(inside, np.interp(wavelength, x, y), 0.0)


def _cover(model, wavelength):
    """Angle-independent filter cover (numpy): the maximum over the incidence angle of the filter
    table at each wavelength node, linear in wavelength and held at the edges. One without a
    filter."""
    window = model["camera"]["entrance"]["window"]
    table = None if window is None else window.get("filter")
    if table is None:
        return np.ones_like(wavelength, dtype=float)
    v = np.asarray(table["v"], float)
    values = np.asarray(table["values"], float).reshape(len(table["u"]), v.size)
    return np.interp(wavelength, v, values.max(axis=0))


def _qe_weight(model, wavelength):
    """photons_atm_qe weight (numpy): QE x filter cover x collection efficiency x camera
    transmission (the model defaults to 1 for the transmission)."""
    detection = model["camera"]["photodetector"]
    transmission = model["camera"]["entrance"]["transmission"]
    return (
        _qe(model, wavelength)
        * _cover(model, wavelength)
        * detection["collection_efficiency"]
        * transmission
    )


def _categories(model, points):
    """Loss categories of photons (numpy): masks and weight sums of gap, disabled pixel, behind
    the pixel surface (cos <= 0) and accepted photons (in an enabled pixel, facing it)."""
    xy = _positions(model, points)
    centres = np.column_stack([
        model["camera"]["pixels"]["layout"]["x"],
        model["camera"]["pixels"]["layout"]["y"],
    ]).astype(np.float32)
    distance = np.hypot(xy[:, None, 0] - centres[None, :, 0], xy[:, None, 1] - centres[None, :, 1])
    hit = np.where(distance.min(axis=1) <= RADIUS_OF_PIXEL_CENTRE, distance.argmin(axis=1), -1)
    weights = np.array([p[2] for p in points])
    disabled = np.array(model["camera"]["pixels"]["layout"]["enabled"])[np.maximum(hit, 0)] == 0
    directions = np.array([_direction(p[0]) for p in points])
    normals = np.column_stack([
        np.array(model["camera"]["pixels"]["layout"][key])[np.maximum(hit, 0)]
        for key in ("nx", "ny", "nz")
    ])
    cosine = np.sum(directions * normals, axis=1)
    masks = {
        "gap": hit < 0,
        "masked": (hit >= 0) & disabled,
        "back": (hit >= 0) & ~disabled & (cosine <= 0.0),
        "accepted": (hit >= 0) & ~disabled & (cosine > 0.0),
    }
    return {name: {"mask": mask, "weight": weights[mask].sum()} for name, mask in masks.items()}


def test_sim_telarray_run_header_has_showers_and_tev_range(sim_telarray_file):
    assert len(sim_telarray_file.run_headers) == 1
    header = sim_telarray_file.run_headers[0]
    assert header["n_showers"] == 2
    # Energies are GeV in the stream and TeV in the file: 2.5 GeV and 10 GeV.
    np.testing.assert_allclose(header["E_range"], [0.0025, 0.01], rtol=1e-6)


def test_shower_energies_are_in_tev_and_each_shower_has_one_block(run_output, sim_telarray_file):
    energies = [event["mc_shower"]["energy"] for event in sim_telarray_file.events]
    # Array events 1 and 2 share shower 1 (2.5 GeV), array event 3 is shower 2 (10 GeV); reuse 1
    # of shower 2 has no telescope event, only its MC blocks (event 201).
    np.testing.assert_allclose(energies, [0.0025, 0.0025, 0.01, 0.01], rtol=1e-6)
    blocks = _top_level_blocks(run_output.simtel.read_bytes())
    assert _count(blocks, MC_SHOWER_TYPE) == 2
    assert _count(blocks, MC_EVENT_TYPE) == 4
    assert _count(blocks, MC_PE_SUM_TYPE) == 3
    assert _count(blocks, MC_RUN_HEADER_TYPE) == 1
    assert _count(blocks, ARRAY_EVENT_TYPE) == 3


def test_reused_shower_is_its_own_array_event(sim_telarray_file):
    events = sim_telarray_file.events
    # Event numbers as sim_telarray writes them: 100 * shower + reuse index.
    assert [event["event_id"] for event in events] == [100, 101, 200, 201]
    mc = [event["mc_event"] for event in events]
    assert [m["event_id"] for m in mc] == [100, 101, 200, 201]
    assert [m["shower_num"] for m in mc] == [1, 1, 2, 2]
    # Shower core in m, hessio frame (-TELOFF): the reuse index selects the core (index 0 and 1 of
    # shower 1, stream cores (3, -4) and (5, 6) m; of shower 2 (1, 2) and (7, -3) m, the latter
    # with no telescope event).
    np.testing.assert_allclose([m["xcore"] for m in mc], [-3.0, -5.0, -1.0, -7.0], rtol=1e-6)
    np.testing.assert_allclose([m["ycore"] for m in mc], [4.0, -6.0, -2.0, 3.0], rtol=1e-6)


def test_camera_settings_read_by_sim_telarray(sim_telarray_file, oracle_model):
    for telescope in (1, 2):
        camera = sim_telarray_file.descriptions[telescope]["camera_settings"]
        assert camera["n_pixels"] == 7
        assert camera["focal_length"] == pytest.approx(28.0)
        assert camera["curved_surface"] == 0
        # Pixel 3 has a tilted normal, so the pixels are not parallel and the normals are written.
        assert camera["pixels_parallel"] == 0
        # sim_telarray stores the normal slope nx / nz (the hessio convention), not nx.
        expected_slope = np.zeros(7)
        expected_slope[BACK_PIXEL] = -0.6 / 0.8
        np.testing.assert_allclose(camera["nxpix"], expected_slope, atol=1e-6)
        np.testing.assert_allclose(
            camera["pixel_x"], oracle_model["camera"]["pixels"]["layout"]["x"], atol=1e-7
        )


def test_photons_atm_qe_is_the_sum_of_weight_times_qe(sim_telarray_file, oracle_model):
    """photons_atm_qe per telescope equals sum(w * QE(lambda) * cover(lambda)) over all photons of
    the telescope, computed from the stream; photons is the stream's photons_fiducial (2 x the
    weights in this stream) and photons_atm is zero. The oracle camera has no filter, so the cover
    is 1."""
    # The first three events are the array events; reuse 1 of shower 2 has only MC blocks.
    for event, (_, _, telescope, points) in zip(
        sim_telarray_file.events[:3], ARRAY_EVENTS, strict=True
    ):
        sums = event["photoelectron_sums"]
        index = [1, 2].index(telescope)
        weights = np.array([p[2] for p in points])
        wavelengths = np.array([p[1] for p in points])
        # The file stores float32; the writer computes in double, so the rounded oracle is exact.
        expected_photons = np.float32(2.0 * weights.sum())
        expected_qe = np.float32(np.sum(weights * _qe_weight(oracle_model, wavelengths)))
        assert sums["photons"][index] == expected_photons
        assert sums["photons_atm"][index] == 0.0
        assert sums["photons_atm_qe"][index] == expected_qe
        # The other telescope of the array event has no photons.
        assert sums["photons"][1 - index] == 0.0
        assert sums["photons_atm_qe"][1 - index] == 0.0


def test_photons_atm_qe_applies_the_filter_cover(filtered_run_output):
    """With a 2-D camera filter, photons_atm_qe applies the angle-independent cover (the maximum
    over the incidence angle) to the QE: sum(w * QE * cover) over the telescope's photons."""
    model = filtered_run_output.model
    with _pyeventio().SimTelFile(str(filtered_run_output.simtel), skip_non_triggered=False) as sf:
        events = list(sf)
    all_wavelengths = []
    for event, (_, _, telescope, points) in zip(events[:3], ARRAY_EVENTS, strict=True):
        sums = event["photoelectron_sums"]
        index = [1, 2].index(telescope)
        weights = np.array([p[2] for p in points])
        wavelengths = np.array([p[1] for p in points])
        all_wavelengths.append(wavelengths)
        expected_qe = np.sum(weights * _qe_weight(model, wavelengths))
        assert sums["photons"][index] == pytest.approx(2.0 * weights.sum(), rel=1e-6)
        assert sums["photons_atm_qe"][index] == pytest.approx(expected_qe, rel=1e-6)
    # The cover is below 1 at every photon wavelength, so the filter changes the sum.
    assert np.all(_cover(model, np.concatenate(all_wavelengths)) < 1.0)


def test_weight_in_equals_the_sum_of_its_loss_categories(run_output, oracle_model):
    rows = run_output.npz
    for stream_event, reuse, telescope, points in ARRAY_EVENTS:
        row = np.flatnonzero(
            (rows["event"] == stream_event)
            & (rows["reuse"] == reuse)
            & (rows["telescope"] == telescope)
        )
        assert row.size == 1
        i = row[0]
        categories = _categories(oracle_model, points)
        assert rows["weight_in"][i] == pytest.approx(total_weight(points), rel=1e-12)
        assert rows["weight_gap"][i] == pytest.approx(
            categories["gap"]["weight"], rel=1e-12, abs=1e-12
        )
        assert rows["weight_masked"][i] == pytest.approx(
            categories["masked"]["weight"], rel=1e-12, abs=1e-12
        )
        assert rows["weight_back"][i] == pytest.approx(
            categories["back"]["weight"], rel=1e-12, abs=1e-12
        )
        loss_categories = (
            rows["weight_gap"][i] + rows["weight_masked"][i] + rows["weight_back"][i]
        ) + categories["accepted"]["weight"]
        assert rows["weight_in"][i] == pytest.approx(loss_categories, rel=1e-12)


def test_photoelectrons_follow_the_accepted_photons(run_output, sim_telarray_file, oracle_model):
    """Each accepted photon gives Binomial(w, QE) photo-electrons; masked, gap and back-facing
    photons give none. The pe sum (sim_telarray) equals the primary pe of the npz; it is bounded by
    the accepted weight and lies within 5 sigma of sum(w * QE) over the accepted photons."""
    rows = run_output.npz
    for event, (stream_event, reuse, telescope, points) in zip(
        sim_telarray_file.events[:3], ARRAY_EVENTS, strict=True
    ):
        index = [1, 2].index(telescope)
        npe = int(event["photoelectron_sums"]["n_pe"][index])
        categories = _categories(oracle_model, points)
        accepted = categories["accepted"]["mask"]
        weights = np.array([p[2] for p in points])[accepted]
        probability = _qe(oracle_model, np.array([p[1] for p in points])[accepted])
        mean = np.sum(weights * probability)
        sigma = np.sqrt(np.sum(weights * probability * (1.0 - probability)))
        assert npe <= categories["accepted"]["weight"]
        assert abs(npe - mean) <= 5.0 * sigma
        row = np.flatnonzero(
            (rows["event"] == stream_event)
            & (rows["reuse"] == reuse)
            & (rows["telescope"] == telescope)
        )
        assert npe == rows["photoelectrons_primary"][row[0]]
        assert npe > 0


# Golden layout of the file of run_output: depth-first (type, version, id, payload bytes) of every
# top-level block and of the sub-items of the array-event containers.
# The pixel settings payload is the 60 bytes of v1 plus the reference pulse shapes: counts (1 and 2
# bytes), float32 step, 2 gains of 81 half-precision samples (the 0 to 8 ns pulse at 0.1 ns) and
# the int32 sum offset (395 bytes, padded to a multiple of 4).
# Run header 2000 (id = run 7); MC run header 2001; per telescope (id = telescope) the camera
# settings 2002 v5, organisation 2003, pixel settings 2004 v3, disabled pixels 2005, software
# settings 2006, drive settings 2008, pointing correction 2007, camera monitoring 2022 (id = part
# mask 0x04 in bits 8-23 and the telescope) and laser calibration 2023. Per shower: 2020 (id =
# shower), then for each array event the MC event 2021 and photo-electron sum 2026 (id = array
# event number, 100 * shower + reuse index: 100, 101 and 200 here) and the array event 2010 (same
# id). The array event holds the central event 2009, the telescope container 2200 + telescope
# (id = array event) with its header 2011 (id = telescope), ADC samples 2013 (ADC sums 2012 are
# not written), and one tracking position 2100 + telescope per telescope of the array (id = 256 +
# telescope). The reuse of shower 1 is array event 101 without a 2020 block. An event without a
# triggered telescope has no array event (not in the layout).
GOLDEN_LAYOUT = [
    (2000, 2, 7, 92),
    (2001, 4, 0, 140),
    (2002, 5, 1, 148),
    (2003, 1, 1, 128),
    (2004, 3, 1, 396),
    (2005, 0, 1, 12),
    (2006, 0, 1, 60),
    (2008, 0, 1, 52),
    (2007, 0, 1, 8),
    (2022, 0, 1025, 148),
    (2023, 3, 1, 192),
    (2002, 5, 2, 148),
    (2003, 1, 2, 128),
    (2004, 3, 2, 396),
    (2005, 0, 2, 12),
    (2006, 0, 2, 60),
    (2008, 0, 2, 52),
    (2007, 0, 2, 8),
    (2022, 0, 1026, 148),
    (2023, 3, 2, 192),
    (2020, 1, 1, 44),
    (2021, 2, 100, 16),
    (2026, 2, 100, 64),
    (2010, 0, 100, 772),
    (2009, 3, 100, 52),
    (2201, 1, 100, 656),
    (2011, 4, 1, 40),
    (2013, 3, 4096, 592),
    (2101, 0, 257, 8),
    (2102, 0, 258, 8),
    (2021, 2, 101, 16),
    (2026, 2, 101, 64),
    (2010, 0, 101, 772),
    (2009, 3, 101, 52),
    (2202, 1, 101, 656),
    (2011, 4, 2, 40),
    (2013, 3, 8192, 592),
    (2101, 0, 257, 8),
    (2102, 0, 258, 8),
    (2020, 1, 2, 44),
    (2021, 2, 200, 16),
    (2026, 2, 200, 64),
    (2010, 0, 200, 772),
    (2009, 3, 200, 52),
    (2201, 1, 200, 656),
    (2011, 4, 1, 40),
    (2013, 3, 4096, 592),
    (2101, 0, 257, 8),
    (2102, 0, 258, 8),
    (2021, 2, 201, 16),
]


def test_golden_block_layout(run_output):
    raw = run_output.simtel.read_bytes()
    flat = []
    for header, payload in _top_level_blocks(raw):
        flat.append((
            header["type"],
            header["version"],
            header["id"],
            header["end"] - header["start"],
        ))
        if header["subobjects"]:
            flat.extend(_flatten(_sub_items(payload)))
    assert flat == GOLDEN_LAYOUT


def _payload(run_output, item_type, nth=0):
    blocks = [
        payload
        for header, payload in _top_level_blocks(run_output.simtel.read_bytes())
        if header["type"] == item_type
    ]
    return blocks[nth]


def test_mc_block_field_order_as_in_hessio(run_output):
    """Field order of the MC blocks, decoded from the bytes as hessio writes them (pyeventio's
    MCShower, MCEvent and MCPhotoelectronSum parsers follow the same order)."""
    # MC shower 2020 (v1): primary id, energy (TeV), azimuth (N->E), altitude, depth, first
    # interaction (m), xmax, hmax, emax, cmax, then the number of profiles (int16).
    primary, energy, azimuth, altitude, _, h_first, *_, n_profiles = struct.unpack_from(
        "<i9fh", _payload(run_output, MC_SHOWER_TYPE, 0)
    )
    assert energy == pytest.approx(0.0025, rel=1e-6)  # 2.5 GeV in TeV
    # 180 deg - azimuth (array rotation 0), sim_skeleton.c:809.
    assert azimuth == pytest.approx(math.pi - 0.5, rel=1e-6)
    assert altitude == pytest.approx(math.pi / 2.0 - math.radians(20.0), rel=1e-6)
    assert h_first == pytest.approx(9000.0, rel=1e-6)  # 9000 m, absolute value
    assert n_profiles == 0
    assert isinstance(primary, int)
    # MC event 2021 (v2): shower number, core x and y (m, hessio frame), weight.
    shower_num, xcore, ycore, aweight = struct.unpack_from(
        "<ifff", _payload(run_output, MC_EVENT_TYPE, 0)
    )
    assert shower_num == 1
    assert (xcore, ycore, aweight) == pytest.approx((-3.0, 4.0, 1.0), rel=1e-6)
    # Photo-electron sum 2026 (v2): shower number, telescopes, pe per telescope, pixels per
    # telescope, then photons, photons after the atmosphere, 3-6 eV photons, photons after QE and
    # photons at 400 nm; the arrays are one value per telescope.
    payload = _payload(run_output, MC_PE_SUM_TYPE, 0)
    shower_num, n_tel = struct.unpack_from("<ii", payload, 0)
    n_pe = np.frombuffer(payload, "<i4", n_tel, 8)
    photons = np.frombuffer(payload, "<f4", n_tel, 8 + 8 * n_tel)
    photons_qe = np.frombuffer(payload, "<f4", n_tel, 8 + 20 * n_tel)
    assert (shower_num, n_tel) == (1, 2)
    assert n_pe[1] == 0
    # The photons of the sum are the fiducial-sphere photons of the stream (2x the photons
    # reaching the camera in this stream), not the photons reaching the camera; the atmosphere
    # counts are not derived and are zero.
    assert photons[0] == pytest.approx(2.0 * total_weight(EVENT_1_TELESCOPE_1), rel=1e-6)
    assert np.all(np.frombuffer(payload, "<f4", n_tel, 8 + 12 * n_tel) == 0.0)
    weights = np.array([p[2] for p in EVENT_1_TELESCOPE_1])
    wavelengths = np.array([p[1] for p in EVENT_1_TELESCOPE_1])
    expected_qe = np.sum(weights * _qe(run_output.model, wavelengths))
    assert photons_qe[0] == pytest.approx(expected_qe, rel=1e-6)


def test_native_eventio_matches_python_with_trigger_pixels_and_photoelectrons(
    tmp_path, oracle_model
):
    """Both writers give the same EventIO bytes with a majority trigger (trigger pixel lists 2027
    of the triggered telescopes) and photo-electron lists (telescope data 1204 with 1208) of every
    telescope event (store_photoelectrons 0)."""
    exe = find_program("obdeect.camera", "obdeect-camera-run")
    if exe is None:
        message = "obdeect-camera-run not installed"
        if os.environ.get("OBDEECT_REQUIRE_TOOLS") == "1":
            pytest.fail(message)
        pytest.skip(message)
    model = copy.deepcopy(oracle_model)
    use_majority(model, threshold=5.0, multiplicity=1)
    model["run"]["store_photoelectrons"] = 0
    model_path = tmp_path / "camera.json"
    model_path.write_text(json.dumps(model), encoding="utf-8")
    stream = tmp_path / "events.pst"
    _write_stream(stream, model)
    python_simtel, native_simtel = tmp_path / "python.simtel", tmp_path / "native.simtel"
    args = ["--seed", "5", "--focal-length", "28"]
    python_args = [str(model_path), str(stream), *args]
    python_args += ["--output", str(tmp_path / "py.npz"), "--eventio", str(python_simtel)]
    assert cli.run(python_args) == 0
    native_args = [exe, str(model_path), str(stream), *args]
    native_args += ["--output", str(tmp_path / "native.npz"), "--eventio", str(native_simtel)]
    done = subprocess.run(native_args, capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr
    raw = python_simtel.read_bytes()
    assert raw == native_simtel.read_bytes()
    layout = [header["type"] for header, _ in _top_level_blocks(raw)]
    assert layout.count(1204) >= 1
    assert layout.count(2010) >= 1
    flat = [
        entry
        for header, payload in _top_level_blocks(raw)
        if header["type"] == 2010
        for entry in _flatten(_sub_items(payload))
    ]
    assert any(entry[0] == 2027 for entry in flat)
    assert any(entry[0] == 2027 and entry[2] == 1 for entry in flat)  # id = telescope + 0
    assert 2012 not in {entry[0] for entry in flat}  # no ADC sums
