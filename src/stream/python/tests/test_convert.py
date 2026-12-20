"""CORSIKA <-> photon stream <-> sim_telarray conversions through the Python API and the CLIs."""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import obdeect.stream as obdeect_stream
import pytest
from obdeect.stream.cli import find_program

COLUMNS = ("x", "y", "cx", "cy", "t", "w", "zem", "wavelength")


def _photons(rows, telescope_offset=0.0):
    """Photon columns with exact cm values (multiples of 0.25 m) and the sim_telarray fields."""
    index = np.arange(rows, dtype=np.float32)
    return {
        "x": (np.float32(0.25) * (index % 40) - np.float32(5.0)).astype(np.float32),
        "y": (np.float32(0.25) * (index % 24) + np.float32(telescope_offset)).astype(np.float32),
        "cx": (np.float32(0.01) * (index % 7)).astype(np.float32),
        "cy": (np.float32(-0.02) * (index % 5)).astype(np.float32),
        "t": index * np.float32(0.5),
        "w": np.ones(rows, dtype=np.float32),
        "zem": np.full(rows, 20000.0, dtype=np.float32),
        "wavelength": np.full(rows, 400.0, dtype=np.float32),
    }


def _write_light_source_stream(
    path, rows=50, run_efficiency_status=None, telescope_efficiency_status=None, z_m=(0.0, 0.0)
):
    """A stream without CORSIKA blobs: telescope 1 ground frame, telescope 2 camera frame.

    ``run_efficiency_status`` is written before the event; ``telescope_efficiency_status``
    follows telescope 2's record.
    """
    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write(
            "run",
            {
                "run_number": 4,
                "observation_level_m": 2200.0,
                "telescope_x_m": np.array([0.0, 100.0]),
                "telescope_y_m": np.array([0.0, 0.0]),
                "telescope_z_m": np.array(z_m),
                "telescope_r_m": np.array([12.0, 12.0]),
            },
        )
        if run_efficiency_status is not None:
            writer.write("efficiency_status", run_efficiency_status)
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1, "frame": "ground", "array_index": 0})
        writer.write_photons(1, "ground", 0, _photons(rows))
        writer.write("telescope_end", {"telescope_id": 1, "photons": float(rows)})
        writer.write("telescope", {"telescope_id": 2, "frame": "camera", "array_index": 0})
        if telescope_efficiency_status is not None:
            writer.write("efficiency_status", telescope_efficiency_status)
        writer.write_photons(2, "camera", 0, _photons(rows, telescope_offset=1.0))
        writer.write("telescope_end", {"telescope_id": 2, "photons": float(rows)})
        writer.write("event_end", {})
        writer.write("run_end", {})


def _photons_by_telescope(path):
    """Photon columns per telescope id from a stream file."""
    result = {}
    for record in obdeect_stream.Reader(str(path)):
        if record["type"] == "photons":
            result.setdefault(record["telescope_id"], []).append(record)
    return result


def _column(records, name):
    return np.concatenate([record["columns"][name] for record in records])


def test_stream_to_simtel_and_back(tmp_path):
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    back = tmp_path / "back.pst"
    _write_light_source_stream(stream)
    obdeect_stream.stream_to_simtel(stream, simtel, {2: (1, 0.0)}, bypass_optics=1)
    assert simtel.read_bytes()[:4] == bytes.fromhex("378a1fd4")  # EventIO sync tag
    obdeect_stream.corsika_to_stream(simtel, back)

    by_telescope = _photons_by_telescope(back)
    assert set(by_telescope) == {1, 2}
    ground = _photons_by_telescope(stream)[1]
    np.testing.assert_array_equal(_column(by_telescope[1], "x"), _column(ground, "x"))
    np.testing.assert_array_equal(_column(by_telescope[1], "y"), _column(ground, "y"))
    np.testing.assert_array_equal(_column(by_telescope[1], "w"), _column(ground, "w"))
    assert len(_column(by_telescope[2], "x")) == 50


@pytest.mark.parametrize("camera_map", ["dict", "file"])
def test_camera_frame_conversion(tmp_path, camera_map):
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    back = tmp_path / "back.pst"
    _write_light_source_stream(stream)
    original = _photons_by_telescope(stream)[2]
    if camera_map == "dict":
        obdeect_stream.stream_to_simtel(stream, simtel, {2: (1, 0.0)}, bypass_optics=1)
    else:
        map_file = tmp_path / "camera.txt"
        map_file.write_text("# telescope mirror_class rotation\n2 1 0.0\n")
        obdeect_stream.stream_to_simtel(stream, simtel, map_file, bypass_optics=1)
    obdeect_stream.corsika_to_stream(simtel, back)
    converted = _photons_by_telescope(back)[2]
    # Single mirror: (x, y) -> (x, -y) and (cx, cy) -> (cx, -cy), in metres.
    np.testing.assert_allclose(_column(converted, "x"), _column(original, "x"), atol=1e-6)
    np.testing.assert_allclose(_column(converted, "y"), -_column(original, "y"), atol=1e-6)
    np.testing.assert_allclose(_column(converted, "cy"), -_column(original, "cy"), atol=1e-6)


def _write_flasher_stream(path, frame="telescope", cz=-0.8):
    """One photon: emission point (0.1, 0.2, 0.5) m, unit direction (sqrt(1 - cz^2), 0, cz)."""

    def column(value):
        return np.array([value], dtype=np.float32)

    with obdeect_stream.Writer(str(path), "pytest") as writer:
        writer.write(
            "run",
            {
                "run_number": 4,
                "observation_level_m": 2200.0,
                "telescope_x_m": np.array([0.0]),
                "telescope_y_m": np.array([0.0]),
                "telescope_z_m": np.array([0.0]),
                "telescope_r_m": np.array([1.2]),
            },
        )
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1, "frame": frame, "array_index": 0})
        photons = {
            "x": column(0.1),
            "y": column(0.2),
            "z": column(0.5),
            "cx": column(np.sqrt(1.0 - cz * cz)),  # 0.6 for cz = -0.8: a unit direction
            "cy": column(0.0),
            "cz": column(cz),
            "t": column(3.0),
            "w": column(1.0),
            "wavelength": column(400.0),  # sim_telarray input needs the wavelength column
        }
        if frame == "ground":
            photons["zem"] = column(2200.5)  # sim_telarray input needs zem
        writer.write_photons(1, frame, 0, photons)
        writer.write("telescope_end", {"telescope_id": 1, "photons": 1.0})
        writer.write("event_end", {})
        writer.write("run_end", {})


def test_telescope_frame_conversion(tmp_path):
    stream = tmp_path / "flasher.pst"
    simtel = tmp_path / "flasher.simtel"
    back = tmp_path / "back.pst"
    _write_flasher_stream(stream)
    obdeect_stream.stream_to_simtel(stream, simtel, {1: (2, 0.0)}, bypass_optics=1)
    obdeect_stream.corsika_to_stream(simtel, back)
    converted = _photons_by_telescope(back)[1]
    # Crossing of the plane z = 0 after 0.625 m: x = 0.1 + 0.625 * 0.6.
    np.testing.assert_allclose(_column(converted, "x"), [0.475], atol=1e-6)
    np.testing.assert_allclose(_column(converted, "y"), [0.2], atol=1e-6)
    np.testing.assert_allclose(_column(converted, "t"), [3.0 + 0.625 / 0.299792458], atol=1e-4)
    np.testing.assert_allclose(_column(converted, "zem"), [2200.5], atol=1e-3)


@pytest.mark.parametrize(
    ("frame", "cz", "message"),
    [
        ("telescope", 0.8, "telescope-frame photon must move downwards"),
        ("telescope", 0.0, "telescope-frame photon must move downwards"),
        ("ground", 0.8, "ground-frame photon must move downwards"),
    ],
)
def test_upward_or_horizontal_photons_rejected(tmp_path, frame, cz, message):
    stream = tmp_path / "upward.pst"
    _write_flasher_stream(stream, frame=frame, cz=cz)
    camera = {1: (2, 0.0)} if frame == "telescope" else {}
    mode = 1 if camera else None
    with pytest.raises(ValueError, match=message):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "bad.simtel", camera, bypass_optics=mode)


def test_downward_ground_frame_photons_accepted(tmp_path):
    stream = tmp_path / "ground.pst"
    simtel = tmp_path / "ground.simtel"
    _write_flasher_stream(stream, frame="ground", cz=-0.8)
    obdeect_stream.stream_to_simtel(stream, simtel)
    assert simtel.exists()
    assert simtel.stat().st_size > 0


def test_telescope_frame_needs_dual_mirror_entry(tmp_path):
    stream = tmp_path / "flasher.pst"
    _write_flasher_stream(stream)
    with pytest.raises(RuntimeError, match="camera map entry"):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "a.simtel")
    with pytest.raises(RuntimeError, match="dual-mirror"):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "b.simtel", {1: (1, 0.0)})


def test_rejects_sky_frame(tmp_path):
    stream = tmp_path / "sky.pst"
    with obdeect_stream.Writer(str(stream), "pytest") as writer:
        writer.write(
            "run",
            {
                "run_number": 1,
                "observation_level_m": 2200.0,
                "telescope_x_m": np.array([0.0]),
                "telescope_y_m": np.array([0.0]),
                "telescope_z_m": np.array([0.0]),
                "telescope_r_m": np.array([12.0]),
            },
        )
        writer.write("event", {"event_number": 1})
        writer.write("telescope", {"telescope_id": 1})
        writer.write_photons(1, "sky", 0, _photons(3))
        writer.write("telescope_end", {"telescope_id": 1, "photons": 3.0})
        writer.write("event_end", {})
        writer.write("run_end", {})
    with pytest.raises(RuntimeError, match="sky frame"):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "sky.simtel")


def test_rejects_invalid_mirror_class(tmp_path):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    with pytest.raises(ValueError):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "bad.simtel", {2: (3, 0.0)})


def _efficiency_status(factor, state):
    return {"factors": factor, f"{factor}.state": state}


def _with_atmosphere(status):
    """Add the atmosphere as applied: a camera-frame status needs it upstream."""
    return {
        **status,
        "factors": f"{status['factors']},atmosphere",
        "atmosphere.state": "applied",
    }


# Efficiency status of a camera-frame telescope (docs/stream/efficiency-status.md): accepted and
# rejected factors. Accepted statuses carry the atmosphere as applied.
ACCEPTED_EFFICIENCY_STATUSES = [
    _with_atmosphere(_efficiency_status("qe", "pending")),
    _with_atmosphere(_efficiency_status("telescope_transmission_constant", "applied")),
    _efficiency_status("atmosphere", "applied"),
]
REJECTED_EFFICIENCY_STATUSES = [
    _efficiency_status("telescope_transmission_constant", "pending"),
    _efficiency_status("atmosphere", "pending"),
    _efficiency_status("qe", "applied"),
    _efficiency_status("qe", "envelope"),
    _efficiency_status("made_up", "applied"),
]


@pytest.mark.parametrize("efficiency_status", ACCEPTED_EFFICIENCY_STATUSES)
def test_efficiency_status_accepted_in_camera_frame(tmp_path, efficiency_status):
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    _write_light_source_stream(stream, telescope_efficiency_status=efficiency_status)
    obdeect_stream.stream_to_simtel(stream, simtel, {2: (1, 0.0)}, bypass_optics=1)
    assert simtel.stat().st_size > 0


@pytest.mark.parametrize("efficiency_status", REJECTED_EFFICIENCY_STATUSES)
def test_efficiency_status_rejected_in_camera_frame(tmp_path, efficiency_status):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream, telescope_efficiency_status=efficiency_status)
    with pytest.raises(RuntimeError, match=efficiency_status["factors"]):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (1, 0.0)}, bypass_optics=1
        )


def test_camera_transmission_applied_upstream_needs_unity_factor(tmp_path):
    # Ray tracing applied camera_transmission: sim_telarray must be set to 1 (unity), or it would
    # apply the factor again. With the option the stream converts; without it, it is refused.
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    applied = _with_atmosphere(_efficiency_status("camera_transmission", "applied"))
    _write_light_source_stream(stream, telescope_efficiency_status=applied)
    with pytest.raises(RuntimeError, match="camera_transmission"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (1, 0.0)}, bypass_optics=1
        )
    obdeect_stream.stream_to_simtel(
        stream,
        simtel,
        {2: (1, 0.0)},
        bypass_optics=1,
        unity_factors=["camera_transmission"],
    )
    assert simtel.stat().st_size > 0


@pytest.mark.parametrize(
    "efficiency_status",
    [
        _with_atmosphere(_efficiency_status("camera_transmission", "pending")),
        _efficiency_status("atmosphere", "applied"),
    ],
)
def test_unity_factor_requires_applied_state(tmp_path, efficiency_status):
    # sim_telarray is set to camera_transmission = 1: a pending or absent factor would not be
    # applied at all, so the conversion is refused.
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream, telescope_efficiency_status=efficiency_status)
    with pytest.raises(RuntimeError, match="camera_transmission"):
        obdeect_stream.stream_to_simtel(
            stream,
            tmp_path / "bad.simtel",
            {2: (1, 0.0)},
            bypass_optics=1,
            unity_factors=["camera_transmission"],
        )


def test_unity_factor_accepts_only_camera_transmission(tmp_path):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    with pytest.raises(ValueError, match="camera_transmission"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (1, 0.0)}, bypass_optics=1, unity_factors=["qe"]
        )


def test_efficiency_status_pending_accepted_with_allow_pending(tmp_path):
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    constant = _with_atmosphere(_efficiency_status("telescope_transmission_constant", "pending"))
    _write_light_source_stream(stream, telescope_efficiency_status=constant)
    obdeect_stream.stream_to_simtel(
        stream,
        simtel,
        {2: (1, 0.0)},
        bypass_optics=1,
        allow_pending=["telescope_transmission_constant"],
    )
    assert simtel.stat().st_size > 0
    with pytest.raises(TypeError):
        obdeect_stream.stream_to_simtel(
            stream, simtel, {2: (1, 0.0)}, bypass_optics=1, allow_pending="qe"
        )


def test_efficiency_status_missing_atmosphere_rejected_in_camera_frame(tmp_path):
    # The status says nothing about the atmosphere: sim_telarray does not apply it in this frame.
    stream = tmp_path / "light.pst"
    _write_light_source_stream(
        stream, telescope_efficiency_status=_efficiency_status("qe", "pending")
    )
    with pytest.raises(RuntimeError, match="'atmosphere' is missing"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (1, 0.0)}, bypass_optics=1
        )


def test_allow_pending_atmosphere_accepts_missing_atmosphere(tmp_path):
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    _write_light_source_stream(
        stream, telescope_efficiency_status=_efficiency_status("qe", "pending")
    )
    obdeect_stream.stream_to_simtel(
        stream, simtel, {2: (1, 0.0)}, bypass_optics=1, allow_pending_atmosphere=True
    )
    assert simtel.stat().st_size > 0


def test_ground_frame_without_atmosphere_is_accepted(tmp_path):
    # The run status applies to telescope 1 (ground frame), which has no atmosphere entry: accepted.
    # Telescope 2 (camera frame) states the atmosphere as applied.
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    _write_light_source_stream(
        stream,
        run_efficiency_status=_efficiency_status("qe", "pending"),
        telescope_efficiency_status=_efficiency_status("atmosphere", "applied"),
    )
    obdeect_stream.stream_to_simtel(stream, simtel, {2: (1, 0.0)}, bypass_optics=1)
    assert simtel.stat().st_size > 0


@pytest.mark.skipif(
    find_program("obdeect.stream", "obdeect-stream-to-simtel") is None,
    reason="obdeect stream to-simtel is not installed",
)
def test_cli_allow_pending_atmosphere_option(tmp_path):
    stream = tmp_path / "light.pst"
    camera = tmp_path / "camera.txt"
    camera.write_text("2 1 0.0\n")
    _write_light_source_stream(
        stream, telescope_efficiency_status=_efficiency_status("qe", "pending")
    )
    base = [
        find_program("obdeect.stream", "obdeect-stream-to-simtel"),
        "--camera-map",
        str(camera),
        "--bypass-optics",
        "1",
        "-o",
        str(tmp_path / "ok.simtel"),
    ]
    failed = subprocess.run([*base, str(stream)], capture_output=True)
    assert failed.returncode != 0
    assert b"--allow-pending-atmosphere" in failed.stderr
    subprocess.run(
        [*base, "--allow-pending-atmosphere", str(stream)], check=True, capture_output=True
    )
    assert (tmp_path / "ok.simtel").stat().st_size > 0


def test_efficiency_status_scaled_factor_accepts_envelope(tmp_path):
    # A QE table divided by the QE envelope: sim_telarray applies f/f_env.
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    _write_light_source_stream(
        stream,
        run_efficiency_status=_efficiency_status("qe", "envelope"),
        telescope_efficiency_status=_with_atmosphere(_efficiency_status("qe", "envelope")),
    )
    with pytest.raises(RuntimeError, match="--scaled-factor qe"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (1, 0.0)}, bypass_optics=1
        )
    obdeect_stream.stream_to_simtel(
        stream, simtel, {2: (1, 0.0)}, bypass_optics=1, scaled_factors=["qe"]
    )
    assert simtel.stat().st_size > 0
    with pytest.raises(TypeError, match="scaled_factors"):
        obdeect_stream.stream_to_simtel(
            stream, simtel, {2: (1, 0.0)}, bypass_optics=1, scaled_factors="qe"
        )


@pytest.mark.parametrize(
    "efficiency_status",
    [
        _efficiency_status("qe", "pending"),
        _efficiency_status("qe", "applied"),
        _efficiency_status("atmosphere", "applied"),
    ],
)
def test_efficiency_status_scaled_factor_needs_envelope_applied_by_sim_telarray(
    tmp_path, efficiency_status
):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(
        stream,
        run_efficiency_status=_efficiency_status(efficiency_status["factors"], "envelope"),
        telescope_efficiency_status=efficiency_status,
    )
    name = efficiency_status["factors"]
    with pytest.raises(RuntimeError, match="given as scaled"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (1, 0.0)}, bypass_optics=1, scaled_factors=[name]
        )


def test_run_efficiency_status_applies_to_camera_telescope(tmp_path):
    # A run-level factor applies to every telescope; mirror reflectivity is applied by
    # sim_telarray in ground frame only, so the camera telescope must reject it.
    stream = tmp_path / "light.pst"
    _write_light_source_stream(
        stream, run_efficiency_status=_efficiency_status("mirror_reflectivity", "pending")
    )
    with pytest.raises(RuntimeError, match="mirror_reflectivity"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (1, 0.0)}, bypass_optics=1
        )


def test_rejects_truncated_stream(tmp_path):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    truncated = tmp_path / "truncated.pst"
    truncated.write_bytes(stream.read_bytes()[:-40])
    with pytest.raises(RuntimeError):
        obdeect_stream.stream_to_simtel(truncated, tmp_path / "truncated.simtel")


def _convert_with(name, source, target):
    """One conversion by name, from ``source`` to ``target``."""
    if name == "simtel":
        obdeect_stream.stream_to_simtel(source, target, {2: (1, 0.0)}, bypass_optics=1)
    elif name == "photons":
        obdeect_stream.stream_to_photons(source, target)
    elif name == "grisu":
        obdeect_stream.stream_to_grisu(source, target)
    else:
        obdeect_stream.corsika_to_stream(source, target)


CONVERSIONS = ["simtel", "photons", "grisu", "corsika"]


@pytest.mark.parametrize("alias", ["same", "hard_link", "symbolic_link"])
@pytest.mark.parametrize("name", CONVERSIONS)
def test_conversion_rejects_input_as_output(tmp_path, name, alias):
    source = tmp_path / "in.dat"
    _write_light_source_stream(source)
    before = source.read_bytes()
    target = tmp_path / "alias.dat"
    if alias == "hard_link":
        os.link(source, target)
    elif alias == "symbolic_link":
        target.symlink_to(source)
    else:
        target = source
    with pytest.raises(ValueError, match="same file"):
        _convert_with(name, source, target)
    assert source.read_bytes() == before


@pytest.mark.parametrize("name", ["simtel", "photons"])
@pytest.mark.parametrize("damage", ["truncated", "trailing data"])
def test_failed_conversion_leaves_no_partial_output(tmp_path, name, damage):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    data = stream.read_bytes()
    bad = tmp_path / "bad.pst"
    # The stream_end record is 16 bytes.
    bad.write_bytes(data[:-16] if damage == "truncated" else data + b"junk")
    target = tmp_path / "out.dat"
    with pytest.raises(RuntimeError, match="stream_end"):
        _convert_with(name, bad, target)
    assert not target.exists()
    assert list(tmp_path.glob("*.part")) == []
    # An earlier output survives a failed conversion unchanged.
    target.write_bytes(b"earlier result")
    with pytest.raises(RuntimeError, match="stream_end"):
        _convert_with(name, bad, target)
    assert target.read_bytes() == b"earlier result"
    assert list(tmp_path.glob("*.part")) == []
    _convert_with(name, stream, target)  # a good input replaces it
    assert target.read_bytes() != b"earlier result"
    assert list(tmp_path.glob("*.part")) == []


def test_conversion_releases_the_gil(tmp_path):
    """A conversion blocked on its input must not stop other Python threads."""
    fifo = tmp_path / "input.fifo"
    os.mkfifo(fifo)
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    code = """
import sys
import threading
import obdeect.stream as obdeect_stream
fifo, stream, output = sys.argv[1:4]
thread = threading.Thread(target=obdeect_stream.stream_to_photons, args=(fifo, output))
thread.start()  # blocks in open() until a writer appears
with open(fifo, "wb") as writer:  # needs the GIL, which the conversion must have released
    writer.write(open(stream, "rb").read())
thread.join()
"""
    result = subprocess.run(
        [sys.executable, "-c", code, str(fifo), str(stream), str(tmp_path / "out.pst")],
        capture_output=True,
        timeout=60,
        check=False,
    )
    assert result.returncode == 0, result.stderr.decode()
    assert (tmp_path / "out.pst").is_file()


@pytest.mark.skipif(
    find_program("obdeect.stream", "obdeect-stream-to-photons") is None,
    reason="obdeect stream to-photons is not installed",
)
def test_cli_refuses_input_as_output_and_keeps_no_partial_output(tmp_path):
    program = find_program("obdeect.stream", "obdeect-stream-to-photons")
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    before = stream.read_bytes()
    link = tmp_path / "link.pst"
    os.link(stream, link)
    for target in (stream, link):
        result = subprocess.run(
            [program, "-o", str(target), str(stream)], capture_output=True, check=False
        )
        assert result.returncode != 0
        assert b"same file" in result.stderr
        assert stream.read_bytes() == before
    bad = tmp_path / "bad.pst"
    bad.write_bytes(before[:-16])  # without stream_end
    target = tmp_path / "out.pst"
    result = subprocess.run([program, "-o", str(target), str(bad)], capture_output=True)
    assert result.returncode != 0
    assert b"stream_end" in result.stderr
    assert not target.exists()
    assert list(tmp_path.glob("*.part")) == []


@pytest.mark.skipif(
    find_program("obdeect.stream", "obdeect-stream-to-simtel") is None
    or find_program("obdeect.stream", "obdeect-stream-from-corsika") is None,
    reason="obdeect stream from-corsika and obdeect stream to-simtel are not installed",
)
def test_cli_matches_python_api(tmp_path):
    stream = tmp_path / "light.pst"
    camera = tmp_path / "camera.txt"
    api_out = tmp_path / "api.simtel"
    cli_out = tmp_path / "cli.simtel"
    _write_light_source_stream(stream)
    camera.write_text("2 1 0.0\n")
    obdeect_stream.stream_to_simtel(stream, api_out, {2: (1, 0.0)}, bypass_optics=1)
    subprocess.run(
        [
            find_program("obdeect.stream", "obdeect-stream-to-simtel"),
            "--camera-map",
            str(camera),
            "--bypass-optics",
            "1",
            "-o",
            str(cli_out),
            str(stream),
        ],
        check=True,
        capture_output=True,
    )
    assert cli_out.read_bytes() == api_out.read_bytes()

    # obdeect stream from-corsika reads the file from stdin and writes the stream to stdout;
    # pipe it back.
    with cli_out.open("rb") as source:
        piped = subprocess.run(
            [find_program("obdeect.stream", "obdeect-stream-from-corsika")],
            stdin=source,
            check=True,
            capture_output=True,
        ).stdout
    assert piped[:4] == b"GSTR"
    back = tmp_path / "piped.pst"
    back.write_bytes(piped)
    assert set(_photons_by_telescope(back)) == {1, 2}
    assert _column(_photons_by_telescope(back)[1], "x").size == 50


@pytest.mark.skipif(
    find_program("obdeect.stream", "obdeect-stream-to-simtel") is None,
    reason="obdeect stream to-simtel is not installed",
)
def test_cli_allow_pending_option(tmp_path):
    stream = tmp_path / "light.pst"
    camera = tmp_path / "camera.txt"
    camera.write_text("2 1 0.0\n")
    constant = _with_atmosphere(_efficiency_status("telescope_transmission_constant", "pending"))
    _write_light_source_stream(stream, telescope_efficiency_status=constant)
    base = [
        find_program("obdeect.stream", "obdeect-stream-to-simtel"),
        "--camera-map",
        str(camera),
        "--bypass-optics",
        "1",
        "-o",
        str(tmp_path / "x"),
    ]
    failed = subprocess.run([*base, str(stream)], capture_output=True)
    assert failed.returncode != 0
    assert b"telescope_transmission_constant" in failed.stderr
    subprocess.run(
        [
            *base[:-2],
            "-o",
            str(tmp_path / "ok.simtel"),
            "--allow-pending",
            "telescope_transmission_constant",
            str(stream),
        ],
        check=True,
        capture_output=True,
    )
    assert (tmp_path / "ok.simtel").stat().st_size > 0


@pytest.mark.parametrize("camera", [{0: (1, 0.0)}, {2: (2, float("nan"))}, {2: (2, float("inf"))}])
def test_rejects_invalid_camera_mapping(tmp_path, camera):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    with pytest.raises((ValueError, RuntimeError)):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "bad.simtel", camera)


@pytest.mark.parametrize("operation", ["stream_to_simtel", "corsika_to_stream"])
def test_conversion_reports_output_failure(tmp_path, operation):
    stream = tmp_path / "light.pst"
    simtel = tmp_path / "light.simtel"
    _write_light_source_stream(stream)
    obdeect_stream.stream_to_simtel(stream, simtel, {2: (1, 0.0)}, bypass_optics=1)
    source = stream if operation == "stream_to_simtel" else simtel
    code = """
import resource
import signal
import sys
import obdeect.stream as obdeect_stream
obdeect_stream.__path__.append(sys.argv[4])
signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
resource.setrlimit(resource.RLIMIT_FSIZE, (0, 0))
try:
    if sys.argv[1] == 'stream_to_simtel':
        obdeect_stream.stream_to_simtel(sys.argv[2], sys.argv[3], {2: (1, 0.0)}, bypass_optics=1)
    else:
        obdeect_stream.corsika_to_stream(sys.argv[2], sys.argv[3])
except RuntimeError:
    sys.exit(0)
sys.exit(1)
"""
    result = subprocess.run(
        [
            sys.executable,
            "-S",
            "-c",
            code,
            operation,
            str(source),
            str(tmp_path / "full"),
            str(Path(obdeect_stream._core.__file__).parent),
        ],
        capture_output=True,
        check=False,
        env={
            **os.environ,
            "PYTHONPATH": os.pathsep.join([
                str(Path(obdeect_stream.__file__).parent.parent),
                *sys.path,
            ]),
        },
    )
    assert result.returncode == 0, result.stderr.decode()


@pytest.mark.skipif(
    find_program("obdeect.stream", "obdeect-stream-to-simtel") is None,
    reason="obdeect stream to-simtel is not installed",
)
def test_cli_scaled_factor_option(tmp_path):
    stream = tmp_path / "light.pst"
    camera = tmp_path / "camera.txt"
    camera.write_text("2 1 0.0\n")
    _write_light_source_stream(
        stream,
        run_efficiency_status=_efficiency_status("qe", "envelope"),
        telescope_efficiency_status=_with_atmosphere(_efficiency_status("qe", "envelope")),
    )
    out = tmp_path / "ok.simtel"
    base = [
        find_program("obdeect.stream", "obdeect-stream-to-simtel"),
        "--camera-map",
        str(camera),
        "--bypass-optics",
        "1",
        "-o",
        str(out),
    ]
    failed = subprocess.run([*base, str(stream)], capture_output=True)
    assert failed.returncode != 0
    assert b"--scaled-factor qe" in failed.stderr
    subprocess.run([*base, "--scaled-factor", "qe", str(stream)], check=True, capture_output=True)
    assert out.stat().st_size > 0


PHOTONS3D_FIXTURE = Path(__file__).resolve().parents[2] / "cpp/tests/data/photons3d.iact"


def test_photons3d_fixture_converts_to_sphere_run(tmp_path):
    """CORSIKA 3D bunches (1217, cpp/tests/data/photons3d.iact) become a sphere run."""
    back = tmp_path / "photons3d.pst"
    obdeect_stream.corsika_to_stream(PHOTONS3D_FIXTURE, back)
    records = list(obdeect_stream.Reader(str(back)))
    runs = [record for record in records if record["type"] == "run"]
    assert len(runs) == 1
    assert obdeect_stream.ground_representation(runs[0]["metadata"]) == "sphere"
    run_ends = [record for record in records if record["type"] == "run_end"]
    assert run_ends[0]["metadata"]["misses_sphere"] == 2

    by_telescope = _photons_by_telescope(back)
    assert set(by_telescope) == {1, 2}
    # Hand-derived rows (test_corsika.cpp, fixture_tel1_rows / fixture_tel2_rows).
    tel1 = by_telescope[1]
    tel2 = by_telescope[2]
    assert _column(tel1, "path") == pytest.approx([30.0, 0.0, 18.0, 8.0, 3.0, 18.0])
    assert _column(tel1, "z") == pytest.approx([12.0, 4.0, -12.0, 0.0, 9.6, 12.0], abs=1e-5)
    assert _column(tel2, "zem") == pytest.approx([2248.0, 2211.2, 2223.0], abs=1e-3)
    assert _column(tel2, "path") == pytest.approx([20.0, 5.0, 0.0])
    assert _column(tel2, "w") == pytest.approx([1.0, 4.0, 2.0])


def _run_metadata(path):
    """Metadata of the run record of a stream file."""
    for record in obdeect_stream.Reader(str(path)):
        if record["type"] == "run":
            return record["metadata"]
    raise AssertionError("no run record")


def test_camera_frame_requires_bypass_optics(tmp_path):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    with pytest.raises(RuntimeError, match="--bypass-optics"):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "bad.simtel", {2: (1, 0.0)})


def test_bypass_optics_rejected_without_camera_or_telescope_photons(tmp_path):
    stream = tmp_path / "ground.pst"
    _write_flasher_stream(stream, frame="ground", cz=-0.8)
    with pytest.raises(RuntimeError, match="no camera-frame or telescope-frame photons"):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "bad.simtel", bypass_optics=1)
    obdeect_stream.stream_to_simtel(stream, tmp_path / "ok.simtel")
    assert (tmp_path / "ok.simtel").stat().st_size > 0


@pytest.mark.parametrize("mode, camera_class", [(1, 2), (2, 1)])
def test_bypass_optics_mode_must_match_mirror_class(tmp_path, mode, camera_class):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    with pytest.raises(RuntimeError, match="--bypass-optics"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (camera_class, 0.0)}, bypass_optics=mode
        )


def test_bypass_optics_must_be_1_2_or_3(tmp_path):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    for mode in (0, 4):
        with pytest.raises(ValueError, match="1, 2 or 3"):
            obdeect_stream.stream_to_simtel(
                stream, tmp_path / "bad.simtel", {2: (1, 0.0)}, bypass_optics=mode
            )


@pytest.mark.parametrize("mode", [2.9, True, "3"])
def test_bypass_optics_rejects_non_integer_values(tmp_path, mode):
    # Truncation (2.9 -> 2), bool (True -> 1) and string coercion must not select a mode.
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    with pytest.raises(TypeError, match="bypass_optics must be an integer"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "bad.simtel", {2: (2, 0.0)}, bypass_optics=mode
        )
    assert not (tmp_path / "bad.simtel").exists()


@pytest.mark.parametrize("mode, camera_class", [(1, 1), (2, 2), (3, 1), (3, 2)])
def test_bypass_optics_valid_integer_modes_accepted(tmp_path, mode, camera_class):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    simtel = tmp_path / "ok.simtel"
    obdeect_stream.stream_to_simtel(stream, simtel, {2: (camera_class, 0.0)}, bypass_optics=mode)
    assert simtel.stat().st_size > 0


def test_bypass_optics_none_accepted_without_camera_frame_photons(tmp_path):
    stream = tmp_path / "ground.pst"
    _write_flasher_stream(stream, frame="ground", cz=-0.8)
    obdeect_stream.stream_to_simtel(stream, tmp_path / "ok.simtel", bypass_optics=None)
    assert (tmp_path / "ok.simtel").stat().st_size > 0


@pytest.mark.parametrize(
    "camera",
    [
        {2.9: (1, 0.0)},  # telescope id truncated to 2 would change the telescope
        {2: (1.5, 0.0)},  # mirror class truncated to 1
        {2: (1, True)},  # rotation: bool coerced to 1.0
        {2: (1, "0.0")},  # rotation: string coerced to a float
    ],
)
def test_camera_map_rejects_truncated_or_coerced_values(tmp_path, camera):
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream)
    with pytest.raises(TypeError):
        obdeect_stream.stream_to_simtel(stream, tmp_path / "bad.simtel", camera)


def test_bypass_optics_mode_3_dual_mirror_keeps_heights(tmp_path):
    # Dual-mirror camera-frame telescopes in mode 3 (both mirrors bypassed) keep their heights too.
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream, z_m=(0.0, 20.0))
    simtel = tmp_path / "mode3-class2.simtel"
    back = tmp_path / "back.pst"
    obdeect_stream.stream_to_simtel(stream, simtel, {2: (2, 0.0)}, bypass_optics=3)
    obdeect_stream.corsika_to_stream(simtel, back)
    assert list(_run_metadata(back)["telescope_z_m"]) == pytest.approx([0.0, 20.0])


def test_bypass_optics_mode_3_keeps_heights_modes_1_and_2_zero(tmp_path):
    # Telescope 2 (camera frame, in the camera map) is at 20 m; telescope 1 is ground frame.
    stream = tmp_path / "light.pst"
    _write_light_source_stream(stream, z_m=(0.0, 20.0))
    heights = {}
    for mode in (1, 3):
        simtel = tmp_path / f"mode{mode}.simtel"
        back = tmp_path / f"back{mode}.pst"
        obdeect_stream.stream_to_simtel(stream, simtel, {2: (1, 0.0)}, bypass_optics=mode)
        obdeect_stream.corsika_to_stream(simtel, back)
        heights[mode] = list(_run_metadata(back)["telescope_z_m"])
    assert heights[3] == pytest.approx([0.0, 20.0])
    assert heights[1] == pytest.approx([0.0, 0.0])


@pytest.mark.skipif(
    find_program("obdeect.stream", "obdeect-stream-to-simtel") is None,
    reason="obdeect stream to-simtel is not installed",
)
def test_cli_bypass_optics_option(tmp_path):
    stream = tmp_path / "light.pst"
    camera = tmp_path / "camera.txt"
    camera.write_text("2 1 0.0\n")
    _write_light_source_stream(stream)
    program = find_program("obdeect.stream", "obdeect-stream-to-simtel")

    def run(*options, output="out.simtel"):
        return subprocess.run(
            [
                program,
                "--camera-map",
                str(camera),
                "-o",
                str(tmp_path / output),
                *options,
                str(stream),
            ],
            capture_output=True,
        )

    missing = run()
    assert missing.returncode != 0
    assert b"--bypass-optics" in missing.stderr

    single = run("--bypass-optics", "1", output="single.simtel")
    assert single.returncode == 0
    assert b"Bypass_Optics=1" in single.stderr

    for bad in (("--bypass-optics", "4"), ("--bypass-optics", "x")):
        rejected = run(*bad, output="bad.simtel")
        assert rejected.returncode != 0
        assert b"--bypass-optics must be 1, 2 or 3" in rejected.stderr
    twice = run("--bypass-optics", "1", "--bypass-optics", "3", output="twice.simtel")
    assert twice.returncode != 0
    assert b"different modes" in twice.stderr

    alias = run("--keep-telpos-height", output="alias.simtel")
    assert alias.returncode == 0
    assert b"deprecated" in alias.stderr
    assert b"Bypass_Optics=3" in alias.stderr

    same = run("--keep-telpos-height", "--bypass-optics", "3", output="same.simtel")
    assert same.returncode == 0

    conflict = run("--keep-telpos-height", "--bypass-optics", "1", output="conflict.simtel")
    assert conflict.returncode != 0
    assert b"implies --bypass-optics 3" in conflict.stderr
