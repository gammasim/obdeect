"""Camera-frame (C) sources emit towards the camera plane: cz > 0 at z = 0 (docs/stream/format.md).

The camera plane is z = 0 and the optical side is z < 0: a dish or LED that writes photons the
camera accepts must sit at z < 0 and travel along +z. The tests write real streams and read them
back with the photon-stream reader."""

import argparse

import numpy as np
import pytest
from obdeect.sources.presets import flasher, led
from obdeect.sources.run import write

RUN = ["--observation-level", "2150", "--spectrum", "fixed:wavelength_nm=400"]
CAMERA = """\
# test camera
Rotate 0
Pixtype 1
Pixel 0 1 0.0 0.0
Pixel 1 1 10.0 0.0
Pixel 2 1 0.0 20.0
Pixel 3 1 10.0 20.0
Pixel 4 1 -10.0 0.0
Trigger of 0 [1] 2
Trigger of 2 3 [4]
"""


def _parse(module, argv):
    parser = argparse.ArgumentParser()
    module.add_arguments(parser)
    return parser.parse_args(RUN + argv)


def _columns(path):
    obdeect_stream = pytest.importorskip("obdeect.stream")
    cols = {}
    for record in obdeect_stream.Reader(str(path)):
        if record["type"] == "photons":
            for name, values in record["columns"].items():
                cols.setdefault(name, []).append(np.asarray(values, dtype=float))
    return {name: np.concatenate(values) for name, values in cols.items()}


def test_dish_photons_travel_towards_the_camera_plane(tmp_path):
    description = flasher.build(
        _parse(
            flasher,
            ["--type", "dish", "--photons", "2e4", "--events", "1", "--position", "0,0,-1.6"]
            + ["--camera-radius", "0.9"],
        )
    )
    output = tmp_path / "dish.pst"
    write(description, output, seed=4)
    cols = _columns(output)
    assert cols["cz"].size > 0
    assert np.all(cols["cz"] > 0.0)
    # Positions and directions agree: a photon from (0, 0, -1.6) reaches z = 0 at
    # (x, y) = 1.6 (cx, cy) / cz, the dish being aimed at the telescope.
    assert np.allclose(cols["x"], 1.6 * cols["cx"] / cols["cz"], atol=1e-5)
    assert np.allclose(cols["y"], 1.6 * cols["cy"] / cols["cz"], atol=1e-5)


def test_led_photons_travel_towards_the_camera_plane(tmp_path):
    camera = tmp_path / "camera.dat"
    camera.write_text(CAMERA)
    description = led.build(
        _parse(
            led,
            ["--camera-file", str(camera), "--use", "0 1", "--events", "1"]
            + ["--photons", "1e3", "--camera-radius", "1.2", "--mirror-class", "1"],
        )
    )
    output = tmp_path / "led.pst"
    write(description, output, seed=4)
    cols = _columns(output)
    assert cols["cz"].size > 0
    # The LED fires parallel to +z: no direction cosine in the plane, cz = 1.
    assert np.all(cols["cz"] == 1.0)
    assert np.all(cols["cx"] == 0.0) and np.all(cols["cy"] == 0.0)


def test_led_dual_mirror_photons_travel_along_minus_z_in_the_t_aligned_frame(tmp_path):
    # Class 2: the camera frame is T translated along z, so the light comes from z > 0 and has
    # cz < 0 (the natural direction of a dual-mirror photon). The pixel is not rotated.
    camera = tmp_path / "camera.dat"
    camera.write_text(CAMERA)
    description = led.build(
        _parse(
            led,
            ["--camera-file", str(camera), "--use", "1 2", "--events", "1"]
            + ["--photons", "1e3", "--camera-radius", "1.2", "--mirror-class", "2"],
        )
    )
    output = tmp_path / "led-dual.pst"
    write(description, output, seed=4)
    cols = _columns(output)
    assert cols["cz"].size > 0
    assert np.all(cols["cz"] == -1.0)
    assert np.all(cols["cx"] == 0.0) and np.all(cols["cy"] == 0.0)
    assert np.all(np.isin(np.round(cols["x"], 6), [0.1, 0.0]))
    assert np.all(np.isin(np.round(cols["y"], 6), [0.0, 0.2]))


def test_dish_flasher_photons_are_rejected_for_a_dual_mirror_telescope(tmp_path):
    # The dish is a single-mirror source (cz = +1). A dual-mirror telescope needs cz < 0 in the
    # T-aligned camera frame, so to-simtel rejects the stream with an error naming the sign.
    obdeect_stream = pytest.importorskip("obdeect.stream")
    description = flasher.build(
        _parse(
            flasher,
            ["--type", "dish", "--photons", "2e3", "--events", "1", "--position", "0,0,-1.6"]
            + ["--camera-radius", "0.9"],
        )
    )
    stream = tmp_path / "dish-dual.pst"
    write(description, stream, seed=4)
    camera_map = tmp_path / "camera-dual.map"
    camera_map.write_text("1 2 0.0\n")
    with pytest.raises((RuntimeError, ValueError), match="mirror class 2 must have cz < 0"):
        obdeect_stream.stream_to_simtel(
            stream, tmp_path / "dish-dual.simtel", camera_map, bypass_optics=2
        )


def test_dish_emission_altitude_reaches_sim_telarray_as_zem(tmp_path):
    # zem of the photons is the run's emission altitude; to-simtel keeps it (it does not add the
    # observation level). Without the option zem is the observation level + z = 2150 m.
    obdeect_stream = pytest.importorskip("obdeect.stream")
    camera_map = tmp_path / "camera.map"
    camera_map.write_text("1 1 0.0\n")
    for altitude, expected in ((2166.0, 2166.0), (None, 2150.0)):
        argv = ["--type", "dish", "--photons", "2e3", "--events", "1", "--position", "0,0,-1.6"]
        argv += ["--camera-radius", "0.9"]
        if altitude is not None:
            argv += ["--emission-altitude", str(altitude)]
        name = f"dish-{altitude}"
        stream, simtel, back = (
            tmp_path / f"{name}.pst",
            tmp_path / f"{name}.simtel",
            tmp_path / f"{name}-back.pst",
        )
        write(flasher.build(_parse(flasher, argv)), stream, seed=4)
        obdeect_stream.stream_to_simtel(stream, simtel, camera_map, bypass_optics=1)
        obdeect_stream.corsika_to_stream(simtel, back)
        zem = _columns(back)["zem"]
        assert zem.size > 0
        assert np.allclose(zem, expected, atol=1e-3)


def _rows_sorted(rows):
    """Rows of an (n, 2) array in lexicographic order (pairs kept together)."""
    return rows[np.lexsort(rows.T[::-1])]


def _pixel_positions_seen_by_sim_telarray(tmp_path, mirror_class, rotation_deg, bypass):
    """Unique (x, y) in metres of the LED photons after to-simtel and back (sim_telarray input)."""
    obdeect_stream = pytest.importorskip("obdeect.stream")
    camera = tmp_path / "camera.dat"
    camera.write_text(CAMERA)
    description = led.build(
        _parse(
            led,
            ["--camera-file", str(camera), "--use", "1 2", "--events", "1"]
            + ["--photons", "1e3", "--camera-radius", "1.2", "--mirror-class", str(mirror_class)],
        )
    )
    stream = tmp_path / f"led-{mirror_class}.pst"
    write(description, stream, seed=4)
    camera_map = tmp_path / f"camera-{mirror_class}.map"
    camera_map.write_text(f"1 {mirror_class} {rotation_deg}\n")
    simtel, back = tmp_path / "led.simtel", tmp_path / "led-back.pst"
    obdeect_stream.stream_to_simtel(stream, simtel, camera_map, bypass_optics=bypass)
    obdeect_stream.corsika_to_stream(simtel, back)
    records = [r for r in obdeect_stream.Reader(str(back)) if r["type"] == "photons"]
    x = np.concatenate([np.asarray(r["columns"]["x"], dtype=float) for r in records])
    y = np.concatenate([np.asarray(r["columns"]["y"], dtype=float) for r in records])
    return np.unique(np.round(np.column_stack([x, y]), 6), axis=0)


@pytest.mark.parametrize("rotation_deg", [0.0, 30.0])
def test_led_dual_mirror_gives_the_camera_file_pixel_to_sim_telarray(tmp_path, rotation_deg):
    # Pixels of the camera file: (10, 0) cm and (0, 20) cm. The dual-mirror LED is emitted from
    # (x, -y, 0) and to-simtel undoes the rotation (mode 2): sim_telarray sees the camera-file
    # pixel rotated by the camera rotation, as it did before the rotation of the source.
    seen = _pixel_positions_seen_by_sim_telarray(tmp_path, 2, rotation_deg, bypass=2)
    angle = np.radians(rotation_deg)
    c, s = np.cos(angle), np.sin(angle)
    pixels = np.array([[0.1, 0.0], [0.0, 0.2]])
    expected = np.column_stack([
        pixels[:, 0] * c + pixels[:, 1] * s,
        pixels[:, 1] * c - pixels[:, 0] * s,
    ])
    assert seen.shape == (2, 2)
    assert np.allclose(_rows_sorted(seen), _rows_sorted(expected), atol=1e-5)


def test_led_single_mirror_flips_y_in_to_simtel(tmp_path):
    # Single mirror: no rotation at the source; to-simtel mode 1 flips y (sim_telarray convention).
    seen = _pixel_positions_seen_by_sim_telarray(tmp_path, 1, 0.0, bypass=1)
    assert np.allclose(
        _rows_sorted(seen), _rows_sorted(np.array([[0.1, 0.0], [0.0, -0.2]])), atol=1e-5
    )
