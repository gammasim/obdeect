import json
import math
import os
import stat
from importlib import resources

import numpy as np
import pytest
from obdeect.shower.cli import run
from obdeect.stream import Reader


def _config(tmp_path):
    profile = tmp_path / "atmosphere.dat"
    profile.write_text(
        "# altitude [km], density [g/cm3], thickness [g/cm2], n-1\n"
        "0 0.0012 1030 0.000276\n"
        "2 0.00095 810 0.0002185\n"
        "5 0.00065 575 0.0001495\n"
        "10 0.00040 270 0.000092\n"
        "20 0.00010 60 0.000023\n"
        "40 0.000004 3 0.00000092\n"
        "100 0.00000001 0.005 0.0000000023\n"
    )
    model = resources.files("obdeect.shower") / "models/de-naurois-rolland-v1.json"
    (tmp_path / "model.json").write_bytes(model.read_bytes())
    return {
        "version": 1,
        "atmosphere": profile.name,
        "model": "model.json",
        "observation_level_m": 2000,
        "seed": 1349,
        "wavelength_nm": [300, 600],
        "events": [
            {
                "id": 17,
                "energy_gev": 1000,
                "zenith_deg": 20,
                "azimuth_deg": 0,
                "core_xy_m": [0, 0],
                "first_interaction_g_cm2": 35,
            }
        ],
        "telescopes": [
            {"id": 1, "centre_m": [50, 0, 0], "radius_m": 12},
            {"id": 2, "centre_m": [100, 0, 0], "radius_m": 12},
        ],
        "sampling": {
            "depth_strata": 8,
            "candidates_per_band_stratum": 16,
            "refraction_margin_rad": 0.002,
            "minimum_axis_cosine": 0.1,
        },
    }


def test_cli_writes_reproducible_sky_stream(tmp_path):
    config = _config(tmp_path)
    path = tmp_path / "run.json"
    output = tmp_path / "run.pst"
    path.write_text(json.dumps(config))
    assert run([str(path), "-o", str(output)]) == 0
    first = output.read_bytes()
    records = list(Reader(str(output)))
    event = next(record["metadata"] for record in records if record["type"] == "event")
    assert event["event_number"] == 17
    assert event["first_interaction_slant_depth_g_cm2"] == 35.0
    photons = [record for record in records if record["type"] == "photons"]
    assert photons
    for record in photons:
        cols = record["columns"]
        assert record["frame"] == 0
        assert np.all(cols["w"] > 0)
        np.testing.assert_allclose(cols["zem"], cols["z"] + 2000, rtol=1e-6)
    config["telescopes"].reverse()
    path.write_text(json.dumps(config))
    assert run([str(path), "-o", str(output)]) == 0
    assert output.read_bytes() == first


def test_cli_keeps_existing_output_on_failed_run(tmp_path):
    config = _config(tmp_path)
    config["events"][0]["first_interaction_g_cm2"] = 2500
    path = tmp_path / "run.json"
    output = tmp_path / "run.pst"
    path.write_text(json.dumps(config))
    output.write_bytes(b"previous output")
    assert run([str(path), "-o", str(output)]) == 2
    assert output.read_bytes() == b"previous output"


def test_empirical_depth_is_drawn_once_and_replayed(tmp_path):
    config = _config(tmp_path)
    config["events"][0].pop("first_interaction_g_cm2")
    config["first_interaction_file"] = "depths.json"
    depths = [30, 55, 80, 120]
    (tmp_path / "depths.json").write_text(json.dumps({"version": 1, "depths_g_cm2": depths}))
    path = tmp_path / "run.json"
    output = tmp_path / "run.pst"
    path.write_text(json.dumps(config))
    assert run([str(path), "-o", str(output)]) == 0
    records = list(Reader(str(output)))
    event = next(record["metadata"] for record in records if record["type"] == "event")
    selected = event["first_interaction_slant_depth_g_cm2"]
    assert selected in depths
    first = [record["columns"]["w"] for record in records if record["type"] == "photons"]
    config["events"][0]["first_interaction_g_cm2"] = selected
    path.write_text(json.dumps(config))
    assert run([str(path), "-o", str(output)]) == 0
    replay = [
        record["columns"]["w"] for record in Reader(str(output)) if record["type"] == "photons"
    ]
    assert len(first) == len(replay) == 2
    for original, repeated in zip(first, replay, strict=True):
        np.testing.assert_array_equal(original, repeated)


def _event_metadata(output):
    return next(r["metadata"] for r in Reader(str(output)) if r["type"] == "event")


# The event-record fields that `obdeect camera run` needs for the MC truth of its EventIO output
# (`mc_event_keys` in src/camera/cpp/include/obdeect/camera/run_eventio.hpp): without one of them
# the camera fails or writes no truth.
CAMERA_MC_KEYS = (
    "primary_id",
    "energy_gev",
    "zenith_rad",
    "azimuth_rad",
    "first_interaction_m",
    "core_x_m",
    "core_y_m",
)


def test_event_record_gives_the_camera_its_monte_carlo_truth(tmp_path):
    config = _config(tmp_path)
    path = tmp_path / "run.json"
    output = tmp_path / "run.pst"
    path.write_text(json.dumps(config))
    assert run([str(path), "-o", str(output)]) == 0
    metadata = _event_metadata(output)
    assert set(CAMERA_MC_KEYS) <= set(metadata)
    assert metadata["energy_gev"] == pytest.approx(1000.0)
    assert metadata["zenith_rad"] == pytest.approx(math.radians(20.0))
    # Atmosphere above: 35 g/cm2 along 20 deg zenith is 32.9 g/cm2 vertical, above 20 km.
    assert 20000.0 < metadata["first_interaction_m"] < 40000.0


def test_output_file_has_the_default_mode_of_a_new_file(tmp_path):
    config = _config(tmp_path)
    path = tmp_path / "run.json"
    output = tmp_path / "run.pst"
    path.write_text(json.dumps(config))
    previous = os.umask(0o022)
    try:
        assert run([str(path), "-o", str(output)]) == 0
    finally:
        os.umask(previous)
    assert stat.S_IMODE(output.stat().st_mode) == 0o644


def test_uncalibrated_model_is_flagged_in_the_stream_and_on_stderr(tmp_path, capsys):
    config = _config(tmp_path)
    path = tmp_path / "run.json"
    output = tmp_path / "run.pst"
    path.write_text(json.dumps(config))
    assert run([str(path), "-o", str(output)]) == 0
    assert "not calibrated" in capsys.readouterr().err
    run_record = next(r["metadata"] for r in Reader(str(output)) if r["type"] == "run")
    assert run_record["shower_model_calibrated"] == 0
    assert "not a calibrated production model" in run_record["shower_model_provenance"]

    model = json.loads((tmp_path / "model.json").read_text())
    model["calibrated"] = True
    (tmp_path / "model.json").write_text(json.dumps(model))
    assert run([str(path), "-o", str(output)]) == 0
    assert "not calibrated" not in capsys.readouterr().err
    run_record = next(r["metadata"] for r in Reader(str(output)) if r["type"] == "run")
    assert run_record["shower_model_calibrated"] == 1


@pytest.mark.parametrize("artifact", ["run.json", "model.json", "atmosphere.dat"])
def test_write_run_refuses_to_overwrite_an_input_artifact(tmp_path, artifact):
    from obdeect.shower.config import load
    from obdeect.shower.run import write_run

    path = tmp_path / "run.json"
    path.write_text(json.dumps(_config(tmp_path)))
    config = load(path)
    target = tmp_path / artifact
    before = target.read_bytes()
    link = tmp_path / "link.pst"
    link.symlink_to(target)
    for output in (target, link):
        with pytest.raises(ValueError, match="must differ from the configuration"):
            write_run(config, output)
        assert target.read_bytes() == before
    assert run([str(path), "-o", str(link)]) == 2
    assert target.read_bytes() == before
