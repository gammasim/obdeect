"""The shipped example must stay runnable with a single command."""

import hashlib
import shutil
from importlib import resources
from pathlib import Path

import numpy as np
import pytest
from obdeect.shower.cli import run
from obdeect.stream import Reader

EXAMPLE = Path(__file__).resolve().parents[4] / "src" / "shower" / "examples" / "gamma-1tev"


def test_example_runs_and_records_input_hashes(tmp_path):
    for name in ("run.json", "atmosphere.dat", "de-naurois-rolland-v1.json"):
        shutil.copyfile(EXAMPLE / name, tmp_path / name)
    output = tmp_path / "emission.pst"
    assert run([str(tmp_path / "run.json"), "-o", str(output)]) == 0

    records = list(Reader(str(output)))
    run_metadata = next(r["metadata"] for r in records if r["type"] == "run")
    assert (
        run_metadata["shower_model_sha256"]
        == hashlib.sha256((tmp_path / "de-naurois-rolland-v1.json").read_bytes()).hexdigest()
    )
    assert (
        run_metadata["atmosphere_profile_sha256"]
        == hashlib.sha256((tmp_path / "atmosphere.dat").read_bytes()).hexdigest()
    )

    telescope_ids = set()
    total_weight = 0.0
    for record in records:
        if record["type"] != "photons":
            continue
        assert record["frame"] == 0  # sky frame
        np.testing.assert_array_less(0.0, record["columns"]["wavelength"])
        telescope_ids.add(record["telescope_id"])
        total_weight += float(np.sum(record["columns"]["w"]))
    assert telescope_ids == {1, 2, 3, 4}
    assert total_weight > 0.0


def test_example_model_matches_package_model():
    example_model = (EXAMPLE / "de-naurois-rolland-v1.json").read_bytes()
    package_model = (
        resources.files("obdeect.shower") / "models" / "de-naurois-rolland-v1.json"
    ).read_bytes()
    assert example_model == package_model


def test_example_is_installed_with_package():
    package_root = Path(str(resources.files("obdeect.shower")))
    if package_root == EXAMPLE.parents[1] / "python" / "obdeect" / "shower":
        pytest.skip("source-tree layout: the install rule only applies to built wheels")
    installed = package_root / "examples" / "gamma-1tev"
    for name in ("run.json", "atmosphere.dat", "de-naurois-rolland-v1.json", "README.md"):
        assert (installed / name).is_file(), name
