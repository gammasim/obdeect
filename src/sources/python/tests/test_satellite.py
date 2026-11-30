"""Satellite source to telescope-sphere integration tests."""

from pathlib import Path

import numpy as np
import pytest
from obdeect.sources.satellite import (
    SatelliteLaser,
    SatelliteReceiver,
    iter_satellite_scatter,
    photons_from_pulse_energy,
    write_satellite_scatter,
)
from obdeect.stream import Reader


def test_satellite_scatter_reaches_telescope_sphere(tmp_path):
    ScatteringTable = pytest.importorskip("obdeect.propagation.scattering").ScatteringTable
    AtmosphereProfile = pytest.importorskip("obdeect.propagation.profile").AtmosphereProfile
    root = Path(__file__).resolve().parents[4]
    table = ScatteringTable(str(root / "src/propagation/cpp/tests/data/scattering_exponential.dat"))
    radius = 6378137.0
    laser = SatelliteLaser(
        (radius + 400000, 0, 0),
        (-1, 0, 0),
        {
            "photons": 4,
            "angular": {"kind": "cone", "angle_deg": 0},
            "spectrum": {"kind": "fixed", "wavelength_nm": 355},
        },
        (0, 1, 0),
    )
    receiver = SatelliteReceiver(1, 0, 0.05, 1000, 2)
    args = (laser, [receiver], table)
    options = {"earth_radius_m": radius, "seed": 12, "points_per_photon": 8}
    ((telescope_id, columns),) = iter_satellite_scatter(*args, **options)
    ((_, repeat),) = iter_satellite_scatter(*args, **options)
    assert telescope_id == 1
    assert 0 < len(columns["w"]) <= 32
    assert np.all(columns["w"] > 0)
    assert np.all(columns["t"] > 1_000_000)
    xyz = np.stack([columns[name] for name in ("x", "y", "z")])
    direction = np.stack([columns[name] for name in ("cx", "cy", "cz")])
    np.testing.assert_allclose(np.linalg.norm(xyz, axis=0), 2, atol=1e-5)
    assert np.all(np.sum(xyz * direction, axis=0) <= 0)
    for name, values in columns.items():
        np.testing.assert_array_equal(values, repeat[name])
    path = tmp_path / "satellite.pst"
    write_satellite_scatter(path, *args, **options, event=0)
    with Reader(path) as reader:
        records = {record["type"]: record for record in reader}
    assert records["efficiency_status"]["metadata"]["atmosphere.state"] == "applied"
    assert records["run"]["metadata"]["ground_representation"] == "sphere"
    assert records["run"]["metadata"]["curvature_applied"] == 1
    for name, values in columns.items():
        np.testing.assert_array_equal(values, records["photons"]["columns"][name])

    original = path.read_bytes()
    with pytest.raises(ValueError, match="points_per_photon"):
        write_satellite_scatter(path, *args, earth_radius_m=radius, seed=12, points_per_photon=0)
    assert path.read_bytes() == original

    profile = AtmosphereProfile(
        root / "src/propagation/cpp/tests/data/atmprof_ecmwf_north_winter_fixed.dat"
    )
    ((_, delayed),) = iter_satellite_scatter(*args, **options, air_profile=profile)
    assert np.all(delayed["t"] > columns["t"])
    np.testing.assert_array_equal(delayed["w"], columns["w"])

    hidden = SatelliteReceiver(1, 0, 180, 1000, 2)
    ((_, occulted),) = iter_satellite_scatter(laser, [hidden], table, **options)
    assert not occulted["w"].size


def test_satellite_pulse_from_geolocated_sample():
    radius = 6378137.0
    photons = photons_from_pulse_energy(0.032, 355)
    assert photons == pytest.approx(5.72e16, rel=1e-3)
    laser = SatelliteLaser.from_geolocated_sample(
        (0, 0, 400000),
        (radius + 10000, 0, 0),
        {
            "photons": photons,
            "bunch_size": 1e12,
            "spectrum": {"kind": "fixed", "wavelength_nm": 355},
        },
    )
    assert laser.position_ecef_m == (radius + 400000, 0, 0)
    assert laser.direction_ecef == (-1, 0, 0)
    assert laser.footprint_ecef_m() == pytest.approx((radius, 0, 0), abs=1e-7)
    with pytest.raises(ValueError, match="transverse"):
        SatelliteLaser(laser.position_ecef_m, laser.direction_ecef, {}, (-1, 0, 0))


def test_satellite_emission_axis_cannot_be_mutated():
    laser = SatelliteLaser(
        (6778137, 0, 0),
        (-1, 0, 0),
        {"photons": 1, "spectrum": {"kind": "fixed", "wavelength_nm": 355}},
    )
    with pytest.raises(TypeError):
        laser.emission["axis"][0] = 1
    assert tuple(laser.emission["axis"]) == laser.direction_ecef
