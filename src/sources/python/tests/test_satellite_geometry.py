"""Analytic checks for generic satellite WGS84 geometry."""

import pytest
from obdeect.sources.satellite_geometry import (
    WGS84_A_M,
    WGS84_B_M,
    direction_to_sample_ecef,
    ecef_to_enu,
    ecef_to_geodetic,
    ecef_vector_to_enu,
    enu_basis,
    enu_vector_to_ecef,
    geodetic_to_ecef,
    ray_ellipsoid_intersection,
)


@pytest.mark.parametrize(
    ("latitude", "longitude", "height"),
    [(0.0, 0.0, 0.0), (38.2, -122.7, 1250.0), (-71.4, 179.8, 420_000.0), (90.0, 75.0, 10.0)],
)
def test_geodetic_ecef_round_trip(latitude, longitude, height):
    ecef = geodetic_to_ecef(latitude, longitude, height)
    recovered_latitude, recovered_longitude, recovered_height = ecef_to_geodetic(ecef)
    assert recovered_latitude == pytest.approx(latitude, abs=1e-10)
    assert recovered_height == pytest.approx(height, abs=1e-6)
    if abs(latitude) < 90.0:
        assert recovered_longitude == pytest.approx(longitude, abs=1e-10)


def test_longitude_wraps_through_dateline():
    ecef = geodetic_to_ecef(0.0, 181.0, 0.0)
    assert ecef_to_geodetic(ecef)[1] == pytest.approx(-179.0)


def test_enu_basis_is_orthonormal_and_round_trips_vectors():
    basis = enu_basis(37.0, -122.0)
    for i, first in enumerate(basis):
        assert sum(value * value for value in first) == pytest.approx(1.0)
        for second in basis[i + 1 :]:
            assert sum(first[j] * second[j] for j in range(3)) == pytest.approx(0.0, abs=1e-15)
    enu = (12.0, -34.0, 56.0)
    ecef = enu_vector_to_ecef(enu, 37.0, -122.0)
    assert ecef_vector_to_enu(ecef, 37.0, -122.0) == pytest.approx(enu)


def test_position_to_local_enu_uses_origin_and_rotation():
    origin = geodetic_to_ecef(0.0, 0.0, 0.0)
    east_point = geodetic_to_ecef(0.0, 0.00001, 0.0)
    east, north, up = ecef_to_enu(east_point, origin, 0.0, 0.0)
    assert east > 1.0
    assert abs(north) < 1e-8
    assert up < 0.0


def test_direction_to_geolocated_sample_is_normalized_and_points_toward_sample():
    direction = direction_to_sample_ecef((1.0, 2.0, 3.0), (1.0, 5.0, 7.0))
    assert direction == pytest.approx((0.0, 0.6, 0.8))
    with pytest.raises(ValueError, match="must differ"):
        direction_to_sample_ecef((1.0, 2.0, 3.0), (1.0, 2.0, 3.0))


def test_ray_intersections_cover_nadir_tangent_miss_and_away_direction():
    altitude = 500_000.0
    assert ray_ellipsoid_intersection(
        (0.0, 0.0, WGS84_B_M + altitude), (0.0, 0.0, -1.0)
    ) == pytest.approx(altitude, abs=1e-6)
    assert ray_ellipsoid_intersection(
        (WGS84_A_M, -1000.0, 0.0), (0.0, 1.0, 0.0), flattening=0.0
    ) == pytest.approx(1000.0)
    assert (
        ray_ellipsoid_intersection((WGS84_A_M + 1.0, -1000.0, 0.0), (0.0, 1.0, 0.0), flattening=0.0)
        is None
    )
    assert ray_ellipsoid_intersection((0.0, 0.0, WGS84_B_M + altitude), (0.0, 0.0, 1.0)) is None


@pytest.mark.parametrize(
    "call",
    [
        lambda: geodetic_to_ecef(91.0, 0.0, 0.0),
        lambda: ecef_to_geodetic((0.0, 0.0, 0.0)),
        lambda: ray_ellipsoid_intersection((1.0, 0.0, 0.0), (2.0, 0.0, 0.0)),
    ],
)
def test_invalid_geometry_inputs_are_rejected(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("z_sign", [-1, 1])
@pytest.mark.parametrize("x", [0.01, 1e-6])
def test_near_polar_ecef_height_and_round_trip(x, z_sign):
    position = (x, 0.0, z_sign * (WGS84_B_M + 400_000.0))
    latitude, longitude, height = ecef_to_geodetic(position)
    assert height == pytest.approx(400_000.0, abs=1e-6)
    assert geodetic_to_ecef(latitude, longitude, height) == pytest.approx(position, abs=1e-6)
