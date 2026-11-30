"""WGS84 and local east-north-up geometry for satellite source inputs.

Coordinates are in metres and angles are in degrees. ECEF vectors use the WGS84
Earth-fixed frame; ENU vectors are local to the supplied geodetic latitude and
longitude. The ellipsoid intersection returns distance along a unit ray.
"""

import math
from collections.abc import Sequence

WGS84_A_M = 6_378_137.0
WGS84_F = 1.0 / 298.257223563
WGS84_B_M = WGS84_A_M * (1.0 - WGS84_F)
Vec3 = tuple[float, float, float]


def _vec3(value: Sequence[float], name: str) -> Vec3:
    if len(value) != 3:
        raise ValueError(f"{name} must contain three coordinates")
    x, y, z = map(float, value)
    result = x, y, z
    if not all(math.isfinite(component) for component in result):
        raise ValueError(f"{name} coordinates must be finite")
    return result


def _latitude_longitude(latitude_deg: float, longitude_deg: float) -> tuple[float, float]:
    latitude = float(latitude_deg)
    longitude = float(longitude_deg)
    if not math.isfinite(latitude) or not -90.0 <= latitude <= 90.0:
        raise ValueError("latitude_deg must be finite and in [-90, 90]")
    if not math.isfinite(longitude):
        raise ValueError("longitude_deg must be finite")
    return math.radians(latitude), math.radians(longitude)


def geodetic_to_ecef(latitude_deg: float, longitude_deg: float, height_m: float) -> Vec3:
    """Convert WGS84 geodetic latitude, longitude and ellipsoidal height to ECEF."""
    latitude, longitude = _latitude_longitude(latitude_deg, longitude_deg)
    height = float(height_m)
    if not math.isfinite(height):
        raise ValueError("height_m must be finite")
    eccentricity_squared = WGS84_F * (2.0 - WGS84_F)
    sin_lat = math.sin(latitude)
    cos_lat = math.cos(latitude)
    prime_vertical = WGS84_A_M / math.sqrt(1.0 - eccentricity_squared * sin_lat**2)
    return (
        (prime_vertical + height) * cos_lat * math.cos(longitude),
        (prime_vertical + height) * cos_lat * math.sin(longitude),
        (prime_vertical * (1.0 - eccentricity_squared) + height) * sin_lat,
    )


def ecef_to_geodetic(position_ecef_m: Sequence[float]) -> tuple[float, float, float]:
    """Convert ECEF coordinates to WGS84 latitude, wrapped longitude and ellipsoid height."""
    x, y, z = _vec3(position_ecef_m, "position_ecef_m")
    p = math.hypot(x, y)
    if p == 0.0 and z == 0.0:
        raise ValueError("geodetic coordinates are undefined at the Earth centre")
    longitude = math.atan2(y, x)
    if p == 0.0:
        latitude = math.copysign(math.pi / 2.0, z)
        height = abs(z) - WGS84_B_M
    else:
        e2 = WGS84_F * (2.0 - WGS84_F)
        ep2 = (WGS84_A_M**2 - WGS84_B_M**2) / WGS84_B_M**2
        theta = math.atan2(z * WGS84_A_M, p * WGS84_B_M)
        latitude = math.atan2(
            z + ep2 * WGS84_B_M * math.sin(theta) ** 3,
            p - e2 * WGS84_A_M * math.cos(theta) ** 3,
        )
        for _ in range(5):
            sin_lat = math.sin(latitude)
            n = WGS84_A_M / math.sqrt(1.0 - e2 * sin_lat**2)
            latitude = math.atan2(z + e2 * n * sin_lat, p)
        sin_lat = math.sin(latitude)
        n = WGS84_A_M / math.sqrt(1.0 - e2 * sin_lat**2)
        cos_lat = math.cos(latitude)
        height = p * cos_lat + z * sin_lat - n * (1.0 - e2 * sin_lat**2)
    return math.degrees(latitude), math.degrees(longitude), height


def enu_basis(latitude_deg: float, longitude_deg: float) -> tuple[Vec3, Vec3, Vec3]:
    """Return orthonormal ECEF basis vectors for local east, north and up."""
    latitude, longitude = _latitude_longitude(latitude_deg, longitude_deg)
    slat, clat = math.sin(latitude), math.cos(latitude)
    slon, clon = math.sin(longitude), math.cos(longitude)
    east = (-slon, clon, 0.0)
    north = (-slat * clon, -slat * slon, clat)
    up = (clat * clon, clat * slon, slat)
    return east, north, up


def ecef_to_enu(
    position_ecef_m: Sequence[float],
    origin_ecef_m: Sequence[float],
    latitude_deg: float,
    longitude_deg: float,
) -> Vec3:
    """Translate an ECEF point to an origin and express it in that origin's ENU frame."""
    position = _vec3(position_ecef_m, "position_ecef_m")
    origin = _vec3(origin_ecef_m, "origin_ecef_m")
    delta = tuple(position[i] - origin[i] for i in range(3))
    return ecef_vector_to_enu(delta, latitude_deg, longitude_deg)


def ecef_vector_to_enu(
    vector_ecef: Sequence[float], latitude_deg: float, longitude_deg: float
) -> Vec3:
    """Rotate an ECEF vector into local east, north, up components."""
    vector = _vec3(vector_ecef, "vector_ecef")
    east, north, up = enu_basis(latitude_deg, longitude_deg)
    return math.sumprod(vector, east), math.sumprod(vector, north), math.sumprod(vector, up)


def enu_vector_to_ecef(
    vector_enu: Sequence[float], latitude_deg: float, longitude_deg: float
) -> Vec3:
    """Rotate a local east, north, up vector into ECEF components."""
    vector = _vec3(vector_enu, "vector_enu")
    x, y, z = zip(*enu_basis(latitude_deg, longitude_deg), strict=True)
    return math.sumprod(vector, x), math.sumprod(vector, y), math.sumprod(vector, z)


def direction_to_sample_ecef(
    origin_ecef_m: Sequence[float], sample_ecef_m: Sequence[float]
) -> Vec3:
    """Return the unit ECEF direction from an origin toward a geolocated sample."""
    origin = _vec3(origin_ecef_m, "origin_ecef_m")
    sample = _vec3(sample_ecef_m, "sample_ecef_m")
    x, y, z = (target - start for target, start in zip(sample, origin, strict=True))
    distance = math.hypot(x, y, z)
    if distance == 0.0 or not math.isfinite(distance):
        raise ValueError("origin and sample positions must differ by a finite distance")
    return x / distance, y / distance, z / distance


def ray_ellipsoid_intersection(
    origin_ecef_m: Sequence[float],
    direction_ecef: Sequence[float],
    *,
    semi_major_axis_m: float = WGS84_A_M,
    flattening: float = WGS84_F,
) -> float | None:
    """Return nearest nonnegative ray distance to an oblate ellipsoid, or ``None``.

    ``direction_ecef`` must be a unit vector. A tangent contact is included.
    """
    ox, oy, oz = _vec3(origin_ecef_m, "origin_ecef_m")
    dx, dy, dz = _vec3(direction_ecef, "direction_ecef")
    a, f = float(semi_major_axis_m), float(flattening)
    if not math.isfinite(a) or a <= 0.0 or not math.isfinite(f) or not 0.0 <= f < 1.0:
        raise ValueError(
            "ellipsoid requires positive finite semi-major axis and flattening in [0, 1)"
        )
    norm = math.sqrt(dx * dx + dy * dy + dz * dz)
    if not math.isclose(norm, 1.0, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError("direction_ecef must be a unit vector")
    b = a * (1.0 - f)
    scaled_origin = (ox / a, oy / a, oz / b)
    scaled_direction = (dx / a, dy / a, dz / b)
    qa = sum(component * component for component in scaled_direction)
    closest_distance = -sum(scaled_origin[i] * scaled_direction[i] for i in range(3)) / qa
    closest_point = tuple(
        scaled_origin[i] + closest_distance * scaled_direction[i] for i in range(3)
    )
    closest_radius_squared = sum(component * component for component in closest_point)
    miss = closest_radius_squared - 1.0
    tolerance = 16.0 * math.ulp(max(closest_radius_squared, 1.0))
    if miss > tolerance:
        return None
    half_chord = math.sqrt(max(0.0, -miss) / qa)
    distances = sorted((closest_distance - half_chord, closest_distance + half_chord))
    return next((distance for distance in distances if distance >= 0.0), None)
