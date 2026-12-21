"""Satellite laser emission and curved single scattering to telescope spheres."""

from __future__ import annotations

import json
from collections.abc import Generator, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from math import isfinite
from operator import index
from pathlib import Path
from tempfile import TemporaryDirectory
from types import MappingProxyType
from typing import TYPE_CHECKING, Any

import numpy as np
from obdeect.sources.presets._common import photons_per_pulse
from obdeect.sources.satellite_geometry import (
    WGS84_A_M,
    WGS84_B_M,
    direction_to_sample_ecef,
    enu_basis,
    geodetic_to_ecef,
    ray_ellipsoid_intersection,
)
from obdeect.sources.source import CHUNK_ROWS, FRAMES, emit_chunk, normalize_emission, photon_count
from obdeect.stream import Writer
from obdeect.stream.stage import efficiency_status_record

if TYPE_CHECKING:
    from obdeect.propagation.profile import AtmosphereProfile
    from obdeect.propagation.scattering import ScatteringTable


def _vector(value, name):
    result = np.asarray(value, dtype=np.float64)
    if result.shape != (3,) or not np.isfinite(result).all():
        raise ValueError(f"{name} must have three finite components")
    return result


def _unit(value, name):
    vector = _vector(value, name)
    norm = np.linalg.norm(vector)
    if not isfinite(norm) or norm == 0:
        raise ValueError(f"{name} must have a finite, nonzero norm")
    return vector / norm


def photons_from_pulse_energy(energy_j: float, wavelength_nm: float) -> float:
    """Photon count for a monochromatic pulse, using the SI values of h and c."""
    if not all(isfinite(value) and value > 0 for value in (energy_j, wavelength_nm)):
        raise ValueError("pulse energy and wavelength must be finite and positive")
    photons = photons_per_pulse(energy_j, wavelength_nm)
    if not isfinite(photons) or photons <= 0:
        raise ValueError("pulse photon count is outside the floating-point range")
    return photons


@dataclass(frozen=True)
class SatelliteLaser:
    """An Earth-fixed pulse with point-source sampling and optional linear polarization."""

    position_ecef_m: tuple[float, float, float]
    direction_ecef: tuple[float, float, float]
    emission: Mapping[str, Any]
    polarization_ecef: tuple[float, float, float] | None = None

    @classmethod
    def from_geolocated_sample(
        cls,
        sensor_geodetic: tuple[float, float, float],
        sample_ecef_m: tuple[float, float, float],
        emission: Mapping[str, Any],
        polarization_ecef: tuple[float, float, float] | None = None,
    ) -> SatelliteLaser:
        """Build from WGS84 sensor lat/lon/height and a same-epoch ECEF beam sample."""
        origin = geodetic_to_ecef(*sensor_geodetic)
        direction = direction_to_sample_ecef(origin, sample_ecef_m)
        return cls(origin, direction, emission, polarization_ecef)

    def footprint_ecef_m(self) -> tuple[float, float, float] | None:
        """First WGS84 ellipsoid intersection of the beam axis, if present."""
        path = ray_ellipsoid_intersection(self.position_ecef_m, self.direction_ecef)
        if path is None:
            return None
        return (
            float(self.position_ecef_m[0] + path * self.direction_ecef[0]),
            float(self.position_ecef_m[1] + path * self.direction_ecef[1]),
            float(self.position_ecef_m[2] + path * self.direction_ecef[2]),
        )

    def __post_init__(self):
        position = _vector(self.position_ecef_m, "position_ecef_m")
        direction = _unit(self.direction_ecef, "direction_ecef")
        axes = (WGS84_A_M, WGS84_A_M, WGS84_B_M)
        if np.linalg.norm(position / axes) <= 1:
            raise ValueError("satellite position must be above the WGS84 ellipsoid")
        if self.polarization_ecef is not None:
            polarization = _unit(self.polarization_ecef, "polarization_ecef")
            if abs(np.dot(polarization, direction)) > 1e-10:
                raise ValueError("polarization_ecef must be transverse to direction_ecef")
            object.__setattr__(self, "polarization_ecef", tuple(map(float, polarization)))
        if {"kind", "position_m", "axis", "target", "to_plane_z0"} & self.emission.keys():
            raise ValueError("satellite emission uses its own geometry and receiver configuration")
        emission = normalize_emission({
            "angular": {"kind": "cone", "angle_deg": 0},
            **self.emission,
            "kind": "point",
            "position_m": [0, 0, 0],
            "axis": direction.tolist(),
        })
        object.__setattr__(self, "position_ecef_m", tuple(map(float, position)))
        object.__setattr__(self, "direction_ecef", tuple(map(float, direction)))
        emission["axis"] = tuple(direction)
        object.__setattr__(self, "emission", MappingProxyType(emission))


@dataclass(frozen=True)
class SatelliteReceiver:
    """Telescope sphere centred at a WGS84 geodetic position and ellipsoidal height."""

    telescope_id: int
    latitude_deg: float
    longitude_deg: float
    height_m: float
    radius_m: float

    def __post_init__(self):
        if not 0 <= index(self.telescope_id) < 2**16:
            raise ValueError("telescope_id must fit in the 16-bit Philox counter field")
        geodetic_to_ecef(self.latitude_deg, self.longitude_deg, self.height_m)
        if self.height_m < 0 or not isfinite(self.radius_m) or self.radius_m <= 0:
            raise ValueError("receiver height must be nonnegative and radius must be positive")


def iter_satellite_scatter(
    laser: SatelliteLaser,
    receivers: Sequence[SatelliteReceiver],
    table: ScatteringTable,
    *,
    earth_radius_m: float,
    seed: int,
    event: int = 0,
    points_per_photon: int = 32,
    air_profile: AtmosphereProfile | None = None,
) -> Iterator[tuple[int, dict[str, np.ndarray]]]:
    """Yield telescope ID and G sphere columns in each receiver's local north-west-up basis.

    Atmospheric altitude is geocentric radius minus the configured Earth radius.
    Weights include two-leg extinction. Times are relative to the pulse epoch and
    include two-leg vacuum travel plus air delay if a profile is supplied. Only
    molecular scattering generates rays.
    """
    try:
        from obdeect.propagation import _core
    except ModuleNotFoundError as error:
        if error.name != "obdeect.propagation":
            raise
        raise ModuleNotFoundError("satellite scattering requires obdeect-propagation") from error

    points = index(points_per_photon)
    if not 1 <= points <= 1024:
        raise ValueError("points_per_photon must be in 1..1024")
    if not isfinite(earth_radius_m) or earth_radius_m <= 0:
        raise ValueError("earth_radius_m must be finite and positive")
    seed, event = index(seed), index(event)
    if not 0 <= seed < 2**64 or not 0 <= event < 2**32:
        raise ValueError("seed and event must fit in uint64 and uint32, respectively")
    if len({receiver.telescope_id for receiver in receivers}) != len(receivers):
        raise ValueError("telescope ids must be unique")
    geometry = []
    for receiver in receivers:
        coordinates = receiver.latitude_deg, receiver.longitude_deg
        east, north, up = enu_basis(*coordinates)
        geometry.append((
            receiver,
            geodetic_to_ecef(*coordinates, receiver.height_m),
            (north, tuple(-value for value in east), up),
        ))
    count = photon_count(laser.emission, seed=seed, event=event)
    batch_size = CHUNK_ROWS // points
    for first in range(0, count, batch_size):
        columns = emit_chunk(
            laser.emission,
            seed=seed,
            event=event,
            first_index=first,
            rows=min(count - first, batch_size),
        )
        for receiver, position, basis in geometry:
            yield (
                receiver.telescope_id,
                _core.satellite_scatter(
                    *(columns[name] for name in ("cx", "cy", "cz", "t", "w", "wavelength")),
                    table,
                    laser.position_ecef_m,
                    laser.polarization_ecef,
                    position,
                    basis,
                    receiver.radius_m,
                    earth_radius_m,
                    seed,
                    event,
                    receiver.telescope_id,
                    first,
                    points,
                    air_profile._core if air_profile is not None else None,
                ),
            )


@contextmanager
def _satellite_writer(output: str | Path) -> Generator[Writer]:
    producer = "obdeect.sources.satellite"
    if str(output) == "-":
        with Writer(output, producer) as writer:
            yield writer
        return
    destination = Path(output)
    with TemporaryDirectory(prefix=".obdeect-satellite-", dir=destination.parent) as temporary:
        stream_path = Path(temporary) / destination.name
        with Writer(stream_path, producer) as writer:
            yield writer
        stream_path.replace(destination)


def write_satellite_scatter(
    output: str | Path,
    laser: SatelliteLaser,
    receivers: Sequence[SatelliteReceiver],
    table: ScatteringTable,
    *,
    earth_radius_m: float,
    seed: int,
    event: int = 1,
    points_per_photon: int = 32,
    air_profile: AtmosphereProfile | None = None,
    epoch_utc: str | None = None,
) -> None:
    """Write one pulse to a G sphere photon stream with atmosphere efficiency status.

    Receivers use contiguous telescope IDs starting at 1, as required by the
    telescope radius array in the stream. The absolute epoch is optional metadata.
    The photon times are always offsets from the epoch, in nanoseconds.
    """
    ordered = sorted(receivers, key=lambda telescope: telescope.telescope_id)
    if not ordered or [receiver.telescope_id for receiver in ordered] != list(
        range(1, len(ordered) + 1)
    ):
        raise ValueError("stream receiver IDs must be contiguous starting at 1")
    run = {
        "ground_representation": "sphere",
        "curvature_applied": 1,
        "refraction_applied": 0,
        "satellite_air_delay_applied": int(air_profile is not None),
        "satellite_geometry_version": 1,
        "satellite_seed": str(index(seed)),
        "satellite_points_per_photon": index(points_per_photon),
        "satellite_emission": json.dumps(dict(laser.emission), sort_keys=True),
        "earth_radius_m": earth_radius_m,
        "n_telescopes": len(ordered),
        "telescope_r_m": [receiver.radius_m for receiver in ordered],
        "telescope_latitude_deg": [receiver.latitude_deg for receiver in ordered],
        "telescope_longitude_deg": [receiver.longitude_deg for receiver in ordered],
        "telescope_ellipsoidal_height_m": [receiver.height_m for receiver in ordered],
        "wavelength_min_nm": float(table.first_wavelength_nm),
        "wavelength_max_nm": float(table.last_wavelength_nm),
        "satellite_position_ecef_m": laser.position_ecef_m,
        "satellite_direction_ecef": laser.direction_ecef,
    }
    if laser.polarization_ecef is not None:
        run["satellite_polarization_ecef"] = laser.polarization_ecef
    event_metadata: dict[str, int | str] = {"event_number": event}
    if epoch_utc is not None:
        event_metadata["epoch_utc"] = epoch_utc
    with _satellite_writer(output) as writer:
        writer.write("run", run)
        writer.write(
            "efficiency_status",
            efficiency_status_record({
                "atmosphere": {"state": "applied", "source": "satellite scattering paths"}
            }),
        )
        writer.write("event", event_metadata)
        for receiver in ordered:
            telescope = receiver.telescope_id
            writer.write("telescope", {"telescope_id": telescope, "frame": FRAMES["ground"]})
            rows = 0
            weight = 0.0
            for _, columns in iter_satellite_scatter(
                laser,
                [receiver],
                table,
                earth_radius_m=earth_radius_m,
                seed=seed,
                event=event,
                points_per_photon=points_per_photon,
                air_profile=air_profile,
            ):
                if columns["w"].size:
                    writer.write_photons(telescope, "ground", rows, columns)
                    rows += columns["w"].size
                    weight += float(columns["w"].sum(dtype=np.float64))
            writer.write("telescope_end", {"telescope_id": telescope, "photons": weight})
        writer.write("event_end", {})
        writer.write("run_end", {})
