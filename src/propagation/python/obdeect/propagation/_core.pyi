"""Type stubs for the native propagation core (``obdeect.propagation._core``).

Keep in sync with ``src/propagation/cpp/bindings/core.cpp``. Signatures are those of the
bindings' docstrings, so ``ty`` checks Python call sites against the native contract.
"""

from collections.abc import Mapping, Sequence

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]

def core_version() -> tuple[int, int, int]:
    """Version of the compiled core."""

def propagation_time_ns(path_m: float, group_index: float) -> float:
    """Propagation time [ns] of a path [m] at a group index."""

class AtmosphereProfile:
    """Atmospheric profile: density, thickness and refractive index against height."""

    #: Number of levels of the profile.
    levels: int
    #: Lowest and highest height [m] of the profile.
    bottom_m: float
    top_m: float

    def __init__(self, path: str) -> None:
        """Read an atmprof table (altitude km, density, thickness, n-1)."""

    def density(self, height_m: FloatArray) -> FloatArray: ...
    def thickness(self, height_m: FloatArray) -> FloatArray: ...
    def refractive_index_minus_one(self, height_m: FloatArray) -> FloatArray: ...
    def group_index(self, observation_level_m: float) -> float: ...

class RefractionTables:
    """Refraction tables for a profile and observation level."""

    #: Observation level [m a.s.l.] of the tables.
    observation_level_m: float
    #: Ambient refractive index (n - 1) at the observation level.
    etadsn: float

    def __init__(self, profile: AtmosphereProfile, observation_level_m: float) -> None: ...

class TransmissionTable:
    """Wavelength-, height- and airmass-dependent atmospheric transmission."""

    first_wavelength_nm: float
    last_wavelength_nm: float
    observation_level_m: float
    wavelength_interpolation: str

    def __init__(
        self, path: str, site_altitude_m: float, wavelength_interpolation: str = "linear"
    ) -> None: ...
    def optical_depth(self, wavelength_nm: FloatArray, height_m: FloatArray) -> FloatArray: ...
    def transmission(
        self, wavelength_nm: FloatArray, zem_m: FloatArray, airmass: FloatArray
    ) -> FloatArray: ...
    def transmission2(
        self,
        wavelength_nm: FloatArray,
        zem_m: FloatArray,
        airmass: FloatArray,
        od_tel: FloatArray,
        od_focus: FloatArray,
    ) -> FloatArray: ...
    def telescope_depths(self, telescope_altitude_m: float, pathlen_m: float) -> tuple: ...

class ScatteringTable:
    """Scattering table of an atmosphere."""

    first_wavelength_nm: float
    last_wavelength_nm: float
    min_altitude_m: float
    max_altitude_m: float

    def __init__(self, path: str) -> None: ...
    def profile(self, wavelength_nm: FloatArray, altitude_m: FloatArray) -> tuple: ...

def refract(
    tables: RefractionTables,
    height_m: FloatArray,
    cx: FloatArray,
    cy: FloatArray,
    x_m: FloatArray,
    y_m: FloatArray,
    t_ns: FloatArray,
) -> tuple:
    """Bend photons emitted at ``height_m``; returns (cx, cy, x_m, y_m, t_ns, bent)."""

def straight_path_air_delay_ns(
    profile: AtmosphereProfile, height_low_m: float, height_high_m: float, zenith_rad: float
) -> float:
    """Extra light travel time over a straight path between two heights [ns]."""

def apply_extinction(
    columns: dict,
    table: TransmissionTable,
    telescope_altitude_m: float,
    envelope_wavelength: FloatArray,
    envelope_value: FloatArray,
    seed: int,
    event: int,
    telescope: int,
    first_index: int,
    weighted: bool,
    wavelength_range: tuple[float, float],
    pathlen_m: float,
) -> dict:
    """Apply atmospheric extinction to photon columns."""

def scatter(
    columns: dict,
    table: ScatteringTable,
    transmission: TransmissionTable,
    telescopes: Sequence[tuple[int, float, float, float, float]],
    seed: int,
    event: int,
    first_index: int,
    n_points: int,
) -> dict:
    """Apply atmospheric scattering to photon columns."""

def satellite_scatter(
    cx: npt.NDArray[np.float32],
    cy: npt.NDArray[np.float32],
    cz: npt.NDArray[np.float32],
    time: npt.NDArray[np.float32],
    weight: npt.NDArray[np.float32],
    wavelength: npt.NDArray[np.float32],
    table: ScatteringTable,
    origin: Sequence[float],
    polarization: Sequence[float] | None,
    centre: Sequence[float],
    local_axes: Sequence[Sequence[float]],
    receiver_radius: float,
    earth_radius: float,
    seed: int,
    event: int,
    telescope: int,
    first: int,
    points: int,
    air_profile: AtmosphereProfile | None,
) -> dict:
    """Scatter laser photons towards a telescope receiver."""

def propagate(
    input_path: str,
    output_path: str,
    transmission_path: str | None,
    site_altitude_m: float,
    profile_path: str | None,
    envelope_paths: Sequence[tuple[str, str]],
    wavelength_range: tuple[float, float] | None,
    seed: int,
    mode: str,
    store_p: bool,
    scattering_path: str | None,
    scattering_points: int,
    pathlen_m: float,
    telescope_pathlen_m: Mapping[int, float],
    geometry_only: bool,
    curvature: str,
    earth_radius_m: float | None,
    telescopes: Sequence[int] | None,
    threads: int,
    scattering_primaries: Sequence[int] | None,
    wavelength_interpolation: str,
    dispersion_reference_nm: float | None,
    ground_representation: str,
) -> dict:
    """Run the atmosphere stage on a photon stream file."""

def to_sky(input_path: str, output_path: str, profile_path: str | None) -> dict:
    """Convert photons to the sky frame."""
