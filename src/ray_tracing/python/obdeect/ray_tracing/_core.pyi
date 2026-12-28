"""Type stubs for the native ray-tracing core (``obdeect.ray_tracing._core``).

Keep in sync with ``src/ray_tracing/cpp/bindings/core.cpp``. Signatures are those of the
bindings' docstrings, so ``ty`` checks Python call sites against the native contract.
"""

from collections.abc import Sequence
from typing import Any, overload

import numpy as np
import numpy.typing as npt

#: Model format version written by this core.
MODEL_SCHEMA: str

#: Photon status id -> status name.
STATUS_NAMES: tuple[str, ...]

FloatArray = npt.NDArray[np.float64]
Float32Array = npt.NDArray[np.float32]
Uint64Array = npt.NDArray[np.uint64]

class ThreadPool:
    """Pool of worker threads for tracing."""

    def __init__(self, threads: int = 0) -> None: ...
    #: Number of worker threads.
    size: int

class Model:
    """Immutable compiled optical model."""

    @overload
    def __init__(self, json: str) -> None: ...
    @overload
    def __init__(self, document: dict) -> None: ...
    def mirrors_support(self, direction: FloatArray) -> list[tuple[str, float]]: ...
    def optics_bottoms(self, normal: FloatArray) -> list[tuple[str, float]]: ...
    def incoming_top(self) -> tuple[float, str] | None: ...
    def check_input_plane(
        self,
        rotation: FloatArray,
        offset_m: FloatArray,
        plane_z: float,
        length_unit_m: float,
        lower: bool,
    ) -> None:
        """Raise ValueError if the input plane cuts an optic photons must not start below."""
    def trace(
        self,
        position_m: FloatArray,
        direction: FloatArray,
        wavelength_nm: FloatArray,
        time_ns: FloatArray,
        weight: FloatArray,
        photon_id: Uint64Array,
        *,
        seed: int,
        apply_responses: bool = True,
        threads: int = 0,
        direct: bool = False,
        outputs: Sequence[str] | None = None,
        detected_only: bool = False,
        classify_losses: bool = True,
        pool: ThreadPool | None = None,
    ) -> dict: ...
    def trace_bunches(
        self,
        x: Float32Array,
        y: Float32Array,
        cx: Float32Array,
        cy: Float32Array,
        time_ns: Float32Array,
        zem: Float32Array,
        size: Float32Array,
        wavelength_nm: Float32Array,
        bunch_id: Uint64Array,
        rotation: FloatArray,
        offset_m: FloatArray,
        length_unit_m: float,
        plane_z: float,
        *,
        seed: int,
        event: int = 0,
        telescope: int = 0,
        acceptance: tuple[FloatArray, FloatArray, FloatArray] | None = None,
        wavelength_density: tuple[FloatArray, FloatArray] | None = None,
        wavelength_law: tuple[float, float] | None = None,
        unweighting: bool = True,
        classify_losses: bool = True,
        normalise_transmission: bool = False,
        cz: Float32Array | None = None,
        lower_plane_z: float | None = None,
        z: Float32Array | None = None,
        path: FloatArray | None = None,
        direct: bool = False,
        pool: ThreadPool,
    ) -> dict: ...
    def obscurer_crossings(
        self, start: FloatArray, end: FloatArray, leg: npt.NDArray[np.uint8]
    ) -> tuple[Any, Any]: ...

class Emitter:
    """Photon emitter of an optical model."""

    @overload
    def __init__(
        self,
        position_m: FloatArray,
        axis: FloatArray,
        intensity_u: FloatArray,
        intensity: FloatArray,
        pulse_time_ns: FloatArray,
        pulse: FloatArray,
        disk_centre_m: FloatArray,
        disk_normal: FloatArray,
        disk_radius_m: float,
        wavelength_nm: float,
    ) -> None: ...
    @overload
    def __init__(
        self,
        position_m: FloatArray,
        axis: FloatArray,
        theta_x_deg: FloatArray,
        theta_y_deg: FloatArray,
        value: npt.NDArray[np.float64],
        pulse_time_ns: FloatArray,
        pulse: FloatArray,
        disk_centre_m: FloatArray,
        disk_normal: FloatArray,
        disk_radius_m: float,
        wavelength_nm: float,
    ) -> None: ...
    def candidate_count(self, emitted: float, first_id: int, seed: int) -> int: ...
    def candidates_per_photon(self) -> float: ...
    def sample(self, first_id: int, count: int, seed: int) -> dict: ...

def ground_to_telescope_rotation(zenith_deg: float, azimuth_deg: float) -> Any:
    """Rotation matrix from the ground to the telescope frame."""

def camera_frame(
    position_m: FloatArray,
    direction: FloatArray,
    *,
    vertex_z_m: float = 0.0,
) -> tuple[FloatArray, FloatArray]:
    """Camera frame (C) of telescope-frame photons, rows of (n, 3) arrays.

    C is T translated along z: directions are unchanged (a dual mirror has cz < 0, a single mirror
    cz > 0). z is measured from vertex_z_m; the camera plane is z = 0. Returns (position,
    direction).
    """

def circumradius(aperture: str, diameter_m: float) -> float:
    """Radius [m] of the circle that encloses an aperture (ValueError for an unknown shape)."""

def obscurer_top_z(obscurer: dict[str, Any]) -> float:
    """Highest z [m] of an obscurer record."""

def obscurer_support(obscurer: dict[str, Any], direction: FloatArray) -> float:
    """Maximum dot product with a direction over an obscurer record."""

def asphere_support(
    asphere: dict[str, Any], direction: FloatArray, *, margin: bool = True
) -> float:
    """Bound on the dot product over an asphere record."""

def mirror_support(mirror: dict[str, Any], direction: FloatArray, *, margin: bool = True) -> float:
    """Bound on the dot product over a mirror record, alignments included."""

def optics_top_z(optics: dict[str, Any], *, margin: bool = True) -> float:
    """Highest z [m] of any optical element of an optics record."""

def input_planes(model: str, zenith_deg: float, azimuth_deg: float) -> tuple[float, float]:
    """Input planes of a model at a pointing."""

def sample_source(
    towards_source: FloatArray,
    distance_m: float,
    disk_radius_m: float,
    disk_z_m: float,
    start_z_m: float,
    wavelength_nm: float,
    propagation_group_index: float,
    first_id: int,
    count: int,
    seed: int,
) -> dict:
    """Sample photons of a source."""

def sample_spectrum(
    wavelength_nm: FloatArray,
    density: FloatArray,
    first_id: int,
    count: int,
    seed: int,
) -> Any:
    """Sample photons of a spectrum."""

def trace_many(
    items: Sequence[tuple[Model, dict, bool, bool, Sequence[str] | None, bool, bool]],
    *,
    seed: int,
    pool: ThreadPool,
) -> list:
    """Trace photon bunches through several models."""

def trace_stream(
    input: str,
    output: str,
    models: Sequence[tuple[int | None, str]],
    *,
    seed: int,
    threads: int = 0,
    telescopes: Sequence[int] | None = None,
    pointing: tuple[float, float] | None = None,
    telescope_transmission: str = "full",
) -> tuple[int, int, int]:
    """Trace a photon stream through optical models; returns the photon counts."""
