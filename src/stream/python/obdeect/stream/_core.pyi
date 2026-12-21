"""Type stubs for the native photon-stream core (``obdeect.stream._core``).

Keep in sync with ``src/stream/python/obdeect/stream/cpp/bindings/core.cpp``.
"""

from collections.abc import Iterator, Mapping, Sequence
from typing import Any

import numpy.typing as npt

#: Frame name -> frame id of the photon-stream format.
frame_ids: dict[str, int]

#: Major and minor version of the photon-stream format written by this core.
format_major: int
format_minor: int

#: Largest number of photon rows in one chunk.
max_chunk_rows: int

def core_version() -> tuple[int, int, int]:
    """Version of the compiled core."""

def column_names() -> list[str]:
    """Names of the photon columns of the stream (canonical order)."""

def metadata_record_names() -> list[str]:
    """Record types that carry metadata."""

class Reader:
    """Iterates over the records of a photon stream; use as a context manager."""

    def __init__(self, path: str, photon_telescopes: Sequence[int] | None = None) -> None: ...
    def __iter__(self) -> Iterator[dict[str, Any]]: ...
    def __next__(self) -> dict[str, Any]: ...
    def close(self) -> None: ...

class Writer:
    """Writes a photon stream; use as a context manager."""

    def __init__(self, path: str, producer: str) -> None: ...
    def write(self, record_type: str, metadata: Mapping[str, Any]) -> None: ...
    def write_blob(self, eventio_type: int, eventio_id: int, data: bytes) -> None: ...
    def write_photons(
        self,
        telescope_id: int,
        frame: int,
        first_index: int,
        columns: Mapping[str, npt.NDArray[Any]],
    ) -> None: ...
    def abort(self) -> None: ...
    def close(self) -> None: ...

def reject_same_file(input_path: str, output_path: str) -> None:
    """Raise ValueError if the output is the same file as the input (also via links)."""

def corsika_to_stream(input_path: str, output_path: str) -> None:
    """Convert a CORSIKA photon file to a photon stream."""

def stream_to_simtel(
    input_path: str,
    output_path: str,
    camera: Sequence[tuple[int, int, float]],
    allow_pending: Sequence[str],
    scaled_factors: Sequence[str],
    unity_factors: Sequence[str],
    bypass_optics: int | None,
) -> None:
    """Convert a photon stream to a sim_telarray-format file."""

def stream_to_grisu(
    input_path: str,
    output_path: str,
    telescope_config: str,
    qe: float | None,
    expand_bunches: bool,
    event_details: bool,
    primary_id: int | None,
    energy_gev: float | None,
    telescope_zenith_deg: float | None,
    telescope_azimuth_deg: float | None,
    first_interaction_m: float | None,
) -> str:
    """Convert a photon stream to a GRISU-format file; returns the summary."""

def stream_to_unit_photons(
    input_path: str,
    output_path: str,
    keep: float,
    fov_radius_deg: float | None,
    telescope_zenith_deg: float | None,
    telescope_azimuth_deg: float | None,
    seed: int,
    max_photons: float,
) -> int:
    """Convert weighted photons to unit-weight photons; returns the number written."""

def parse_camera_map(text: str) -> list[tuple[int, int, float]]:
    """Parse a camera map (pixel id, telescope id, factor)."""
