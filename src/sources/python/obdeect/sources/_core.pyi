"""Type stubs for the native sources core (``obdeect.sources._core``).

Keep in sync with ``src/sources/cpp/bindings/core.cpp``.
"""

from typing import Any

def core_version() -> tuple[int, int, int]:
    """Version of the compiled core."""

def stream_contract() -> dict[str, Any]:
    """Frames, column names and limits of the photon stream, as the core sees them."""

def check_run(run: object) -> dict:
    """Check a normalized run; returns its summary of candidates and expected weights."""

def write_run(run: object, path: str) -> dict:
    """Write a normalized run to a photon-stream file ('-' = stdout); returns the summary."""

def expected_count(emission: object) -> float:
    """Expected number of photons of one emission."""

def expected_weight(emission: object) -> float:
    """Expected total weight of one emission."""

def photon_count(emission: object, seed: int, event: int, telescope: int) -> int:
    """Number of photons of one emission for the given counters."""

def emit_chunk(
    emission: object,
    seed: int,
    event: int,
    telescope: int,
    first_index: int,
    rows: int,
) -> dict:
    """Photon columns of one chunk of one emission."""
