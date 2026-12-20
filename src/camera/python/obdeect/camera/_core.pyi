"""Type stubs for the native camera core (``obdeect.camera._core``).

Keep in sync with ``src/camera/cpp/bindings/core.cpp``.
"""

def core_version() -> tuple[int, int, int]:
    """Version of the compiled core."""

def check_model(text: str) -> None: ...
def validate_model(arg: object, /) -> int:
    """Validate a camera model; returns the number of pixels."""

def nsb_autoscale(model: object, zenith: float) -> float:
    """Auto-scale factor of the night-sky background at a zenith angle."""

def spe_mean(curve: object) -> float:
    """Mean of a single-photoelectron curve."""

def decide_array(config: object, summaries: object) -> dict:
    """Array-level trigger decision."""

def read_eventio(path: str, skip_unsupported: bool = False) -> dict:
    """Read a telescope event from an EventIO file."""

class CompiledCamera:
    """Immutable compiled camera model, shared by all telescope tasks."""

    name: str
    n_samples: int
    nsb_scale: float
    realized: bool
    run: int | None
    telescope: int | None
    #: Number of pixels of the camera.
    pixels: int
    #: Number of electronics gain channels.
    gains: int
    #: Number of trigger groups.
    trigger_groups: int

    def __init__(
        self,
        model: dict,
        seed: int | None = None,
        run: int | None = None,
        telescope: int | None = None,
        nominal: bool = False,
        nsb_scale: float = 1.0,
        envelopes: dict | None = None,
    ) -> None:
        """Compile a checked camera model dictionary."""

class EventioWriter:
    """EventIO file writer (hessio layout, see eventio.md)."""

    def __init__(self, path: str) -> None: ...
    def write_run(
        self, run: int, time: int, target: str, observer: str, config: object
    ) -> None: ...
    def write_history(
        self, global_values: dict[str, str], telescope_values: dict[int, dict[str, str]]
    ) -> None: ...
    def write_telescope(
        self, model: dict, telescope: int, focal_length: float | None = None
    ) -> None: ...
    def write_mc_run_header(
        self, n_showers: int, e_min_tev: float, e_max_tev: float, n_use: int = 1
    ) -> None: ...
    def write_blob(self, eventio_type: int, eventio_id: int, data: bytes) -> None: ...
    def write_event(
        self,
        event_id: int,
        config: object,
        summaries: object,
        readouts: object,
        mc: object = None,
        shower_block: bool = True,
    ) -> None: ...
    def close(self) -> None: ...

def simulate_telescope(
    camera: CompiledCamera,
    photons: dict,
    seed: int,
    event: int,
    telescope: int,
    reuse: int = 0,
    first_index: int = 0,
    include_nsb: bool = False,
    readout: bool = True,
    forced_readout_time: float | None = None,
    calibration: bool = False,
    chunk_rows: int = 65536,
    allow_weighted: bool = False,
    photons_fiducial: float | None = None,
) -> dict:
    """Simulate one telescope event: detection, electronics and readout."""
