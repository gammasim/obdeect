"""Conversions at the boundary: CORSIKA IACT output to a stream, and a stream to sim_telarray."""

from __future__ import annotations

import numbers
import os
import warnings
from collections.abc import Iterable, Mapping

from obdeect.stream import _core

MIRROR_CLASSES = {1: "single mirror (Bypass_Optics=1)", 2: "dual mirror (Bypass_Optics=2)"}


def _integer_argument(value, name: str) -> int:
    """Return an integer argument; bools, floats and strings are rejected, not truncated."""
    if isinstance(value, bool) or not isinstance(value, numbers.Integral):
        raise TypeError(f"{name} must be an integer, not {type(value).__name__}")
    return int(value)


def _real_argument(value, name: str) -> float:
    """Return a real-number argument; bools and strings are rejected."""
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise TypeError(f"{name} must be a real number, not {type(value).__name__}")
    return float(value)


def _bypass_optics_mode(value) -> int | None:
    """Return the Bypass_Optics mode (1, 2 or 3), or None when no mode is given."""
    if value is None:
        return None
    mode = _integer_argument(value, "bypass_optics")
    if mode not in (1, 2, 3):
        raise ValueError(f"bypass_optics must be 1, 2 or 3, not {mode}")
    return mode


def corsika_to_stream(input_path: str | os.PathLike, output_path: str | os.PathLike) -> None:
    """Convert CORSIKA IACT EventIO (file or ``"-"`` for stdin) to a photon stream file."""
    _core.corsika_to_stream(os.fspath(input_path), os.fspath(output_path))


def _camera_entries(camera_map) -> list[tuple[int, int, float]]:
    if camera_map is None:
        return []
    if isinstance(camera_map, (str, os.PathLike)):
        with open(camera_map, encoding="utf-8") as file:
            return list(_core.parse_camera_map(file.read()))
    if not isinstance(camera_map, Mapping):
        raise TypeError(
            "camera_map must be None, a path, or a mapping of telescope id to "
            "(mirror_class, rotation_deg)"
        )
    entries = []
    for telescope_id, value in camera_map.items():
        mirror_class, rotation_deg = value
        entries.append((
            _integer_argument(telescope_id, "camera_map telescope id"),
            _integer_argument(mirror_class, "camera_map mirror class"),
            _real_argument(rotation_deg, "camera_map rotation_deg"),
        ))
    return entries


def stream_to_simtel(
    input_path: str | os.PathLike,
    output_path: str | os.PathLike,
    camera_map: Mapping[int, tuple[int, float]] | str | os.PathLike | None = None,
    allow_pending: Iterable[str] = (),
    scaled_factors: Iterable[str] = (),
    allow_pending_atmosphere: bool = False,
    bypass_optics: int | None = None,
    unity_factors: Iterable[str] = (),
) -> None:
    """Convert a photon stream file to sim_telarray input (EventIO).

    ``camera_map`` lists the telescopes with camera-frame photons, and the dual-mirror
    (class 2) telescopes with telescope-frame photons: a mapping of telescope id (1-based) to
    ``(mirror_class, camera_rotation_deg)``, or the path of a text file with one line
    ``telescope_id mirror_class camera_rotation_deg`` per telescope. Telescopes not listed are
    ground-frame telescopes (Bypass_Optics=0 in sim_telarray). A class 2 entry may also carry
    telescope-frame photons (Bypass_Optics=1, see
    docs/stream/command-line.md, "Camera map and telescope frames").

    The efficiency status is checked per telescope against the frame of its photons
    (docs/stream/format.md): a factor is valid as ``applied`` when sim_telarray does not apply it in
    that frame (e.g. ``atmosphere`` for camera-frame photons), and as ``pending`` when
    sim_telarray applies it (e.g. ``qe``). ``envelope`` is never valid for factors sim_telarray
    applies. With camera- or telescope-frame photons ``atmosphere`` must be ``applied``: a stream
    whose efficiency status lacks it, or has it ``pending``, raises ``RuntimeError``. With
    ground-frame photons ``atmosphere`` is valid in any state. Anything else, and unknown factor
    names, raise ``RuntimeError``; ``allow_pending`` names factors to accept as they are.
    ``allow_pending_atmosphere=True`` accepts an unapplied atmosphere in camera or telescope
    frame, for runs where sim_telarray applies it. ``scaled_factors`` names factors whose
    sim_telarray table holds f/f_env (e.g. a QE table divided by the QE envelope): they must be
    in state ``envelope``. Streams without any efficiency status are not checked.

    ``bypass_optics`` is the sim_telarray Bypass_Optics mode of the receiving run (1, 2 or 3,
    see docs/stream/command-line.md, "Bypass_Optics mode"). It is required with camera- or
    telescope-frame photons, and an error without them. Mode 3 keeps the TELPOS heights of the
    camera-map telescopes; modes 1 and 2 set them to zero. Any value other than None, 1, 2 or 3
    raises: ``TypeError`` for a non-integer (including bool, float and str), ``ValueError`` for
    an integer outside 1 to 3.

    ``unity_factors`` names factors that sim_telarray must not apply because they are applied
    upstream. ``camera_transmission`` (set ``-C camera_transmission=1`` in sim_telarray) must be
    ``applied`` in the efficiency status of every camera-frame telescope. ``camera_filter`` (set
    ``-C camera_filter=none``) is required, and accepted only, when ``camera_window`` is
    ``applied``. Otherwise ``RuntimeError`` is raised.
    """
    for name, value in (
        ("allow_pending", allow_pending),
        ("scaled_factors", scaled_factors),
        ("unity_factors", unity_factors),
    ):
        if isinstance(value, str):
            raise TypeError(f"{name} must be a sequence of factor names, not a string")
    pending = [str(name) for name in allow_pending]
    if allow_pending_atmosphere and "atmosphere" not in pending:
        pending.append("atmosphere")
    _core.stream_to_simtel(
        os.fspath(input_path),
        os.fspath(output_path),
        _camera_entries(camera_map),
        pending,
        [str(name) for name in scaled_factors],
        [str(name) for name in unity_factors],
        _bypass_optics_mode(bypass_optics),
    )


def stream_to_grisu(
    input_path: str | os.PathLike,
    output_path: str | os.PathLike,
    telescope_config: str | os.PathLike | None = None,
    qe: float | None = None,
    expand_bunches: bool = False,
    event_details: bool = False,
    primary_id: int | None = None,
    energy_gev: float | None = None,
    telescope_zenith_deg: float | None = None,
    telescope_azimuth_deg: float | None = None,
    first_interaction_m: float | None = None,
) -> None:
    """Convert a ground-frame photon stream file to GrISU/GrOptics photon text input.

    ``telescope_config`` is a file with ``* TLLOC id x y z offset px py`` lines (x east, y
    north, metres, the GrOptics ground frame): stream telescopes map to the GrISU id of the
    line within 0.5 m of their position; unmatched telescopes are skipped with a warning.
    Without it the GrISU id is the stream telescope id. ``qe`` is written as the global QE
    factor (``R`` line) and not applied; without it the run key ``photon_fraction`` of
    ``to-photons`` is used, or 1.
    Photon bunches with weight above 1 raise ``RuntimeError`` unless
    ``expand_bunches`` writes ``round(w)`` copies. The wavelength must be assigned and the
    efficiency status factor ``atmosphere`` must be ``applied``; otherwise ``RuntimeError``
    is raised.
    ``event_details`` adds a ``C`` line after each ``S`` line.
    A stream without a shower (a light source) lacks the event keys ``primary_id``,
    ``energy_gev``, ``zenith_rad``, ``azimuth_rad`` and ``first_interaction_m``: the keyword
    arguments ``primary_id``, ``energy_gev``, ``telescope_zenith_deg``, ``telescope_azimuth_deg``
    and ``first_interaction_m`` supply them. The telescope zenith and azimuth are those of the
    sources presets (astronomical azimuth, clockwise from north, of the direction the telescope
    points to); the shower comes from there, so its CORSIKA azimuth is 180 deg minus the telescope
    azimuth. A key in the stream wins over the argument. A primary id is also written as the
    ``PTYPE:`` header line that GrOptics reads.
    """
    text = _core.stream_to_grisu(
        os.fspath(input_path),
        os.fspath(output_path),
        "" if telescope_config is None else os.fspath(telescope_config),
        None if qe is None else float(qe),
        bool(expand_bunches),
        bool(event_details),
        None if primary_id is None else int(primary_id),
        None if energy_gev is None else float(energy_gev),
        None if telescope_zenith_deg is None else float(telescope_zenith_deg),
        None if telescope_azimuth_deg is None else float(telescope_azimuth_deg),
        None if first_interaction_m is None else float(first_interaction_m),
    )
    if text:
        warnings.warn(text.strip(), stacklevel=2)


def stream_to_photons(
    input_path: str | os.PathLike,
    output_path: str | os.PathLike,
    keep: float = 1.0,
    fov_radius_deg: float | None = None,
    telescope_zenith_deg: float | None = None,
    telescope_azimuth_deg: float | None = None,
    seed: int = 1,
    max_photons: float = 1e8,
) -> int:
    """Weighted photon stream to unit-weight photons; returns the number of photons written.

    A row of weight ``w`` becomes a Poisson number of rows of weight 1 with mean ``w * keep``
    (the Gaussian approximation for a mean of 20 or more). With ``fov_radius_deg``, only
    photons within that angle of the telescope pointing are kept; zenith and azimuth are those
    of the sources presets (astronomical azimuth, clockwise from north, of the direction the
    telescope points to). The run record gets
    ``photon_fraction = keep``, which ``stream_to_grisu`` writes as the ``R`` line unless ``qe``
    is given. More than ``max_photons`` photons raise ``RuntimeError``.
    """
    return int(
        _core.stream_to_unit_photons(
            os.fspath(input_path),
            os.fspath(output_path),
            float(keep),
            None if fov_radius_deg is None else float(fov_radius_deg),
            None if telescope_zenith_deg is None else float(telescope_zenith_deg),
            None if telescope_azimuth_deg is None else float(telescope_azimuth_deg),
            int(seed),
            float(max_photons),
        )
    )
