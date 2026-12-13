"""Simulation of one telescope camera and of the array decision (native core ``_core``).

A camera model (``docs/camera/model.md``) is compiled once with :func:`compile_camera` and used
for any number of telescope events. Photons are camera-frame (C) columns of the photon stream:
``x y cx cy cz t w wavelength`` are required; ``cz`` > 0 (towards the camera), since a stream
without ``cz`` means downward photons. Lengths in m, times in ns, wavelengths in nm.

Every random draw is keyed on (seed, event, telescope, reuse, photon identity), so the result of
one telescope event does not depend on how its photons are chunked.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from obdeect.camera import _core
from obdeect.camera import model as camera_model

REQUIRED_PHOTON_COLUMNS = ("x", "y", "cx", "cy", "cz", "t", "w", "wavelength")
# Optional: hit height on a curved focal surface (0 on the camera plane when absent).
PHOTON_COLUMNS = (*REQUIRED_PHOTON_COLUMNS, "z")
MAX_CHUNK_ROWS = 65536
MAX_REUSE = 4095


@dataclass(frozen=True)
class TelescopeResult:
    """Result of one telescope event (:func:`simulate_telescope`).

    ``time``, ``group_time`` and ``readout_start`` are in the event's ADC frame: ns from its time
    origin ``time_origin`` (photon frame). ``time``
    and ``group_time`` are the local trigger times (delay included); they are NaN when the
    telescope did not trigger. ``readout_start`` (ns) and ``samples`` are None unless the telescope
    was read out, which needs a trigger or a forced readout time (ADC frame). ``samples`` is a
    uint16 array of shape (gains, pixels, samples), high gain first.

    ``time_origin`` (ns, photon frame) is the event's t0: the median primary photoelectron arrival
    minus fadc_delay (0 without photoelectrons; minus fadc_delay for calibration events). The
    photon-frame time of an ADC time t is t + time_origin. ``grid_origin`` (ns, ADC frame) is the
    FADC grid origin, trace_start. Sample k of the grid lies at grid_origin + k / sampling_rate.

    ``skipped`` is True for a telescope event below the skip cut (``run.min_photons`` or
    ``run.min_photoelectrons``): it has no electronics, NSB, trigger or readout. Its counts
    hold the photons (``rows``, ``weight_in``) and, when the photoelectrons were detected before the
    cut, ``photoelectrons_primary``. Calibration events are never skipped. ``photons_fiducial`` is
    the count given to the call (NaN if none), see :func:`simulate_telescope`.

    ``pixel_photoelectrons`` and ``pixel_nsb_photoelectrons`` (uint32, pixels) count the primary
    and NSB photoelectrons per pixel; their sums equal ``photoelectrons_primary`` and
    ``photoelectrons_nsb``. ``pixel_first_time`` (float64, pixels, ns, photon frame) is the
    earliest primary photoelectron arrival after jitter, NaN for a pixel without one.
    """

    event: int
    telescope: int
    reuse: int
    triggered: bool
    time: float
    first_group: int
    group_fired: np.ndarray
    group_time: np.ndarray
    rows: int
    weight_in: float
    weight_gap: float
    weight_masked: float
    weight_back: float
    weight_qe: float
    photoelectrons_primary: int
    photoelectrons_nsb: int
    readout_start: float | None
    samples: np.ndarray | None
    pixel_photoelectrons: np.ndarray
    pixel_nsb_photoelectrons: np.ndarray
    pixel_first_time: np.ndarray
    nsb_scale: float
    grid_origin: float
    time_origin: float
    skipped: bool = False
    photons_fiducial: float = math.nan
    # Majority trigger: per pixel (uint8), 1 if its discriminator fired; empty for the other kinds.
    pixel_fired: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.uint8))
    # Photo-electron list (store_photoelectrons): None, or {"pixel": uint32, "time": float32 (ns,
    # absolute arrival time at the photosensor in the photon frame, not relative to time_origin)}
    # of the primary photo-electrons sorted by pixel then time.
    photoelectrons: dict | None = None


def spe_mean(amplitude, response):
    """Return the mean amplitude sampled from an SPE response curve.

    Parameters
    ----------
    amplitude, response : array-like
        Amplitude nodes and their response values.

    Returns
    -------
    float
        Mean sampled amplitude.
    """
    return _core.spe_mean({
        "x": np.asarray(amplitude, dtype=float).tolist(),
        "y": np.asarray(response, dtype=float).tolist(),
    })


def _realization_keys(seed, run, telescope, nominal: bool) -> dict[str, Any]:
    """Checked keyword arguments of the native constructor (all None when not realized)."""
    return {
        "seed": None if seed is None else _integer(seed, "seed", 0, 2**64 - 1),
        "run": None if run is None else _integer(run, "run", 0, 2**32 - 1),
        "telescope": None if telescope is None else _integer(telescope, "telescope", 0, 2**32 - 1),
        "nominal": bool(nominal),
    }


def _nsb_scale(checked: Mapping[str, Any], nsb_scale, zenith) -> float:
    """NSB scale of a telescope: an explicit ``nsb_scale``, the zenith auto-scale of the model for
    ``zenith`` (rad), or 1. Giving both is an error; so is an active auto-scale without a zenith."""
    if nsb_scale is not None and zenith is not None:
        raise ValueError("give nsb_scale or zenith, not both")
    if zenith is not None:
        return _core.nsb_autoscale(checked, float(zenith))
    if nsb_scale is not None:
        value = float(nsb_scale)
        if not math.isfinite(value) or value < 0.0:
            raise ValueError(f"nsb_scale must be a finite number >= 0, not {nsb_scale}")
        return value
    airmass = checked["conditions"]["night_sky"]["airmass_scaling"]
    if airmass is not None and airmass["airglow_fraction"] != 0.0:
        raise ValueError(
            "the model has an NSB zenith auto-scale (conditions.night_sky.airmass_scaling): "
            "give the telescope zenith (zenith, rad) or nsb_scale"
        )
    return 1.0


def compile_camera(
    model: Mapping[str, Any],
    *,
    seed: int | None = None,
    run: int | None = None,
    telescope: int | None = None,
    nominal: bool = False,
    nsb_scale: float | None = None,
    zenith: float | None = None,
    envelopes: Mapping[str, tuple[Sequence[float], Sequence[float]]] | None = None,
) -> _core.CompiledCamera:
    """Check a camera model dictionary and compile it for simulation.

    ``envelopes`` are the efficiency bounds of the camera factors that the stream carries in state
    ``envelope``: {factor: (wavelength_nm, bound)} with factor ``qe`` (the quantum efficiency
    table) or ``camera_filter`` (the filter table; the model must have one). The camera then
    applies each factor divided by its bound (the probability of a photon is factor / bound; a
    result above 1 is an error when the photon is detected). Wavelengths outside a bound are an
    error.

    With ``seed``, ``run`` and ``telescope`` (all three, or none) the model is realized with
    ``realize_run``: the run-level channel variations (QE, gain, pedestal, threshold, ...) and the
    pixel current limit are drawn for that run and telescope. Without them, only a model without
    active run-level variations or pixel current limit is compiled as it is; any other model raises
    ValueError, so that the nominal model is never used by mistake. ``nominal=True`` compiles the
    nominal model explicitly (debugging); it cannot be combined with the realization keys.

    The NSB scale (dimensionless) multiplies the nominal NSB rate of every pixel before the
    realization. It is ``nsb_scale`` (>= 0), or, for a telescope at zenith angle ``zenith`` (rad,
    0 to pi/2), the model's zenith auto-scale (conditions.night_sky.airmass_scaling; 1 when the
    model has none). Give one of them, or neither when the model has no auto-scale.

    The compiled camera reports ``realized``, ``run``, ``telescope`` and ``nsb_scale`` (the applied
    scale).

    Raises ValueError (``camera_model.ModelError`` for schema errors) for an invalid model.
    """
    checked = camera_model.check(dict(model))
    bounds = None
    if envelopes:
        bounds = {
            str(name): ([float(v) for v in nodes], [float(v) for v in values])
            for name, (nodes, values) in envelopes.items()
        }
    return _core.CompiledCamera(
        checked,
        **_realization_keys(seed, run, telescope, nominal),
        nsb_scale=_nsb_scale(checked, nsb_scale, zenith),
        envelopes=bounds,
    )


def load_camera(
    path,
    *,
    seed: int | None = None,
    run: int | None = None,
    telescope: int | None = None,
    nominal: bool = False,
    nsb_scale: float | None = None,
    zenith: float | None = None,
) -> _core.CompiledCamera:
    """Read a camera model file (JSON) and compile it for simulation; see :func:`compile_camera`."""
    return compile_camera(
        camera_model.load(path),
        seed=seed,
        run=run,
        telescope=telescope,
        nominal=nominal,
        nsb_scale=nsb_scale,
        zenith=zenith,
    )


def _integer(value: Any, name: str, low: int, high: int) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise TypeError(f"{name} must be an integer, not {value!r}")
    if not low <= int(value) <= high:
        raise ValueError(f"{name} must be from {low} to {high}, not {value}")
    return int(value)


def _photon_arrays(photons: Mapping[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Check the photon columns and return them as contiguous float32 arrays."""
    if not isinstance(photons, Mapping):
        raise TypeError("photons must be a mapping of column names to arrays")
    unknown = sorted(set(photons) - set(PHOTON_COLUMNS))
    if unknown:
        raise ValueError(f"unknown photon columns {unknown}; expected {list(PHOTON_COLUMNS)}")
    missing = [name for name in REQUIRED_PHOTON_COLUMNS if name not in photons]
    if missing:
        raise ValueError(f"photon columns lack {missing}")
    arrays: dict[str, np.ndarray] = {}
    rows = None
    for name, values in photons.items():
        array = np.asarray(values)
        if array.dtype != np.float32:
            raise TypeError(f"photon column '{name}' must be float32, not {array.dtype}")
        if array.ndim != 1:
            raise ValueError(f"photon column '{name}' must be 1-D, not shape {array.shape}")
        if rows is None:
            rows = array.shape[0]
        elif array.shape[0] != rows:
            raise ValueError(f"photon column '{name}' has {array.shape[0]} rows, expected {rows}")
        arrays[name] = np.ascontiguousarray(array)
    return arrays


def simulate_telescope(
    camera: _core.CompiledCamera,
    photons: Mapping[str, np.ndarray],
    *,
    seed: int,
    event: int,
    telescope: int,
    reuse: int = 0,
    first_index: int = 0,
    include_nsb: bool = False,
    readout: bool = True,
    forced_readout_time: float | None = None,
    calibration: bool = False,
    chunk_rows: int = MAX_CHUNK_ROWS,
    allow_weighted: bool = False,
    photons_fiducial: float | None = None,
) -> TelescopeResult:
    """Simulate one telescope event from its camera-frame photons.

    Parameters
    ----------
    camera
        Compiled camera from :func:`compile_camera` or :func:`load_camera`.
    photons
        Columns ``x y cx cy cz t w wavelength`` as 1-D float32 arrays of
        equal length, in the camera frame (C). ``first_index`` is the photon identity of row 0.
    seed, event, telescope, reuse
        Random seed (0 to 2**64 - 1) and event, telescope and array-reuse keys (reuse 0 to 4095).
    first_index
        Photon identity of the first row (rows get first_index, first_index + 1, ...). Photons
        from one stream telescope block must be passed with the first_index of their block.
    include_nsb
        Add night-sky background from the model's ``nsb_rate`` per pixel.
    readout
        Read out the telescope when it triggers (or when ``forced_readout_time`` is given).
    forced_readout_time
        Readout window time (ns, ADC frame of the event) for a telescope that did not trigger;
        None for none. A triggered telescope is read out at its trigger time.
    calibration
        Read out at ``forced_readout_time`` even when the telescope triggered, as for the
        calibration (pedestal) events, which have no trigger. Needs
        ``forced_readout_time``.
    chunk_rows
        Rows per internal chunk (1 to 65536). The result does not depend on it; it is exposed to
        test that invariance.
    allow_weighted
        Accept fractional (efficiency-corrected) photon weights. Their photoelectron
        fluctuations are larger than those of unthinned light, so they are rejected by default.
    photons_fiducial
        Photons of the telescope at the fiducial sphere (sum of the CORSIKA bunch sizes, before
        mirrors and QE; the stream's telescope_end ``photons_fiducial``), finite and >= 0. The skip
        cut compares it with ``trigger.min_photons`` when given; None (default) compares the
        photons entering the camera instead. ``TelescopeResult.photons_fiducial`` echoes it (NaN
        when None).

    Returns
    -------
    TelescopeResult
    """
    arrays = _photon_arrays(photons)
    if photons_fiducial is not None:
        photons_fiducial = float(photons_fiducial)
        if not (math.isfinite(photons_fiducial) and photons_fiducial >= 0.0):
            raise ValueError("photons_fiducial must be finite and >= 0")
    if forced_readout_time is not None:
        forced_readout_time = float(forced_readout_time)
        if not math.isfinite(forced_readout_time):
            raise ValueError("forced_readout_time must be finite")
    raw = _core.simulate_telescope(
        camera,
        arrays,
        seed=_integer(seed, "seed", 0, 2**64 - 1),
        event=_integer(event, "event", 0, 2**32 - 1),
        telescope=_integer(telescope, "telescope", 0, 2**32 - 1),
        reuse=_integer(reuse, "reuse", 0, MAX_REUSE),
        first_index=_integer(first_index, "first_index", 0, 2**64 - 1),
        include_nsb=bool(include_nsb),
        readout=bool(readout),
        forced_readout_time=forced_readout_time,
        calibration=bool(calibration),
        chunk_rows=_integer(chunk_rows, "chunk_rows", 1, MAX_CHUNK_ROWS),
        allow_weighted=bool(allow_weighted),
        photons_fiducial=photons_fiducial,
    )
    trigger = raw["trigger"]
    counts = raw["counts"]
    return TelescopeResult(
        event=int(event),
        telescope=int(telescope),
        reuse=int(reuse),
        triggered=bool(trigger["triggered"]),
        time=float(trigger["time"]),
        first_group=int(trigger["first_group"]),
        group_fired=trigger["group_fired"].astype(bool),
        group_time=trigger["group_time"],
        rows=int(counts["rows"]),
        weight_in=float(counts["weight_in"]),
        weight_gap=float(counts["weight_gap"]),
        weight_masked=float(counts["weight_masked"]),
        weight_back=float(counts["weight_back"]),
        weight_qe=float(counts["weight_qe"]),
        photoelectrons_primary=int(counts["photoelectrons_primary"]),
        photoelectrons_nsb=int(counts["photoelectrons_nsb"]),
        readout_start=raw["readout_start"],
        samples=raw["samples"],
        pixel_photoelectrons=raw["pixel_photoelectrons"],
        pixel_nsb_photoelectrons=raw["pixel_nsb_photoelectrons"],
        pixel_first_time=raw["pixel_first_time"],
        nsb_scale=float(camera.nsb_scale),
        grid_origin=float(raw["grid_origin"]),
        time_origin=float(raw["time_origin"]),
        skipped=bool(raw["skipped"]),
        pixel_fired=trigger["pixel_fired"],
        photoelectrons=raw["photoelectrons"],
        photons_fiducial=float(raw["photons_fiducial"]),
    )


def decide_array(config: Mapping[str, Any], summaries: Sequence[Mapping[str, Any]]) -> dict:
    """Array trigger decision from the per-telescope summaries.

    ``config`` has ``telescopes`` (list of ``{telescope, x, y, z}``, m in the ground frame),
    ``groups`` (list of ``{telescopes, multiplicity, window, hard_stereo, min_separation}``;
    ``hard_stereo`` defaults to False, ``min_separation`` (m) to 0, which is
    no separation requirement; it applies to non-hard groups with multiplicity > 1),
    ``pointing_azimuth`` and ``pointing_zenith`` (rad) and optionally ``wavefront_speed`` (m/ns,
    default c).

    ``summaries`` is a list of ``{telescope, triggered, time_origin, trigger_time, delay}``
    with optional ``status`` ("completed" (default), "skipped" or "failed"), ``trigger_bits``
    (default 0) and ``mono`` (default False). The times and delay of a triggered telescope are
    required; they may be omitted for a telescope that did not trigger.

    Returns a dict with ``accepted`` (bool), and per expected telescope in config order:
    ``telescopes`` (ids), ``readout`` and ``in_coincidence`` (bool), ``central_time`` (ns, relative
    to the earliest triggered telescope of the event, NaN if not triggered); ``missing`` lists the
    expected ids without a usable summary.
    """
    if not isinstance(config, Mapping):
        raise TypeError("config must be a mapping")
    if isinstance(summaries, (str, bytes)) or not isinstance(summaries, Sequence):
        raise TypeError("summaries must be a list of mappings")
    for summary in summaries:
        if not isinstance(summary, Mapping):
            raise TypeError("each summary must be a mapping")
    return _core.decide_array(dict(config), [dict(summary) for summary in summaries])
