"""Cherenkov light of a muon-like track on a telescope sphere, sky frame.

- Track from the start height down to the impact point (x, y, 0). The light comes from the
  direction of ``--zenith`` and ``--azimuth`` (astronomical, sky frame; see docs/sources/presets.md,
  "Directions"), so the track runs along their reverse, ``-(sin z cos a, -sin z sin a, cos z)``.
- Cherenkov light with the Frank-Tamm yield of ``_cherenkov``. A constant index gives one line
  for the whole track. An index table or exponential is sampled in lines of 10 m steps
  (``PROFILE_STEP_M``), each with the index at its step midpoint; the step is numerical.
- The refractive index is given as n - 1 only. Wavelengths are required, there is no default.
- Emission times: light reaches the impact point at t = 0.
- Mass, charge and beta: the mass defaults from the primary (``mass_charge``); beta defaults
  to 1. ``--primary`` defaults to muon (mu-).
- Core scattering (``--core-scatter-radius``, ``--core-scatter-count``): ``count`` core positions
  are drawn uniformly in a disc of the given radius around the impact point
  (``_common.choice_rng(--seed)``); each position is one event entry with ``--events`` repeats.
- Multiple scattering and atmosphere tables are not modelled, and the bunch size has no effect.
- The telescope is a sphere; ``target: auto`` samples the photons that reach it.

Run description: one telescope, one event entry per core position with ``repeat = --events``.
The event metadata holds the primary id, the core position (a list with one entry), the
direction (``zenith_rad``, ``azimuth_rad``), the start height above sea level
(``first_interaction_m``) and, when known (``--energy``, ``--momentum`` or ``--beta`` < 1), the
total energy ``energy_gev``: the keys of the camera EventIO Monte Carlo truth.
"""

from __future__ import annotations

import argparse
import math

import numpy as np
from obdeect.sources.presets import _cherenkov, _common
from obdeect.sources.presets._beam import travel_from_source

NAME = "muon"
HELP = "Cherenkov light of a muon-like track on a telescope sphere (sky frame)"

#: Step length of index profiles [m] (numerical: the lines are sampled in these steps).
PROFILE_STEP_M = 10.0

#: Primary names for ``--primary``.
PRIMARY_NAMES = {
    "gamma": 1,
    "positron": 2,
    "electron": 3,
    "muon": 6,
    "mu-": 6,
    "mu+": 5,
    "proton": 14,
}

#: CORSIKA particle id -> (charge, mass [GeV]). Masses are cited to the PDG review (S. Navas et
#: al., Phys. Rev. D 110, 030001 (2024)); the values are rounded and were not re-checked row by row.
#: Placeholders, not PDG values: 1e-11 GeV for the neutrino ids (66-69, 133, 134).
_PARTICLES = {
    3: (-1, 0.000511),
    2: (1, 0.000511),
    6: (-1, 0.105658),
    5: (1, 0.105658),
    8: (1, 0.13957),
    11: (1, 0.493677),
    14: (1, 0.938272),
    13: (0, 0.939565),
    25: (0, 0.939565),
    9: (-1, 0.13957),
    12: (-1, 0.493677),
    10: (0, 0.497648),
    16: (0, 0.497648),
    15: (-1, 0.938272),
    66: (0, 1e-11),  # Placeholder neutrino mass (see above).
    67: (0, 1e-11),
    68: (0, 1e-11),
    69: (0, 1e-11),
    133: (0, 1e-11),
    134: (0, 1e-11),
    130: (1, 1.777),
    131: (-1, 1.777),
    7: (0, 0.134),
    17: (0, 0.54751),
    50: (0, 0.78265),
    51: (0, 0.7755),
    52: (1, 0.7755),
    53: (-1, 0.7755),
}


def primary_id(text: str) -> int:
    """CORSIKA id from a number, or from a primary name (see PRIMARY_NAMES)."""
    if text[:1].isdigit():
        try:
            return int(text)
        except ValueError:
            raise ValueError(f"invalid primary id '{text}'") from None
    if text not in PRIMARY_NAMES:
        raise ValueError(f"unknown primary name: {text}")
    return PRIMARY_NAMES[text]


def mass_charge(pid: int) -> tuple[float, float]:
    """Mass [GeV] and charge of a CORSIKA particle id; placeholders are listed in _PARTICLES."""
    if pid in _PARTICLES:
        charge, mass = _PARTICLES[pid]
        return mass, float(charge)
    if pid <= 1:
        return 0.0, 0.0  # Unknown or photon-like id: massless, uncharged.
    if 1 < pid < 100 or 110 < pid < 199:
        return 1.2, 0.0  # Placeholder mass 1.2 GeV for unlisted hadrons (not a PDG value).
    if pid == 402:
        return 0.931845 * 4.0, 2.0
    return (0.931494 - 0.000511) * (pid // 100), float(pid % 100)


def core_positions(
    x: float, y: float, radius_m: float, count: int, seed: int
) -> list[tuple[float, float]]:
    """Core positions: ``count`` uniform in a disc of ``radius_m`` around (x, y).

    With radius 0 only one position (x, y) is allowed.
    """
    if radius_m < 0.0 or not math.isfinite(radius_m):
        raise ValueError("core scatter radius must be finite and >= 0 m")
    if count < 1:
        raise ValueError("core scatter count must be >= 1")
    if radius_m == 0.0:
        if count != 1:
            raise ValueError("--core-scatter-count > 1 needs --core-scatter-radius > 0")
        return [(x, y)]
    rng = _common.choice_rng(seed)
    u = rng.random((count, 2))
    r = radius_m * np.sqrt(u[:, 0])
    phi = 2.0 * math.pi * u[:, 1]
    return [(x + float(ri * np.cos(p)), y + float(ri * np.sin(p))) for ri, p in zip(r, phi)]


def add_arguments(parser: argparse.ArgumentParser) -> None:
    _cherenkov.add_shared_arguments(parser)

    track = parser.add_argument_group("track")
    track.add_argument("--primary", default="muon", metavar="ID|NAME")
    track.add_argument("--mass", type=float, metavar="GEV", help="default: from the primary")
    track.add_argument("--charge", type=float, metavar="Q", help="default: from the primary")
    speed = track.add_mutually_exclusive_group()
    speed.add_argument("--momentum", type=float, metavar="GEV")
    speed.add_argument("--beta", type=float, metavar="B", help="default 1")
    speed.add_argument(
        "--energy", type=float, metavar="GEV", help="total energy; gives beta from the mass"
    )
    track.add_argument("--impact-x", type=float, default=0.0, metavar="M")
    track.add_argument("--impact-y", type=float, default=0.0, metavar="M")
    track.add_argument("--start-height", type=float, required=True, metavar="M")
    track.add_argument(
        "--zenith",
        type=float,
        default=0.0,
        metavar="DEG",
        help="zenith of the direction the light comes from (the track runs the other way)",
    )
    track.add_argument(
        "--azimuth",
        type=float,
        default=0.0,
        metavar="DEG",
        help="astronomical azimuth of the light source (clockwise from north)",
    )

    core = parser.add_argument_group("core scattering")
    core.add_argument("--core-scatter-radius", type=float, default=0.0, metavar="M")
    core.add_argument("--core-scatter-count", type=int, default=1, metavar="N")


def _check(args: argparse.Namespace) -> None:
    values = {
        "observation level": args.observation_level,
        "telescope radius": args.telescope_radius,
        "impact x": args.impact_x,
        "impact y": args.impact_y,
        "start height": args.start_height,
        "azimuth": args.azimuth,
    }
    for name, value in values.items():
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite, got {value}")
    if args.telescope_radius <= 0.0:
        raise ValueError("telescope radius must be > 0 m")
    if args.start_height <= 0.0:
        raise ValueError("start height must be > 0 m")
    if not (0.0 <= args.zenith < 90.0):
        raise ValueError(f"zenith must be in [0, 90) deg, got {args.zenith}")
    if args.events < 1:
        raise ValueError("events must be >= 1")
    if not (200.0 <= args.wavelength_min <= args.wavelength_max <= 2000.0):
        raise ValueError("wavelengths must satisfy 200 <= min <= max <= 2000 nm")
    if args.momentum is not None and not (args.momentum > 0.0 and math.isfinite(args.momentum)):
        raise ValueError("momentum must be > 0 GeV")
    if args.charge is not None and (args.charge == 0.0 or not math.isfinite(args.charge)):
        raise ValueError("charge must be finite and non-zero")
    if args.mass is not None and not (0.0005 <= args.mass <= 100.0):
        raise ValueError("mass must lie in [0.0005, 100] GeV")
    if args.beta is not None and not (0.0 < args.beta <= 1.0):
        raise ValueError("beta must lie in (0, 1]")
    if args.energy is not None and not (args.energy > 0.0 and math.isfinite(args.energy)):
        raise ValueError("energy must be > 0 GeV")


def _shifted(line: dict, x: float, y: float) -> dict:
    """A Cherenkov line of the track at the origin, moved to the impact point (x, y, 0)."""
    start = line["start_m"]
    return {**line, "start_m": [start[0] + x, start[1] + y, start[2]]}


def build(args: argparse.Namespace) -> dict:
    """Run description of the muon track (see the module docstring)."""
    _check(args)
    pid = primary_id(args.primary)
    mass, charge = mass_charge(pid)
    if args.mass is not None:
        mass = args.mass
    if args.charge is not None:
        charge = args.charge
    # The total energy [GeV] is known from --energy or --momentum, or from --beta < 1 and the
    # mass; with beta = 1 (the default) it is not, and the event has no energy_gev.
    energy_gev: float | None = None
    if args.energy is not None:
        if not args.energy > mass:
            raise ValueError(f"energy must exceed the mass ({mass:g} GeV)")
        beta = math.sqrt(1.0 - (mass / args.energy) ** 2)
        energy_gev = args.energy
    elif args.momentum is not None:
        beta = args.momentum / math.sqrt(args.momentum**2 + mass**2)
        energy_gev = math.sqrt(args.momentum**2 + mass**2)
    else:
        beta = 1.0 if args.beta is None else args.beta
        if beta < 1.0 and mass > 0.0:
            energy_gev = mass / math.sqrt(1.0 - beta * beta)

    index = _cherenkov.index_from_args(args)
    step = None if args.n_minus_one is not None else PROFILE_STEP_M
    direction = list(travel_from_source(args.zenith, args.azimuth))
    length_m = args.start_height / math.cos(math.radians(args.zenith))

    # The track is a translation of the one at the origin: the lines are computed once, the
    # impact point of each core position shifts their start points.
    base = _cherenkov.cherenkov_lines(
        end_m=[0.0, 0.0, 0.0],
        direction=direction,
        length_m=length_m,
        step_m=step,
        index=index,
        beta=beta,
        wavelength_min_nm=args.wavelength_min,
        wavelength_max_nm=args.wavelength_max,
        charge=charge,
    )
    if not base:
        raise ValueError(
            "no Cherenkov light along the track: cos(theta_c) = 1/(n beta) > 1 everywhere"
        )
    events = []
    cores = core_positions(
        args.impact_x,
        args.impact_y,
        args.core_scatter_radius,
        args.core_scatter_count,
        args.seed,
    )
    for core_x, core_y in cores:
        emissions = [_shifted(line, core_x, core_y) for line in base]
        metadata: dict = {
            # One entry per array reuse, as the stream event record (docs/stream/format.md).
            "core_x_m": [core_x],
            "core_y_m": [core_y],
            # The track starts at --start-height above the observation level.
            **_common.sky_truth_metadata(
                args.zenith, direction, args.observation_level + args.start_height
            ),
        }
        if energy_gev is not None:
            # The primary is MC truth only with its energy (the camera needs both or neither).
            metadata["primary_id"] = pid
            metadata["energy_gev"] = float(energy_gev)
        events.append({
            "repeat": args.events,
            "metadata": metadata,
            "emissions": emissions,
        })

    return {
        "run": _common.run_section(args, frame="sky", preset=NAME),
        "telescopes": _common.single_telescope(args.telescope_radius, args.telescope_position),
        "events": events,
    }
