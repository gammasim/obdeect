"""Flasher: a light source in front of the camera (dish) or of a dual-mirror telescope.

Dish, ``--frame camera`` (default): one flasher at ``--position`` in the camera frame (z < 0: on
the optical side of the camera plane z = 0), aimed at the telescope and emitting towards the
camera (cz > 0), into the camera plane (``to_plane_z0``). Dish, ``--frame telescope``: the
flasher at ``--position`` in the telescope frame, emitting towards the camera disc at
``--camera-z`` (radius ``--camera-radius``); the photons stay at their emission point and the run
key ``source_inside_telescope = 1`` makes ``obdeect ray-tracing trace-stream`` trace them from
there (obscurers, camera window, camera). Secondary: four flashers in the telescope frame; flasher
``i``
sits at ``(+-offset, +-offset, mirror_camera_distance + depth)`` and points at altitude
``-90 deg + inclination``, towards its azimuth (as sim_telarray ff-gct.cc:227; a positive depth
is towards +z). Camera-frame convention: docs/stream/format.md.
"""

import argparse
import math

from obdeect.sources.presets import _common

NAME = "flasher"
HELP = "camera flasher: dish in front of the camera, or four flashers of a dual-mirror telescope"

# Camera-frame direction towards the camera plane (cz > 0), see docs/stream/format.md.
_TOWARDS_CAMERA = [0.0, 0.0, 1.0]
_SECONDARY_ONLY = (
    "flasher_offset",
    "flasher_depth",
    "flasher_inclination",
    "mirror_camera_distance",
    "fiducial_radius",
    "delays",
    "fire",
)
_DISH_ONLY = ("position", "camera_radius", "emission_altitude", "frame", "camera_z")
#: Run key of a source whose photons start inside the telescope and are ray traced from their own
#: position (read by obdeect ray-tracing trace-stream).
INSIDE_KEY = "source_inside_telescope"


def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Options of the flasher preset."""
    parser.add_argument("--type", choices=["dish", "secondary"], default="dish")
    _common.add_run_arguments(parser)
    _common.add_profile_arguments(parser, angular="isotropic")
    parser.add_argument(
        "--photons",
        type=float,
        nargs="+",
        required=True,
        metavar="N",
        help="photons into 4 pi per flasher; one event per value",
    )
    parser.add_argument(
        "--bunch-size", type=float, default=1.0, metavar="N", help="photons per bunch (>= 1)"
    )
    dish = parser.add_argument_group("dish (--type dish)")
    dish.add_argument(
        "--frame",
        choices=["camera", "telescope"],
        help="camera (default): photons in the camera frame, moved to the camera plane; "
        "telescope: photons in the telescope frame at their emission point, ray traced from there "
        "by trace-stream (needs --camera-z)",
    )
    dish.add_argument(
        "--position",
        type=_common.vector,
        metavar="X,Y,Z",
        help="flasher position in the frame of --frame [m]",
    )
    dish.add_argument(
        "--camera-radius",
        type=float,
        metavar="M",
        help="camera radius [m]; sets the telescope radius of the target rule (camera frame) or "
        "the radius of the target disc (telescope frame)",
    )
    dish.add_argument(
        "--camera-z",
        type=float,
        metavar="M",
        help="--frame telescope: height of the camera plane in the telescope frame [m]; the "
        "photons aim at the disc of --camera-radius about (0, 0, camera-z)",
    )
    dish.add_argument(
        "--emission-altitude",
        type=float,
        metavar="M",
        help="emission altitude a.s.l. of the flasher [m], written as zem of every photon. "
        "Without it the photons have no zem and to-simtel uses the observation level + z",
    )
    sec = parser.add_argument_group("secondary (--type secondary)")
    sec.add_argument(
        "--flasher-offset",
        type=float,
        metavar="M",
        help="flasher distance from the axis, in x and y [m]",
    )
    sec.add_argument(
        "--flasher-depth",
        type=float,
        metavar="M",
        help="z offset [m] added to --mirror-camera-distance for the flasher position, as "
        "--flasher-depth of sim_telarray ff-gct.cc:227 (z = distance + depth; telescope frame, z "
        "up, so a positive depth is towards +z, not below the mirror plane)",
    )
    sec.add_argument(
        "--flasher-inclination",
        type=float,
        metavar="DEG",
        help="pointing is altitude -90 deg + inclination; needs a non-isotropic --angular "
        "(an isotropic profile ignores the pointing) unless it is 0",
    )
    sec.add_argument(
        "--mirror-camera-distance",
        type=float,
        metavar="M",
        help="distance from the secondary mirror to the camera [m]",
    )
    sec.add_argument(
        "--fiducial-radius",
        type=float,
        metavar="M",
        help="telescope fiducial radius [m]; sets the target rule",
    )
    sec.add_argument(
        "--delays",
        type=float,
        nargs=4,
        metavar="NS",
        help="time offsets of flashers 1 to 4 [ns] (default 0)",
    )
    sec.add_argument(
        "--fire",
        choices=["all", "alternate", "1", "2", "3", "4"],
        help="all: one event with all flashers; alternate: event k fires "
        "flasher k mod 4; 1..4: only that flasher (default all)",
    )


def build(args: argparse.Namespace) -> dict:
    """Run description of the flasher."""
    if args.type == "dish":
        return _dish(args)
    return _secondary(args)


def _required(value, option: str):
    if value is None:
        raise ValueError(f"{option} is required")
    return value


def _reject(args: argparse.Namespace, names: tuple, applies: str) -> None:
    given = [f"--{name.replace('_', '-')}" for name in names if getattr(args, name) is not None]
    if given:
        raise ValueError(f"{', '.join(given)} applies only to --type {applies}")


def _profiles(args: argparse.Namespace) -> dict:
    return {
        "spectrum": _common.profile(args.spectrum, "spectrum"),
        "pulse": _common.profile(args.pulse, "pulse"),
        "angular": _common.profile(args.angular, "angular"),
    }


def _point(args, profiles, position, axis, photons, *, offset_ns=0.0, to_plane_z0=False):
    return _common.point_emission(
        photons=photons,
        bunch_size=args.bunch_size,
        position_m=position,
        axis=axis,
        angular=profiles["angular"],
        spectrum=profiles["spectrum"],
        pulse=profiles["pulse"],
        target="auto",
        time_offset_ns=offset_ns,
        to_plane_z0=to_plane_z0,
    )


def _dish(args: argparse.Namespace) -> dict:
    _reject(args, _SECONDARY_ONLY, "secondary")
    if args.frame == "telescope":
        return _dish_telescope(args)
    if args.camera_z is not None:
        raise ValueError("--camera-z applies only to --frame telescope")
    position = _required(args.position, "--position X,Y,Z (camera frame) with --type dish")
    if position[2] >= 0.0:
        raise ValueError(
            f"--position z must be negative (got {position[2]:g}): the dish is on the optical "
            "side of the camera plane z = 0, and camera-frame photons travel towards +z"
        )
    radius = _required(args.camera_radius, "--camera-radius with --type dish")
    profiles = _profiles(args)
    events = [
        {
            "repeat": args.events,
            "emissions": [
                _point(args, profiles, position, _TOWARDS_CAMERA, photons, to_plane_z0=True)
            ],
        }
        for photons in args.photons
    ]
    run = _common.run_section(args, frame="camera")
    run["efficiency_status"] = _common.inside_telescope_status("camera")
    if args.emission_altitude is not None:
        run["emission_altitude_m"] = args.emission_altitude
    return {
        "run": run,
        "telescopes": _common.single_telescope(radius),
        "events": events,
    }


def _dish_telescope(args: argparse.Namespace) -> dict:
    """Dish flasher in the telescope frame: photons at their emission point, traced by
    trace-stream from there (run key ``source_inside_telescope``)."""
    position = _required(args.position, "--position X,Y,Z (telescope frame) with --frame telescope")
    camera_z = _required(args.camera_z, "--camera-z with --frame telescope")
    radius = _required(args.camera_radius, "--camera-radius with --type dish")
    if not radius > 0.0:
        raise ValueError(f"--camera-radius must be positive (got {radius:g})")
    if position[2] == camera_z:
        raise ValueError(
            f"--position z ({position[2]:g}) must differ from --camera-z ({camera_z:g}): the "
            "flasher emits towards the camera plane"
        )
    # Towards the camera plane: up for a flasher below it (single mirror), down above it (dual).
    axis = [0.0, 0.0, math.copysign(1.0, camera_z - position[2])]
    target = {
        "kind": "disc",
        "centre_m": [0.0, 0.0, camera_z],
        "normal": [0.0, 0.0, 1.0],
        "radius_m": radius,
    }
    profiles = _profiles(args)
    events = [
        {
            "repeat": args.events,
            "emissions": [
                dict(_point(args, profiles, position, axis, photons), target=target),
            ],
        }
        for photons in args.photons
    ]
    run = _common.run_section(args, frame="telescope", **{INSIDE_KEY: 1})
    run["efficiency_status"] = _common.inside_telescope_status("telescope")
    if args.emission_altitude is not None:
        run["emission_altitude_m"] = args.emission_altitude
    return {
        "run": run,
        "telescopes": _common.single_telescope(radius),
        "events": events,
    }


def _flasher(index: int, offset: float, depth: float, inclination: float, mirror: float):
    """Position and pointing of flasher ``index`` (0..3) in the telescope frame."""
    sx = 1.0 if index < 2 else -1.0
    sy = 1.0 if index % 2 == 0 else -1.0
    x, y = sx * offset, sy * offset
    azimuth = math.atan2(y, x)
    altitude = math.radians(-90.0 + inclination)
    axis = [
        math.cos(altitude) * math.cos(azimuth),
        math.cos(altitude) * math.sin(azimuth),
        math.sin(altitude),
    ]
    return [x, y, mirror + depth], axis


def _secondary(args: argparse.Namespace) -> dict:
    _reject(args, _DISH_ONLY, "dish")
    offset = _required(args.flasher_offset, "--flasher-offset with --type secondary")
    depth = _required(args.flasher_depth, "--flasher-depth with --type secondary")
    inclination = _required(args.flasher_inclination, "--flasher-inclination with --type secondary")
    mirror = _required(
        args.mirror_camera_distance, "--mirror-camera-distance with --type secondary"
    )
    radius = _required(args.fiducial_radius, "--fiducial-radius with --type secondary")
    delays = args.delays or [0.0, 0.0, 0.0, 0.0]
    fire = args.fire or "all"
    profiles = _profiles(args)
    if profiles["angular"]["kind"] == "isotropic" and inclination != 0.0:
        raise ValueError(
            "--flasher-inclination has no effect with an isotropic angular profile (the "
            "default): give --angular (for example cone:angle_deg=20) or use inclination 0"
        )
    geometry = [_flasher(i, offset, depth, inclination, mirror) for i in range(4)]

    def emission(index: int, photons: float) -> dict:
        position, axis = geometry[index]
        return _point(args, profiles, position, axis, photons, offset_ns=delays[index])

    events = []
    for photons in args.photons:
        if fire == "alternate":
            for k in range(args.events):
                index = k % 4
                events.append({
                    "repeat": 1,
                    "metadata": {"flashers": [float(index + 1)]},
                    "emissions": [emission(index, photons)],
                })
        else:
            fired = list(range(4)) if fire == "all" else [int(fire) - 1]
            events.append({
                "repeat": args.events,
                "metadata": {"flashers": [float(i + 1) for i in fired]},
                "emissions": [emission(i, photons) for i in fired],
            })
    run = _common.run_section(args, frame="telescope")
    run["efficiency_status"] = _common.inside_telescope_status("telescope")
    return {
        "run": run,
        "telescopes": _common.single_telescope(radius),
        "events": events,
    }
