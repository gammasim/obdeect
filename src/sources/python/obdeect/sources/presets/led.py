"""LED: light sources in front of selected camera pixels (camera frame).

Pixels come from a camera definition file: ``Pixel <id> <type> <x> <y>`` lines with positions in
cm (the file's own unit), and trigger lines (``Trigger``, ``MajorityTrigger``,
``AnalogSumTrigger``, ``DigitalSumTrigger``, ``DigitalTrigger``; other lines such as
``DefaultTrigger`` are ignored) naming groups of pixels. ``FlipX`` and ``FlipY`` flip the pixel
positions that follow, and a ``Rotate`` or ``Rotation`` angle [deg] rotates all positions
counter-clockwise after the flips, as sim_telarray does (sim_imaging.c:6552-6580 reads the keywords,
sim_config.c:3037 applies the angle); the last such line wins. Pixel lists look like
``1 +2 3 [4,5]``: ``+`` marks a required pixel, ``[..]`` lists pre-summed slave pixels, ``%``
starts a comment. Each lit pixel is one point emission at the pixel position, at
``--distance-to-camera`` in front of the camera plane (0, the default, is the pixel in the plane
z = 0, without the air path from the shutter).

``--mirror-class`` is the mirror class of the telescope the camera belongs to. The camera frame C is
the telescope frame translated along z (docs/stream/format.md), so the camera-file frame is the
camera frame for both classes, and the light direction follows the mirror class. Class 1 (single
mirror): the LED is at z = -distance and emits along +z (cz > 0). Class 2 (dual mirror): the LED is
at z = +distance, on the side the light comes from, and emits along -z (cz < 0), the natural
direction of a dual-mirror photon; the pixel positions are not rotated.
"""

import argparse
import math
import re
import warnings
from itertools import combinations
from pathlib import Path
from typing import NamedTuple

from obdeect.sources.presets import _common

NAME = "led"
HELP = "LEDs in front of selected camera pixels (camera frame)"

#: Keywords of trigger-group lines (sim_telarray sim_imaging.c; other words, such as
#: ``DefaultTrigger``, are not groups). Keywords are case-insensitive.
_TRIGGER_KEYWORDS = frozenset({
    "trigger",
    "majoritytrigger",
    "analogsumtrigger",
    "digitalsumtrigger",
    "digitaltrigger",
})
_PARALLEL = {"kind": "cone", "angle_deg": 0.0}
_ITEM = re.compile(r"([+]?)[ \t]*(\d+)[ \t]*(?:\[([^\]]*)\])?")


class _Item(NamedTuple):
    id: int
    required: bool
    slaves: list[int]


def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Options of the LED preset."""
    parser.add_argument(
        "--camera-file",
        required=True,
        metavar="FILE",
        help="camera definition: Pixel and Trigger lines (positions in cm)",
    )
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--use", metavar="LIST", help="pixel list, e.g. '1 +2 [3,4] 5'")
    modes.add_argument(
        "--use-trg-rand", type=int, metavar="N", help="N events from random trigger groups"
    )
    modes.add_argument(
        "--use-trg-all", action="store_true", help="one list per trigger group of the camera file"
    )
    parser.add_argument(
        "--require",
        type=int,
        default=0,
        metavar="N",
        help="pixels per event of each list (0: all pixels of the list)",
    )
    parser.add_argument(
        "--random", action="store_true", help="pick the --require pixels of each event at random"
    )
    parser.add_argument(
        "--slaves", action="store_true", help="also fire the pre-summed slave pixels"
    )
    parser.add_argument(
        "--mirror-class",
        type=int,
        required=True,
        choices=(1, 2),
        help="mirror class of the telescope: 1 single mirror, 2 dual mirror (light travels along "
        "-z, see the module docstring)",
    )
    _common.add_run_arguments(parser)
    _common.add_profile_arguments(parser, angular=None)
    parser.add_argument(
        "--distance-to-camera",
        type=float,
        default=0.0,
        metavar="M",
        help="distance [m] of the LEDs in front of the camera plane (for LEDs on the shutter); "
        "0 emits at the pixel in the camera plane, without the air path to the pixel",
    )
    parser.add_argument(
        "--photons", type=float, required=True, metavar="N", help="photons into 4 pi per LED"
    )
    parser.add_argument(
        "--bunch-size", type=float, default=1.0, metavar="N", help="photons per bunch (>= 1)"
    )
    parser.add_argument(
        "--camera-radius",
        type=float,
        required=True,
        metavar="M",
        help="camera radius [m]; sets the telescope radius of the target rule",
    )


def build(args: argparse.Namespace) -> dict:
    """Run description: one event per pixel combination."""
    if args.random and args.require <= 0:
        raise ValueError("--random needs --require N with N > 0")
    if not (args.distance_to_camera >= 0.0 and math.isfinite(args.distance_to_camera)):
        raise ValueError("--distance-to-camera must be finite and >= 0")
    pixels, triggers = read_camera(args.camera_file, args.slaves)
    rng = _common.choice_rng(args.seed)
    spectrum = _common.profile(args.spectrum, "spectrum")
    pulse = _common.profile(args.pulse, "pulse")
    events = []
    for items in _pixel_lists(args, triggers, rng):
        _check_ids(items, pixels, args.slaves)
        size = len(items)
        nreq = args.require or size
        if nreq > size:
            warnings.warn(f"required {nreq} pixels but the list has {size}; list skipped")
            continue
        if nreq == size:
            events.append(_event(args, items, pixels, spectrum, pulse, args.events))
        elif args.random:
            for _ in range(args.events):
                picks = rng.choice(size, size=nreq, replace=False)
                events.append(_event(args, [items[k] for k in picks], pixels, spectrum, pulse, 1))
        else:
            for combo in _combinations(items, nreq):
                events.append(_event(args, combo, pixels, spectrum, pulse, args.events))
    run = _common.run_section(args, frame="camera")
    run["efficiency_status"] = _common.inside_telescope_status("camera")
    return {
        "run": run,
        "telescopes": _common.single_telescope(args.camera_radius),
        "events": events,
    }


def read_camera(path: str, keep_slaves: bool) -> tuple[dict[int, tuple[float, float]], list[str]]:
    """Pixel positions [cm] by id, and the pixel-list text of each trigger group."""
    pixels: dict[int, tuple[float, float]] = {}
    triggers: list[str] = []
    flip_x = flip_y = False
    rotation_deg = 0.0
    for raw in Path(path).read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        words = line.split()
        keyword = words[0].lower()
        if keyword == "pixel":
            try:
                pixel_id, x, y = int(words[1]), float(words[3]), float(words[4])
            except IndexError, ValueError:
                warnings.warn(f"problem with pixel definition, line skipped: {line}")
                continue
            if pixel_id < 0:
                raise ValueError(f"negative pixel id {pixel_id}")
            if pixel_id in pixels:
                raise ValueError(f"duplicate pixel id {pixel_id}")
            # As sim_telarray, FlipX and FlipY act on the Pixel lines that follow them.
            pixels[pixel_id] = (-x if flip_x else x, -y if flip_y else y)
        elif keyword in ("flipx", "flip-x"):
            flip_x = True
        elif keyword in ("flipy", "flip-y"):
            flip_y = True
        elif keyword in ("rotate", "rotation"):
            rotation_deg = _rotation_deg(words, line)
        elif keyword in _TRIGGER_KEYWORDS:
            triggers.append(trigger_text(line, keep_slaves))
    return _rotate(pixels, rotation_deg), triggers


def _rotation_deg(words: list[str], line: str) -> float:
    """Camera rotation [deg] of a Rotate line; as sim_telarray (sscanf %lf), unreadable is 0."""
    try:
        return float(words[1])
    except IndexError, ValueError:
        warnings.warn(f"unreadable camera rotation, taken as 0: {line}")
        return 0.0


def _rotate(pixels: dict[int, tuple[float, float]], angle_deg: float) -> dict:
    """Positions rotated counter-clockwise by angle: x' = x cos - y sin, y' = x sin + y cos."""
    if angle_deg == 0.0:
        return pixels
    c, s = math.cos(math.radians(angle_deg)), math.sin(math.radians(angle_deg))
    return {i: (x * c - y * s, x * s + y * c) for i, (x, y) in pixels.items()}


def trigger_text(line: str, keep_slaves: bool) -> str:
    """Pixel-list text of a trigger line: the text after the first 'of', without slave groups."""
    text = line
    position = text.find("of")
    if position >= 0:
        text = text[position + 2 :].lstrip(" \t")
    return text if keep_slaves else re.sub(r"\[[^\]]*\]", "", text)


def parse_pixel_list(text: str) -> list[_Item]:
    """Items of a pixel list; a repeated pixel is used once, with a warning."""
    rest = re.split(r"[%\n]", text, maxsplit=1)[0].strip(" \t")
    items: list[_Item] = []
    seen: set[int] = set()
    while rest:
        match = _ITEM.match(rest)
        if match is None:
            raise ValueError(f"invalid in list of pixels to use: '{rest}'")
        slaves = match.group(3)
        if slaves is not None and not re.fullmatch(r"[\d \t,]*", slaves):
            raise ValueError(f"invalid pre-sum pixel group [{slaves}] in '{text}'")
        rest = rest[match.end() :].lstrip(" \t")
        item = _Item(
            int(match.group(2)),
            bool(match.group(1)),
            [int(s) for s in re.findall(r"\d+", slaves or "")],
        )
        if item.id in seen:
            warnings.warn(f"duplicated pixel {item.id} in use list, used only once")
            continue
        seen.add(item.id)
        items.append(item)
    if not items:
        raise ValueError("failed to obtain a pixel list")
    return items


def _pixel_lists(args, triggers: list[str], rng) -> list[list[_Item]]:
    if args.use is not None:
        return [parse_pixel_list(trigger_text(args.use, args.slaves))]
    if not triggers:
        raise ValueError("the camera definition has no trigger groups")
    if args.use_trg_all:
        return [parse_pixel_list(text) for text in triggers]
    return [
        parse_pixel_list(triggers[int(rng.integers(len(triggers)))])
        for _ in range(args.use_trg_rand)
    ]


def _check_ids(items: list[_Item], pixels: dict, slaves_kept: bool) -> None:
    for item in items:
        ids = [item.id, *(item.slaves if slaves_kept else [])]
        for pixel_id in ids:
            if pixel_id not in pixels:
                raise ValueError(f"pixel ID {pixel_id} is not defined in the camera file")


def _combinations(items: list[_Item], nreq: int) -> list[list[_Item]]:
    """Combinations of nreq pixels: the required ones first, then optional ones in list order."""
    required = [k for k, item in enumerate(items) if item.required]
    optional = [k for k, item in enumerate(items) if not item.required]
    if len(required) >= nreq:
        picks = [required]
    else:
        picks = [
            sorted([*required, *extra]) for extra in combinations(optional, nreq - len(required))
        ]
    return [[items[k] for k in pick] for pick in picks]


def camera_point(
    x_cm: float, y_cm: float, mirror_class: int, distance_m: float = 0.0
) -> tuple[list[float], list[float]]:
    """Position [m] and direction of an LED in front of a pixel, in the camera frame.

    Class 1 (single mirror): the LED is at z = -distance_m and the light goes along +z. Class 2
    (dual mirror, camera frame translated along z, docs/stream/format.md): the LED is at
    z = +distance_m and the light goes along -z. In both, the pixel is at its file position. A
    distance of 0 puts the LED at the pixel.
    """
    position = [x_cm / 100.0, y_cm / 100.0]
    if mirror_class == 1:
        return [*position, -distance_m], [0.0, 0.0, 1.0]
    return [*position, distance_m], [0.0, 0.0, -1.0]


def _event(args, items: list[_Item], pixels: dict, spectrum, pulse, repeat: int) -> dict:
    """One event firing the given pixels: a point emission per pixel (and per slave, if kept)."""
    emissions = []
    for item in items:
        for pixel_id in [item.id, *(item.slaves if args.slaves else [])]:
            x, y = pixels[pixel_id]
            position, axis = camera_point(x, y, args.mirror_class, args.distance_to_camera)
            emissions.append(
                _common.point_emission(
                    photons=args.photons,
                    bunch_size=args.bunch_size,
                    position_m=position,
                    axis=axis,
                    angular=_PARALLEL,
                    spectrum=spectrum,
                    pulse=pulse,
                    target="auto",
                )
            )
    labels = [float(item.id) for item in items]
    return {"repeat": repeat, "metadata": {"pixels": labels}, "emissions": emissions}
