"""Conservative bounds of optical elements, from the optics records of an optical model.

A bound is an upper bound (of a height or of a dot product with a direction) over the whole
element, not only over its vertices: asphere sags, facet footprints and the walls of obscurers
included. The compiler places the star-light disk with `optics_top_z_m`; the model checks input
planes with the same bounds, so both agree on where the optics end.

The bounds are computed once, in the C++ core (`stream_trace.hpp`), which trace-stream also uses;
these functions call it through `obdeect.ray_tracing._core`.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np
from obdeect.ray_tracing import _core
from obdeect.ray_tracing.errors import ModelError

UP = np.array([0.0, 0.0, 1.0])


def _call(function, *args: Any, **options: Any) -> float:
    try:
        return function(*args, **options)
    except ValueError as error:
        raise ModelError(str(error)) from error


def _direction(direction: np.ndarray) -> np.ndarray:
    return np.ascontiguousarray(direction, dtype=np.float64)


def circumradius(aperture: str, diameter_m: float) -> float:
    """Radius [m] of the circle that encloses an aperture of the given diameter (flat to flat
    for hexagons, corner to corner for squares)."""
    return _call(_core.circumradius, aperture, float(diameter_m))


def obscurer_top_z_m(obscurer: Mapping[str, Any]) -> float:
    """Highest z [m] of one obscurer record."""
    return _call(_core.obscurer_top_z, dict(obscurer))


def obscurer_support(obscurer: Mapping[str, Any], direction: np.ndarray) -> float:
    """Maximum dot product with a direction over an obscurer's geometry."""
    return _call(_core.obscurer_support, dict(obscurer), _direction(direction))


def asphere_support(
    asphere: Mapping[str, Any], direction: np.ndarray, *, margin: bool = True
) -> float:
    """Bound on the dot product over an asphere (a mirror or the focal surface).

    An asphere point at radius r has the direction's dot product hypot(d_x, d_y) r + d_z z(r).
    The maximum over the radial samples is taken; with `margin`, the interpolation error between
    samples is added, bounded with the maximum absolute second derivative of that polynomial.
    """
    return _call(_core.asphere_support, dict(asphere), _direction(direction), margin=margin)


def mirror_support(
    mirror: Mapping[str, Any], direction: np.ndarray, *, margin: bool = True
) -> float:
    """Conservative bound on the dot product over a mirror's surface, alignments included.

    A facet's footprint lies within its circumradius plus its sag about the centre, so that
    bound is used. An alignment is bounded by a sphere around the nominal mirror plus the
    translation.
    `margin` is passed to `asphere_support`.
    """
    return _call(_core.mirror_support, dict(mirror), _direction(direction), margin=margin)


def optics_top_z_m(optics: Mapping[str, Any], *, margin: bool = True) -> float:
    """Highest z [m] of any optical element of an optics record: the mirrors (primary and
    secondary), the focal surface and every obscurer on any leg. `margin` as in
    `asphere_support` (the interpolation margin of the asphere samples)."""
    return _call(_core.optics_top_z, dict(optics), margin=margin)
