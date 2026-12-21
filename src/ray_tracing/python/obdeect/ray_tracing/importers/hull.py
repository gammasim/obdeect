"""Convex hull face planes of a structure element's corner points.

The optical model stores the faces of each convex polyhedron as planes ``[nx, ny, nz, d]``. The
planes are part of the hashed model, so their values and their order are fixed: each face is
described by a vertex triple ``(i, j, k)`` with ``i < j < k``, its plane is computed with the same
float arithmetic as before, and the faces are listed in lexicographic order of their triples.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
from obdeect.ray_tracing.errors import ModelError

NO_VOLUME = "a structure element has no volume (its vertices are coplanar)"


def convex_hull(vertices: list[list[float]]) -> list[list[float]]:
    """Face planes [nx, ny, nz, d] of the convex hull of a few points, from every vertex triple.

    ``O(n^3)`` candidates: a structure element has a few corners (8 for a box).

    A triple ``(i, j, k)`` in lexicographic order proposes the plane through it when its cross
    product is not negligible and all vertices lie on one side within ``1e-9 * scale``; a triple
    whose vertices already lie on a found face, and a plane equal to a found one, are skipped.
    This is the definition of the planes and their order. The normal ``n`` is the outward unit
    normal and the inside is ``n.x <= d``. At least four planes are needed, otherwise
    ``ModelError`` is raised (no volume).
    """
    if len(vertices) < 4:
        raise ModelError(NO_VOLUME)
    points = np.asarray(vertices, dtype=float)
    scale = max(math.dist(a, b) for a in vertices for b in vertices)
    if not scale > 0.0:
        raise ModelError(NO_VOLUME)
    tolerance = 1e-9 * scale
    min_length = 1e-12 * scale * scale
    planes: list[list[float]] = []
    for i, j, k in itertools.combinations(range(len(vertices)), 3):
        if any(
            all(
                abs(
                    plane[0] * vertices[v][0]
                    + plane[1] * vertices[v][1]
                    + plane[2] * vertices[v][2]
                    - plane[3]
                )
                <= tolerance
                for v in (i, j, k)
            )
            for plane in planes
        ):
            continue
        plane = _triple_plane(vertices, points, (i, j, k), tolerance, min_length)
        if plane is None:
            continue
        if not any(
            plane[0] * q[0] + plane[1] * q[1] + plane[2] * q[2] > 1 - 1e-12
            and abs(plane[3] - q[3]) <= tolerance
            for q in planes
        ):
            planes.append(plane)
    if len(planes) < 4:
        raise ModelError(NO_VOLUME)
    return planes


def _triple_plane(
    vertices: list[list[float]],
    points: np.ndarray,
    triple: tuple[int, int, int],
    tolerance: float,
    min_length: float,
) -> list[float] | None:
    """Plane [nx, ny, nz, d] through a vertex triple if all vertices lie on one side of it."""
    i, j, k = triple
    a, b, c = vertices[i], vertices[j], vertices[k]
    e = [b[0] - a[0], b[1] - a[1], b[2] - a[2]]
    f = [c[0] - a[0], c[1] - a[1], c[2] - a[2]]
    normal = [
        e[1] * f[2] - e[2] * f[1],
        e[2] * f[0] - e[0] * f[2],
        e[0] * f[1] - e[1] * f[0],
    ]
    length = math.sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2])
    if length <= min_length:
        return None
    normal = [v / length for v in normal]
    offset = normal[0] * a[0] + normal[1] * a[1] + normal[2] * a[2]
    sides = (
        normal[0] * points[:, 0] + normal[1] * points[:, 1] + normal[2] * points[:, 2]
    ) - offset
    if np.all(sides <= tolerance):
        return [*normal, offset]
    if np.all(sides >= -tolerance):
        return [-normal[0], -normal[1], -normal[2], -offset]
    return None
