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
# Vertices this many tolerances from a facet plane take part in candidate triples.
_CANDIDATE_BAND = 10.0
# Up to this many vertices the exhaustive search is as fast as the incremental hull (a structure
# element has 8 corners; the break-even is at about 12 to 16) and follows the definition exactly.
EXHAUSTIVE_LIMIT = 16


def convex_hull(vertices: list[list[float]]) -> list[list[float]]:
    """Face planes [nx, ny, nz, d] of the convex hull of a few points.

    Both algorithms give the same planes in the same order for well-conditioned input. Up to
    ``EXHAUSTIVE_LIMIT`` vertices the exhaustive search (the definition) is used, above it the
    incremental hull, which scales as ``O(n * h)`` instead of ``O(n^3)`` candidates.
    """
    if len(vertices) < 4:
        raise ModelError(NO_VOLUME)
    if len(vertices) <= EXHAUSTIVE_LIMIT:
        return convex_hull_exhaustive(vertices)
    return convex_hull_incremental(vertices)


def convex_hull_exhaustive(vertices: list[list[float]]) -> list[list[float]]:
    """Face planes of the convex hull by testing every vertex triple, ``O(n^3)`` candidates.

    A triple ``(i, j, k)`` in lexicographic order proposes the plane through it when its cross
    product is not negligible and all vertices lie on one side within ``1e-9 * scale``; a triple
    whose vertices already lie on a found face, and a plane equal to a found one, are skipped.
    This is the reference definition of the planes and their order.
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


def convex_hull_incremental(vertices: list[list[float]]) -> list[list[float]]:
    """Face planes [nx, ny, nz, d] of the convex hull of many points, ``O(n * h)``.

    The normal ``n`` is the outward unit normal and the inside is ``n.x <= d``. A triple of vertices
    ``(i, j, k)``, taken in lexicographic order, proposes the plane through it when the cross
    product is not negligible (``1e-12 * scale**2``, ``scale`` being the largest pairwise
    distance) and all vertices lie on one side of the plane within ``1e-9 * scale``. A triple is
    skipped when all three of its vertices already lie on a plane found before, and a plane
    is dropped when an earlier plane has the same normal and offset within the tolerance. The
    result has at least four planes, otherwise ``ModelError`` is raised (no volume).

    Only the triples that can be faces are tested: the triples of the vertices on each facet of the
    hull surface (the surface is built by incremental insertion of the vertices). Vertices within
    the tolerance of a face take part in its triples, so a nearly collinear or nearly coplanar
    vertex can propose a plane, as in the original algorithm.

    Complexity, with ``n`` vertices and ``h`` triangular facets of the hull surface (``h = 2n - 4``
    for points in general position):

    - the scale uses all pairs: ``O(n^2)`` distance evaluations;
    - the surface: each vertex is tested against the current facets in one vector operation,
      ``O(n * h)`` time and ``O(h)`` memory;
    - the candidates (the triples of the on-face vertices of each facet, ``O(h)`` of them when
      faces have few vertices) are tested in lexicographic order against the found planes in
      vector operations: ``O(h^2)`` element operations, with ``O(h)`` Python-level steps.

    Duplicated vertices and vertices on faces or edges are accepted and do not add planes. If the
    vertices are flat within the tolerance (no tetrahedron with a height above the tolerance
    exists), all triples are tested, ``O(n^4)``; such input has no volume and is rejected anyway.
    Only the standard library and numpy are used.
    """
    count = len(vertices)
    if count < 4:
        raise ModelError(NO_VOLUME)
    scale = max(math.dist(a, b) for a in vertices for b in vertices)
    if not scale > 0.0:
        raise ModelError(NO_VOLUME)
    points = np.asarray(vertices, dtype=float)
    tolerance = 1e-9 * scale
    min_length = 1e-12 * scale * scale

    surface = _surface_triangles(points, tolerance)
    if surface is None:
        candidates = itertools.combinations(range(count), 3)
    else:
        candidates = sorted(_face_triples(vertices, points, surface, tolerance, min_length))

    known = np.empty((0, 4))
    planes: list[list[float]] = []
    for triple in candidates:
        if _lies_on_a_plane(known, points, triple, tolerance):
            continue
        plane = _triple_plane(vertices, points, triple, tolerance, min_length)
        if plane is None:
            continue
        if _has_twin(known, plane, tolerance):
            continue
        planes.append(plane)
        known = np.vstack([known, plane])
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


def _lies_on_a_plane(
    known: np.ndarray, points: np.ndarray, triple: tuple[int, int, int], tolerance: float
) -> bool:
    """True if all three vertices of the triple lie within the tolerance of one known plane."""
    if known.shape[0] == 0:
        return False
    on_plane = np.ones(known.shape[0], dtype=bool)
    for v in triple:
        x = points[v]
        value = known[:, 0] * x[0] + known[:, 1] * x[1] + known[:, 2] * x[2]
        on_plane &= np.abs(value - known[:, 3]) <= tolerance
    return bool(on_plane.any())


def _has_twin(known: np.ndarray, plane: list[float], tolerance: float) -> bool:
    """True if a known plane has the same normal (dot > 1 - 1e-12) and offset within tolerance."""
    if known.shape[0] == 0:
        return False
    parallel = plane[0] * known[:, 0] + plane[1] * known[:, 1] + plane[2] * known[:, 2] > 1 - 1e-12
    return bool((parallel & (np.abs(plane[3] - known[:, 3]) <= tolerance)).any())


def _surface_triangles(points: np.ndarray, tolerance: float) -> list[tuple[int, int, int]] | None:
    """Triangular facets (sorted index triples) of the hull surface, or None if the points are flat.

    Starts from a tetrahedron of the points (greedy: farthest from the first point, then from the
    line, then from the plane) and inserts the other points one by one; a point is inserted if it
    lies more than ``tolerance`` outside some facet. Points inside, or on, the hull are skipped.
    Facets are oriented outward by the centroid of the starting tetrahedron, which is inside the
    hull.
    """
    count = len(points)
    first = min(range(count), key=lambda v: tuple(points[v]))
    offsets = points - points[first]
    distance = np.linalg.norm(offsets, axis=1)
    second = int(np.argmax(distance))
    if not distance[second] > tolerance:
        return None
    axis = offsets[second] / distance[second]
    radial = np.linalg.norm(offsets - np.outer(offsets @ axis, axis), axis=1)
    third = int(np.argmax(radial))
    if not radial[third] > tolerance:
        return None
    normal = np.cross(offsets[second], offsets[third])
    normal = normal / np.linalg.norm(normal)
    fourth = int(np.argmax(np.abs(offsets @ normal)))
    if not abs(offsets[fourth] @ normal) > tolerance:
        return None

    base = (first, second, third, fourth)
    centre = points[list(base)].mean(axis=0)

    def facet(triple):
        a, b, c = (points[v] for v in triple)
        n = np.cross(b - a, c - a)
        length = np.linalg.norm(n)
        if not length > 0.0:
            return None
        n = n / length
        if n @ (a - centre) < 0.0:
            n = -n
        return triple, n, float(n @ a)

    facets = [f for f in (facet(t) for t in itertools.combinations(base, 3)) if f is not None]
    for v in range(count):
        if v in base:
            continue
        normals = np.array([f[1] for f in facets])
        offsets_of_facets = np.array([f[2] for f in facets])
        visible = normals @ points[v] - offsets_of_facets > tolerance
        if not visible.any():
            continue
        edges: dict[tuple[int, int], int] = {}
        for index in np.flatnonzero(visible):
            a, b, c = facets[index][0]
            for u, w in ((a, b), (b, c), (c, a)):
                key = (min(u, w), max(u, w))
                edges[key] = edges.get(key, 0) + 1
        facets = [f for f, seen in zip(facets, visible) if not seen]
        for (u, w), uses in edges.items():
            if uses == 1:
                created = facet((u, w, v))
                if created is not None:
                    facets.append(created)
    return [tuple(sorted(f[0])) for f in facets]


def _face_triples(
    vertices: list[list[float]],
    points: np.ndarray,
    facets: list[tuple[int, int, int]],
    tolerance: float,
    min_length: float,
) -> set[tuple[int, int, int]]:
    """Vertex triples that can propose a face.

    For each facet the vertices within ``_CANDIDATE_BAND`` tolerances of its plane take part. The
    lexicographic loop in convex_hull skips every triple whose vertices lie on a plane found
    before, so of the triples of vertices within one tolerance of the facet (the core) only the
    first one that defines a plane is needed, however many vertices the face has, provided they all
    lie within one tolerance of that plane (otherwise all triples of the core are kept). A vertex
    between one and ``_CANDIDATE_BAND`` tolerances from the facet (an extra) can change the plane
    of a triple, so every triple with an extra vertex is kept. The number of candidates is ``O(h)``
    plus ``O(e * m^2)`` for ``e`` extras and ``m`` vertices on a facet, not ``O(m^3)``.
    """
    triples: set[tuple[int, int, int]] = set()
    seen: set[tuple[int, ...]] = set()
    for facet in facets:
        plane = _triple_plane(vertices, points, facet, tolerance, min_length)
        if plane is None:
            continue
        distance = np.abs(
            plane[0] * points[:, 0] + plane[1] * points[:, 1] + plane[2] * points[:, 2] - plane[3]
        )
        members = tuple(np.flatnonzero(distance <= _CANDIDATE_BAND * tolerance).tolist())
        if len(members) < 3 or members in seen:
            continue
        seen.add(members)
        core = [v for v in members if distance[v] <= tolerance]
        for triple in itertools.combinations(members, 3):
            first = _triple_plane(vertices, points, triple, tolerance, min_length)
            if first is not None:
                break
        else:
            continue
        triples.add(triple)
        flat = np.abs(points[core] @ np.array(first[:3]) - first[3]) <= tolerance
        if not flat.all():
            # Noise at the tolerance scale: the vertices of the face are not all on the plane of
            # the first triple, so later triples can define planes of their own.
            triples.update(itertools.combinations(core, 3))
        extras = [v for v in members if distance[v] > tolerance]
        for extra in extras:
            others = [v for v in members if v != extra]
            for a, b in itertools.combinations(others, 2):
                i, j, k = sorted((a, b, extra))
                triples.add((i, j, k))
    return triples
