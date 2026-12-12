"""Hatching along a director field: short straight strokes parallel to the director in every face, like print paths.

The strokes are the lines {p : p . t = k * spacing} (t perpendicular to the director) clipped to each face of the flat
layout. Neighbouring faces with similar directors give nearly continuous lines, so the picture reads like the infill
of a print. The strokes are returned in barycentric coordinates, so the same hatching can be drawn on the layout, on
the target and on the simulated shape (any embedding with the same faces).

This is a visual aid, not a toolpath: closed-loop toolpaths and G-code are Phase 4 of the roadmap.
"""
import numpy as np


def hatch(U, F, theta, spacing):
    """Strokes along the director theta (per face, radians, mod pi) in the layout U (N,2), F (M,3), `spacing` apart.

    Returns (face, bary): face (S,) the face of each stroke, bary (S,2,3) the barycentric coordinates of its two
    end points in that face."""
    U, F = np.asarray(U, float)[:, :2], np.asarray(F, int)
    theta = np.asarray(theta, float)
    if spacing <= 0:
        raise ValueError("spacing must be positive")
    t = np.stack([-np.sin(theta), np.cos(theta)], axis=1)            # across the director
    s = np.einsum("fkd,fd->fk", U[F], t) / spacing                   # (M,3) in units of the spacing
    k0 = np.ceil(s.min(1)).astype(int)
    k1 = np.floor(s.max(1)).astype(int)
    count = np.maximum(k1 - k0 + 1, 0)
    face = np.repeat(np.arange(len(F)), count)
    if len(face) == 0:
        return face, np.zeros((0, 2, 3))
    first = np.repeat(np.cumsum(count) - count, count)
    c = np.repeat(k0, count) + (np.arange(len(face)) - first)        # line value of each candidate stroke
    sf = s[face]
    pts = np.zeros((len(face), 3, 3))                                # up to one crossing per edge
    hit = np.zeros((len(face), 3), bool)
    for e, (i, j) in enumerate(((0, 1), (1, 2), (2, 0))):
        si, sj = sf[:, i], sf[:, j]
        lo, hi = np.minimum(si, sj), np.maximum(si, sj)
        h = (lo <= c) & (c < hi)
        w = np.where(h, (c - si) / np.where(hi > lo, sj - si, 1.0), 0.0)
        pts[:, e, i] = 1.0 - w
        pts[:, e, j] = w
        hit[:, e] = h
    ok = hit.sum(1) == 2                                             # drop strokes that only touch a vertex
    order = np.argsort(~hit, axis=1, kind="stable")[:, :2]           # the two crossed edges
    bary = np.take_along_axis(pts, order[:, :, None], axis=1)
    return face[ok], bary[ok]


def embed(face, bary, X, F):
    """End points of the strokes on the embedding X (N,2 or N,3) of the faces F. Returns (S,2,dim)."""
    X, F = np.asarray(X, float), np.asarray(F, int)
    return np.einsum("skv,svd->skd", bary, X[F[face]])


def as_curve_network(points):
    """(S,2,dim) strokes -> nodes (2S,dim) and edges (S,2), the input of polyscope.register_curve_network."""
    S = len(points)
    return points.reshape(2 * S, -1), np.arange(2 * S).reshape(S, 2)
