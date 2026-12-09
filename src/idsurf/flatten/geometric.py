"""Geometric flattening: a first flat parametrisation of the target surface, with no material in it.

    lscm      least-squares conformal map (libigl). Angle preserving; two boundary vertices pinned, then rescaled so
              the layout has the area of the target.
    harmonic  boundary mapped to a circle (arc-length spacing), interior by a harmonic map (libigl). Always
              bijective for a disc-like mesh; scale fixed by area.
    arap      as-rigid-as-possible, started from LSCM. Implemented as local-global with the Isometric model
              (Liu et al. 2008), which is the same solver the actuation-aware step uses.
    pca       orthogonal projection on the best-fit plane (fast, only for nearly flat targets).

All methods need a disc-like mesh (one boundary loop, no handles). The result is oriented so that most faces keep a
positive orientation.

Credits: libigl (A. Jacobson, D. Panozzo et al., https://libigl.github.io), LSCM: B. Levy, S. Petitjean, N. Ray,
J. Maillot, SIGGRAPH 2002. ARAP parametrisation: L. Liu, L. Zhang, Y. Xu, C. Gotsman, S. J. Gortler, SGP 2008.
"""
import numpy as np

from ..geometry.mesh import boundary_loop, face_areas, signed_areas_2d

METHODS = ("lscm", "harmonic", "arap", "pca")


def flatten_geometric(v, f, method="lscm", arap_iters=100):
    """Flat layout u (N,2) of the target (v, f) by a purely geometric method (see module doc)."""
    v = np.asarray(v, float)
    f = np.asarray(f, np.int64)
    if method == "pca":
        u = _pca(v)
    elif method == "lscm":
        u = _lscm(v, f)
    elif method == "harmonic":
        u = _harmonic(v, f)
    elif method == "arap":
        from .local_global import LocalGlobal
        from ..actuation.base import Isometric
        lg = LocalGlobal(v, f, model=Isometric(), u0=_lscm(v, f))
        u = lg.solve(max_iter=arap_iters)
    else:
        raise ValueError(f"unknown method {method!r}, use one of {METHODS}")
    return _orient(_rescale(u, v, f), f)


def distortion(u, v, f):
    """Per-face singular values (M,2) of the map target -> layout (1, 1 = isometric)."""
    from .local_global import LocalGlobal
    from ..actuation.base import Isometric
    lg = LocalGlobal(v, f, model=Isometric(), u0=u)
    return lg.singular_values()


# ----------------------------------------------------------------------------- methods
def _pca(v):
    c = v - v.mean(0)
    _, _, Vt = np.linalg.svd(c, full_matrices=False)
    return c @ Vt[:2].T


def _lscm(v, f):
    import igl
    bnd = boundary_loop(f)
    if len(bnd) < 2:
        raise ValueError("LSCM needs a mesh with a boundary")
    i = bnd[0]
    j = bnd[np.argmax(np.linalg.norm(v[bnd] - v[i], axis=1))]
    d = np.linalg.norm(v[j] - v[i])
    b = np.array([i, j], np.int64)
    bc = np.array([[0.0, 0.0], [d, 0.0]])
    out = igl.lscm(v, f, b, bc)
    u = out[0] if isinstance(out, tuple) else out
    return np.asarray(u, float)[:, :2]


def _harmonic(v, f):
    import igl
    bnd = boundary_loop(f).astype(np.int64)
    seg = np.linalg.norm(v[np.roll(bnd, -1)] - v[bnd], axis=1)
    s = np.r_[0.0, np.cumsum(seg)[:-1]] / seg.sum()
    bc = np.c_[np.cos(2 * np.pi * s), np.sin(2 * np.pi * s)]
    return np.asarray(igl.harmonic(v, f, bnd, bc, 1), float)[:, :2]


# ----------------------------------------------------------------------------- normalisation
def _rescale(u, v, f):
    a3, a2 = face_areas(v, f).sum(), np.abs(signed_areas_2d(u, f)).sum()
    u = u - u.mean(0)
    return u * np.sqrt(a3 / a2) if a2 > 0 else u


def _orient(u, f):
    if np.sum(signed_areas_2d(u, f) < 0) > len(f) / 2:
        u = u * [-1.0, 1.0]
    return u
