"""Rest forms of a programmed sheet: rest metric a_bar and natural curvature b_bar, one 2x2 tensor per face,
written in the flat (layout) coordinates.

Convention used throughout idsurf: the director n = (cos theta, sin theta) is defined modulo pi, t = (-sin, cos)
is the in-plane normal to it, and on actuation the sheet stretches by lam_par along n and lam_perp across n:

    a_bar = lam_par^2 n n^T + lam_perp^2 t t^T

    LCE:        lam_par = lam (< 1, contraction),  lam_perp = lam^-nu
    pneumatic:  lam_par = 1,                        lam_perp = lam_t (> 1, channel inflation)

Natural curvature:

    LCE prints (measured kappa ~ 0.1 /mm):      b_bar = kappa (lam_par^2 n n^T - nu lam_perp^2 t t^T)
    pneumatic plates (vertical channel offset):  b_bar = kappa lam_perp^2 t t^T   (curl across the channels)

Both are b_bar = kappa (c_n lam_par^2 n n^T + c_t lam_perp^2 t t^T); pass nu as a number for the LCE form or as the
pair (c_n, c_t).
"""
import numpy as np


def director_frames(theta):
    """n (M,2) and t (M,2) for director angles theta (M,)."""
    theta = np.asarray(theta, float)
    n = np.stack([np.cos(theta), np.sin(theta)], axis=-1)
    t = np.stack([-n[..., 1], n[..., 0]], axis=-1)
    return n, t


def rest_metric(theta, lam_par, lam_perp):
    """a_bar (M,2,2) = lam_par^2 n n^T + lam_perp^2 t t^T. lam_* scalar or (M,)."""
    n, t = director_frames(theta)
    lp = np.broadcast_to(np.asarray(lam_par, float), n.shape[:-1])[..., None, None]
    lt = np.broadcast_to(np.asarray(lam_perp, float), n.shape[:-1])[..., None, None]
    return lp ** 2 * np.einsum("...i,...j->...ij", n, n) + lt ** 2 * np.einsum("...i,...j->...ij", t, t)


def natural_curvature(theta, lam_par, lam_perp, kappa, nu=0.3):
    """b_bar (M,2,2) = kappa (c_n lam_par^2 n n^T + c_t lam_perp^2 t t^T). kappa, lam_*: scalar or (M,).
    nu: a number (LCE form, c_n, c_t = 1, -nu) or the pair (c_n, c_t)."""
    c_n, c_t = (1.0, -nu) if np.ndim(nu) == 0 else nu
    n, t = director_frames(theta)
    shape = n.shape[:-1]
    lp = np.broadcast_to(np.asarray(lam_par, float), shape)[..., None, None]
    lt = np.broadcast_to(np.asarray(lam_perp, float), shape)[..., None, None]
    k = np.broadcast_to(np.asarray(kappa, float), shape)[..., None, None]
    return k * (c_n * lp ** 2 * np.einsum("...i,...j->...ij", n, n) + c_t * lt ** 2 * np.einsum("...i,...j->...ij", t, t))


def principal_from_metric(a_bar):
    """Eigen-decomposition of a rest metric: (theta, s_small, s_large) with theta (mod pi) the direction of the
    smaller principal stretch s_small = sqrt(smaller eigenvalue). For an LCE metric this is the director and lam;
    for a pneumatic metric (lam_perp > 1) the director is the OTHER direction, theta + pi/2."""
    w, Q = np.linalg.eigh(np.asarray(a_bar, float))
    theta = np.mod(np.arctan2(Q[..., 1, 0], Q[..., 0, 0]), np.pi)
    return theta, np.sqrt(w[..., 0]), np.sqrt(w[..., 1])


def gaussian_curvature_brioschi(U, F, theta, lam_par, lam_perp):
    """Gaussian curvature per face predicted by the rest metric alone (Brioschi formula with discrete gradients,
    as in the pneumatic draft's supplement). U (N,2) flat layout, theta/lam_* per face (M,).

    Metric components on faces -> area-weighted average to vertices -> P1 gradient on faces, applied twice for the
    second derivatives. Accurate for smooth fields on reasonably fine meshes; noisy near defects."""
    U = np.asarray(U, float)
    F = np.asarray(F, int)
    a = rest_metric(theta, lam_par, lam_perp)
    E, Fm, G = a[:, 0, 0], a[:, 0, 1], a[:, 1, 1]
    grad, to_vertex = _p1_operators(U, F)

    def d(phi_face):
        g = grad(to_vertex(phi_face))
        return g[:, 0], g[:, 1]

    Eu, Ev = d(E); Fu, Fv = d(Fm); Gu, Gv = d(G)
    Euu, Euv = d(Eu); _, Evv = d(Ev)
    Fuu, Fuv = d(Fu); Fvu, Fvv = d(Fv)
    Guu, Guv = d(Gu); _, Gvv = d(Gv)
    Fuv = 0.5 * (Fuv + Fvu)
    A = np.empty((len(F), 3, 3)); B = np.zeros((len(F), 3, 3))
    A[:, 0, 0] = -0.5 * Evv + Fuv - 0.5 * Guu
    A[:, 0, 1] = 0.5 * Eu; A[:, 0, 2] = Fu - 0.5 * Ev
    A[:, 1, 0] = Fv - 0.5 * Gu; A[:, 1, 1] = E; A[:, 1, 2] = Fm
    A[:, 2, 0] = 0.5 * Gv; A[:, 2, 1] = Fm; A[:, 2, 2] = G
    B[:, 0, 1] = 0.5 * Ev; B[:, 0, 2] = 0.5 * Gu
    B[:, 1, 0] = 0.5 * Ev; B[:, 1, 1] = E; B[:, 1, 2] = Fm
    B[:, 2, 0] = 0.5 * Gu; B[:, 2, 1] = Fm; B[:, 2, 2] = G
    det = E * G - Fm ** 2
    return (np.linalg.det(A) - np.linalg.det(B)) / det ** 2


def _p1_operators(U, F):
    """Face gradient of a P1 vertex field, and the area-weighted face -> vertex average."""
    P = U[F]                                                   # (M,3,2)
    x, y = P[..., 0], P[..., 1]
    nx, pv = [1, 2, 0], [2, 0, 1]
    area2 = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
    gx = (y[:, nx] - y[:, pv]) / area2[:, None]
    gy = (x[:, pv] - x[:, nx]) / area2[:, None]
    area = 0.5 * np.abs(area2)
    w = np.bincount(F.ravel(), np.repeat(area, 3), len(U))

    def grad(phi_v):
        pf = phi_v[F]
        return np.stack([(pf * gx).sum(1), (pf * gy).sum(1)], axis=1)

    def to_vertex(phi_f):
        return np.bincount(F.ravel(), np.repeat(area * phi_f, 3), len(U)) / w

    return grad, to_vertex
