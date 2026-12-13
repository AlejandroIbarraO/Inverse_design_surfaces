"""Actuation-aware local-global flattening (Tool 1, step 2).

Flatten a target surface (v, f) into a layout u such that, on every face, the map target -> layout has the
singular values the actuation model can produce:

    local step   per face: SVD of J = du/dx (in a tangent frame of the face); the singular values are replaced by
                 model.target(sigma); orientation kept (no reflections)
    global step  one sparse linear solve with the cotangent Laplacian of the target (factorised once)

    E(u) = 1/2 sum_edges cot_ij || (u_i - u_j) - L_f (x_i - x_j) ||^2,   non-increasing at every step.

Outputs: layout u, director theta per face (in the layout, mod pi), forward stretches (lam_par, lam_perp), the
fit error, and rest forms for the forward simulation.

Credits: L. Liu, L. Zhang, Y. Xu, C. Gotsman, S. J. Gortler, "A local/global approach to mesh parameterization",
SGP 2008. For nematic sheets: H. Aharoni, Y. Xia, X. Zhang, R. D. Kamien, S. Yang, PNAS 115, 7206 (2018).
Ported from LCE_inverse_design/inverse_mapping.py (itself rewritten from this repository's first local_global.py).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from ..actuation.base import ActuationModel, Isometric

_NEXT = [1, 2, 0]
_PREV = [2, 0, 1]


class LocalGlobal:
    def __init__(self, v, f, model: ActuationModel = None, u0=None, pinned=None, pinned_pos=None):
        """
        v, f        target triangle mesh (N,3), (M,3)
        model       ActuationModel (default Isometric = ARAP)
        u0          initial layout (N,2). Default: projection on the best-fit plane. Use
                    idsurf.flatten.flatten_geometric for a better start (LSCM, harmonic, ARAP).
        pinned      vertices fixed in the layout (default: the one closest to the centroid)
        """
        self.v = np.asarray(v, float)
        self.f = np.asarray(f, int)
        self.n, self.m = len(self.v), len(self.f)
        self.model = model if model is not None else Isometric()
        self._precompute()
        if u0 is None:
            c = self.v - self.v.mean(0)
            u0 = c @ np.linalg.svd(c, full_matrices=False)[2][:2].T
        self.u = np.array(u0, float)
        if np.sum(np.linalg.det(self.jacobian(self.u)) < 0) > self.m / 2:
            self.u[:, 0] *= -1.0
        self.history = []
        if pinned is None:
            pinned = [int(np.argmin(np.linalg.norm(self.u - self.u.mean(0), axis=1)))]
        self.set_pins(pinned, pinned_pos)

    # ------------------------------------------------------------------ precomputation
    def _precompute(self):
        f, n = self.f, self.n
        P3 = self.v[f]
        e01, e02 = P3[:, 1] - P3[:, 0], P3[:, 2] - P3[:, 0]
        nrm = np.cross(e01, e02)
        area2 = np.linalg.norm(nrm, axis=1)
        if np.any(area2 < 1e-14 * max(area2.max(), 1e-300)):
            raise ValueError("mesh contains degenerate triangles")
        n_hat = nrm / area2[:, None]
        e1 = e01 / np.linalg.norm(e01, axis=1, keepdims=True)
        e2 = np.cross(n_hat, e1)
        B = np.stack([e1, e2], axis=2)                               # (M,3,2) tangent frame
        P = np.einsum("fkc,fci->fki", P3 - P3[:, :1], B)             # (M,3,2) local 2D coordinates
        self.area = 0.5 * area2
        x, y = P[..., 0], P[..., 1]
        self.grad = np.stack([(y[:, _NEXT] - y[:, _PREV]) / area2[:, None],
                              (x[:, _PREV] - x[:, _NEXT]) / area2[:, None]], axis=2)
        u1, u2 = P[:, _NEXT] - P, P[:, _PREV] - P
        cot = np.sum(u1 * u2, -1) / np.abs(u1[..., 0] * u2[..., 1] - u1[..., 1] * u2[..., 0])
        c = cot[:, _PREV]                                            # weight of edge (k, k+1)
        self.c = c
        a, b = f, f[:, _NEXT]
        I = np.concatenate([a.ravel(), b.ravel(), a.ravel(), b.ravel()])
        J = np.concatenate([a.ravel(), b.ravel(), b.ravel(), a.ravel()])
        V = np.concatenate([c.ravel(), c.ravel(), -c.ravel(), -c.ravel()])
        self.K = sp.coo_matrix((V, (I, J)), shape=(n, n)).tocsr()
        self.q = c[..., None] * (P - P[:, _NEXT]) + c[:, _PREV][..., None] * (P - P[:, _PREV])
        self.edge_e = P - P[:, _NEXT]

    def set_pins(self, vertices, positions=None):
        """Pin vertices (at least one: removes the translation null space)."""
        vertices = np.atleast_1d(np.asarray(vertices, int))
        if vertices.size == 0:
            raise ValueError("pin at least one vertex")
        if positions is not None:
            self.u[vertices] = np.atleast_2d(positions)
        mask = np.zeros(self.n, bool)
        mask[vertices] = True
        self.pinned, self.free = np.flatnonzero(mask), np.flatnonzero(~mask)
        Kf = self.K[self.free]
        self._Kfc = Kf[:, self.pinned]
        self._lu = splu(Kf[:, self.free].tocsc())

    # ------------------------------------------------------------------ core
    def jacobian(self, u):
        """(M,2,2) map from each face's tangent frame to the layout."""
        return np.einsum("fki,fkj->fij", u[self.f], self.grad)

    def local_step(self, u=None):
        """Returns L (M,2,2), current singular values (M,2), U (M,2,2)."""
        J = self.jacobian(self.u if u is None else u)
        U, s, Vt = np.linalg.svd(J)
        d = np.sign(np.linalg.det(U) * np.linalg.det(Vt))
        d[d == 0] = 1.0
        U[:, :, 1] *= d[:, None]
        L = np.einsum("fij,fj,fjk->fik", U, self.model.target(s), Vt)
        return L, s, U

    def global_step(self, L):
        Lq = np.einsum("fij,fkj->fki", L, self.q)
        b = np.stack([np.bincount(self.f.ravel(), Lq[..., i].ravel(), self.n) for i in range(2)], 1)
        u = self.u.copy()
        u[self.free] = self._lu.solve(b[self.free] - self._Kfc @ self.u[self.pinned])
        return u

    def energy(self, L=None, u=None):
        u = self.u if u is None else u
        if L is None:
            L = self.local_step(u)[0]
        du = u[self.f] - u[self.f][:, _NEXT]
        r = du - np.einsum("fij,fkj->fki", L, self.edge_e)
        return 0.5 * np.sum(self.c * np.sum(r ** 2, -1))

    def solve(self, max_iter=200, tol=1e-9, verbose=False, callback=None):
        """Iterate until max |du| < tol * layout diameter. Energy per iteration in self.history.
        callback(it, energy, u) is called after every iteration; a truthy return stops the iteration."""
        scale = np.linalg.norm(np.ptp(self.u, axis=0))
        for it in range(max_iter):
            L, _, _ = self.local_step()
            self.history.append(self.energy(L=L))
            u_new = self.global_step(L)
            du = np.max(np.linalg.norm(u_new - self.u, axis=1))
            self.u = u_new
            if verbose and it % 10 == 0:
                print(f"iter {it:4d}  E = {self.history[-1]:.6e}  max|du| = {du:.2e}")
            if du < tol * scale:
                break
            if callback is not None and callback(it, self.history[-1], self.u):
                break
        return self.u

    # ------------------------------------------------------------------ outputs
    def singular_values(self):
        return self.local_step()[1]

    def fit_error(self):
        """Per-face max |sigma - target(sigma)| (0 = the actuation realises the face exactly)."""
        s = self.singular_values()
        return np.max(np.abs(s - self.model.target(s)), axis=1)

    def design(self):
        """Printing program. dict(u, f, theta (director in the layout, mod pi), lam_par, lam_perp, fit_error)."""
        _, s, U = self.local_step()
        i = self.model.director_axis
        theta = np.mod(np.arctan2(U[:, 1, i], U[:, 0, i]), np.pi)
        lam_par, lam_perp = self.model.stretches(self.model.target(s))
        return dict(u=self.u.copy(), f=self.f.copy(), theta=theta, lam_par=lam_par, lam_perp=lam_perp,
                    fit_error=np.max(np.abs(s - self.model.target(s)), axis=1))

    def target_metric(self):
        """Metric of the target surface in layout coordinates, (J J^T)^-1, per face."""
        J = self.jacobian(self.u)
        return np.linalg.inv(J @ np.swapaxes(J, 1, 2))
