"""Tool 2: discrete Saint-Venant-Kirchhoff / Koiter plate with programmed rest forms, written in PyTorch so that the
energy is differentiable in the shape X and in the design (director, stretches, natural curvature).

    E = int [ h/8 || a - a_bar ||^2_C  +  h^3/24 || b - b_bar ||^2_C ] dA_bar

    a_bar = lam_par^2 n n^T + lam_perp^2 t t^T                 rest metric (flat coordinates u)
    b_bar = kappa (c_n lam_par^2 n n^T + c_t lam_perp^2 t t^T)  natural curvature
            LCE: (c_n, c_t) = (1, -nu_b); pneumatic (channel offset): (0, 1), the curl is across the channels
    C     = isotropic plane-stress elasticity (Y, nu), written with a_bar^-1 so the invariants are intrinsic

Membrane: Saint-Venant-Kirchhoff on constant-strain triangles. Bending: discrete second fundamental form of
Grinspun et al. (2006) / Chen et al. (2018) from signed dihedral angles,
    II_f = sum_i theta_i hbar_i g_i g_i^T    (g_i reference gradient of barycentric i, hbar_i rest altitude),
with the dihedral angles of boundary edges eliminated (they minimise the face energy in closed form).
kappa > 0: the -z side of the flat sheet (the first printed layer) is concave.

Credits: E. Grinspun, Y. Gingold, J. Reisman, D. Zorin, Eurographics 2006; H.-Y. Chen, A. Sastry, W. van Rees,
E. Vouga, ACM TOG 37(4) 2018; W. T. Koiter 1966. Ported from the LCE project (koiter_torch.py, natural_curvature.py).
"""
import numpy as np
import scipy.sparse as sp
import torch
from torch.func import grad as fgrad, jacrev, vmap

DTYPE = torch.float64


def edge_topology(F):
    """Interior edges with their two faces: E (k,2) vertex ids (oriented as in face 1), f1, f2, o1, o2 (opposite
    vertices), l1, l2 (local index of the edge in each face = index of the opposite vertex)."""
    F = np.asarray(F, int)
    M = len(F)
    loc = np.arange(3)
    a = F[:, (loc + 1) % 3].ravel()
    b = F[:, (loc + 2) % 3].ravel()
    fid, lid = np.repeat(np.arange(M), 3), np.tile(loc, M)
    key = np.minimum(a, b).astype(np.int64) * (F.max() + 1) + np.maximum(a, b)
    order = np.argsort(key, kind="stable")
    ks = key[order]
    same = np.nonzero(ks[1:] == ks[:-1])[0]
    i1, i2 = order[same], order[same + 1]
    f1, f2, l1, l2 = fid[i1], fid[i2], lid[i1], lid[i2]
    return np.c_[a[i1], b[i1]], f1, f2, F[f1, l1], F[f2, l2], l1, l2


def _t(x):
    return x if torch.is_tensor(x) else torch.as_tensor(np.asarray(x, float), dtype=DTYPE)


class KoiterModel:
    """Energy of a flat-programmed sheet. u (N,2) flat layout, F (M,3) faces, h thickness, Y Young's modulus
    (sets the scale only), nu Poisson ratio."""

    def __init__(self, u, F, h=1.0, Y=1.0, nu=0.3):
        u = np.asarray(u, float)[:, :2]
        F = np.asarray(F, int)
        self.N, self.M, self.h, self.Y, self.nu = len(u), len(F), h, Y, nu
        P = u[F]
        x, y = P[..., 0], P[..., 1]
        det = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
        k1, k2 = [1, 2, 0], [2, 0, 1]
        gx = (y[:, k1] - y[:, k2]) / det[:, None]
        gy = (x[:, k2] - x[:, k1]) / det[:, None]
        self.u = u
        self.gk = _t(np.stack([gx, gy], -1))                       # (M,3,2) gradients of barycentrics
        self.area0 = _t(0.5 * np.abs(det))
        self.F = torch.as_tensor(F)
        E, f1, f2, o1, o2, l1, l2 = edge_topology(F)
        self.E, self.o1, self.o2 = (torch.as_tensor(t) for t in (E, o1, o2))
        self.f1, self.f2, self.l1, self.l2 = (torch.as_tensor(t) for t in (f1, f2, l1, l2))
        free = np.ones((self.M, 3), bool)
        free[f1, l1] = False
        free[f2, l2] = False
        self.m = _t(free.astype(float))                              # 1 = boundary edge (angle eliminated)
        self.lam_l = Y * nu / (1 - nu ** 2)
        self.mu = Y / (2 * (1 + nu))
        self.Db = Y * h ** 3 / (12 * (1 - nu ** 2))
        self.barrier = None   # optional (j0, k): adds area h k relu(j0 - J)^3, stops triangles collapsing
        self.ortho = None     # optional orthotropic stiffness, see set_orthotropic

    def set_orthotropic(self, A, D):
        """Orthotropic sheet in the frame of the director: A = (A_nn, A_tt, A_nt, A_s) membrane stiffness [force/length]
        and D = (D_nn, D_tt, D_nt, D_s) bending stiffness [force x length], scalars or (M,) arrays; n along the director
        (along the channels), t across it. Energy densities per rest area, with E and X = b - b_bar in the
        g-orthonormal frame (n / lam_par, t / lam_perp):
            membrane  1/2 (A_nn E_nn^2 + A_tt E_tt^2 + 2 A_nt E_nn E_tt + 4 A_s E_nt^2),  E = (C - g) / 2
            bending   1/2 (D_nn X_nn^2 + D_tt X_tt^2 + 2 D_nt X_nn X_tt + 4 D_s X_nt^2)
        The isotropic sheet is A_nn = A_tt = h (lam + 2 mu), A_nt = h lam, A_s = h mu and D_nn = D_tt = Db,
        D_nt = nu Db, D_s = (1 - nu) Db / 2 (see isotropic_coeffs). None restores the isotropic model."""
        if A is None:
            self.ortho = None
            return
        ones = torch.ones(self.M, dtype=DTYPE)
        self.ortho = (torch.stack([_t(a) * ones for a in A], -1), torch.stack([_t(d) * ones for d in D], -1))

    def isotropic_coeffs(self):
        """(A, D) tuples of the isotropic sheet in the set_orthotropic convention."""
        h, lam, mu, Db, nu = self.h, self.lam_l, self.mu, self.Db, self.nu
        return (h * (lam + 2 * mu), h * (lam + 2 * mu), h * lam, h * mu), (Db, Db, nu * Db, 0.5 * (1 - nu) * Db)

    # ------------------------------------------------------------------ design -> rest forms
    def rest(self, theta, lam_par, lam_perp, kappa=0.0, nu_b=None):
        """Rest forms per face as a dict of tensors. All inputs scalar or (M,), numpy or torch (torch keeps the
        autograd graph for the adjoint). nu_b: shape of b_bar, either a number (LCE form, anticlastic ratio:
        c_n, c_t = 1, -nu_b; default the elastic nu) or a pair (c_n, c_t) of coefficients of n n and t t."""
        nu = self.nu
        nu_b = nu if nu_b is None else nu_b
        c_n, c_t = (1.0, -nu_b) if np.ndim(nu_b) == 0 else nu_b
        M = self.M
        th = _t(theta) * torch.ones(M, dtype=DTYPE)
        lp = _t(lam_par) * torch.ones(M, dtype=DTYPE)
        lt = _t(lam_perp) * torch.ones(M, dtype=DTYPE)
        k = _t(kappa) * torch.ones(M, dtype=DTYPE)
        n = torch.stack([torch.cos(th), torch.sin(th)], -1)
        t = torch.stack([-n[:, 1], n[:, 0]], -1)
        nn = n[:, :, None] * n[:, None, :]
        tt = t[:, :, None] * t[:, None, :]
        a1, a2 = (lp ** 2)[:, None, None], (lt ** 2)[:, None, None]
        g = a1 * nn + a2 * tt
        gi = nn / a1 + tt / a2
        b = k[:, None, None] * (c_n * a1 * nn + c_t * a2 * tt)
        areas = self.area0 * lp * lt
        gk = self.gk
        hk = 1.0 / torch.sqrt(torch.einsum("fki,fij,fkj->fk", gk, gi, gk))
        Pm = hk[:, :, None, None] * gk[:, :, :, None] * gk[:, :, None, :]
        w = areas * self.Db
        gP = torch.einsum("fij,fkjl->fkil", gi, Pm)
        gb = gi @ b
        trP = gP.diagonal(dim1=2, dim2=3).sum(-1)
        trb = gb.diagonal(dim1=1, dim2=2).sum(-1)
        Hm = nu * trP[:, :, None] * trP[:, None, :] + (1 - nu) * torch.einsum("fkij,flji->fkl", gP, gP)
        r = -(nu * trP * trb[:, None] + (1 - nu) * torch.einsum("fkij,fji->fk", gP, gb))
        c0 = nu * trb ** 2 + (1 - nu) * torch.einsum("fij,fji->f", gb, gb)
        H, r, c0 = w[:, None, None] * Hm, w[:, None] * r, 0.5 * w * c0
        en, et = n / lp[:, None], t / lt[:, None]                    # g-orthonormal frame
        Am = None
        if self.ortho is not None:
            Am, Dm = self.ortho
            Pf, bf = _frame(Pm, en, et), _frame(b[:, None], en, et)[:, 0]
            Hm = _qform(Dm[:, None, None, :], Pf[:, :, None], Pf[:, None, :])
            r = -_qform(Dm[:, None, :], Pf, bf[:, None])
            c0 = _qform(Dm, bf, bf)
            H, r, c0 = areas[:, None, None] * Hm, areas[:, None] * r, 0.5 * areas * c0
        m = self.m
        Hfree = m[:, :, None] * H * m[:, None, :] + torch.eye(3, dtype=DTYPE)[None] * (1 - m)[:, None, :]
        R = dict(g=g, gi=gi, b=b, areas=areas, H=H, r=r, c0=c0, Hfree=Hfree, P=Pm, en=en, et=et)
        if Am is not None:
            R["Am"] = Am
        return R

    def rest_from_model(self, model, theta, lam_par, lam_perp, kappa=None):
        """Rest forms for an idsurf ActuationModel (kappa defaults to the model's)."""
        k = model.natural_curvature_amplitude(self.M) if kappa is None else kappa
        from ..actuation.base import curvature_coeffs
        nu_b = curvature_coeffs(model)
        return self.rest(theta, lam_par, lam_perp, k, nu_b=nu_b)

    # ------------------------------------------------------------------ energy
    def dihedral(self, X):
        xa, xb, x1, x2 = X[self.E[:, 0]], X[self.E[:, 1]], X[self.o1], X[self.o2]
        e = xb - xa
        eh = e / e.norm(dim=1, keepdim=True)
        N1 = torch.cross(e, x1 - xa, dim=1)
        N2 = torch.cross(x2 - xa, e, dim=1)
        n1 = N1 / N1.norm(dim=1, keepdim=True)
        n2 = N2 / N2.norm(dim=1, keepdim=True)
        return torch.atan2((torch.cross(n1, n2, dim=1) * eh).sum(1), (n1 * n2).sum(1))

    def face_angles(self, X, R):
        th = self.dihedral(X)
        T = torch.zeros(self.M, 3, dtype=DTYPE)
        T = T.index_put((self.f1, self.l1), th).index_put((self.f2, self.l2), th)
        m = self.m
        rhs = -m * (R["r"] + torch.einsum("fkl,fl->fk", R["H"], T))
        return T + torch.linalg.solve(R["Hfree"], rhs[..., None])[..., 0] * m

    def membrane_energy(self, X, R):
        Fm = torch.einsum("fki,fkj->fji", self.gk, X[self.F])
        C = Fm.transpose(1, 2) @ Fm
        if R.get("Am") is not None:
            Ef = _frame(0.5 * (C - R["g"])[:, None], R["en"], R["et"])[:, 0]
            Em = torch.sum(R["areas"] * 0.5 * _qform(R["Am"], Ef, Ef))
        else:
            GD = R["gi"] @ (C - R["g"])
            tr_eps = 0.5 * GD.diagonal(dim1=1, dim2=2).sum(-1)
            tr_GD2 = torch.einsum("fij,fji->f", GD, GD)
            Em = torch.sum(R["areas"] * 0.5 * self.h * (self.lam_l * tr_eps ** 2 + 0.5 * self.mu * tr_GD2))
        if self.barrier is not None:
            j0, kb = self.barrier
            dC = C[:, 0, 0] * C[:, 1, 1] - C[:, 0, 1] ** 2
            dg = R["g"][:, 0, 0] * R["g"][:, 1, 1] - R["g"][:, 0, 1] ** 2
            J = torch.sqrt(torch.clamp(dC / dg, min=0.0) + 1e-12)
            Em = Em + torch.sum(R["areas"] * self.h * kb * torch.clamp(j0 - J, min=0.0) ** 3)
        return Em

    def bending_energy(self, X, R):
        T = self.face_angles(X, R)
        return torch.sum(0.5 * torch.einsum("fk,fkl,fl->f", T, R["H"], T) + (R["r"] * T).sum(1) + R["c0"])

    def energy(self, X, R):
        X = _t(X)
        return self.membrane_energy(X, R) + self.bending_energy(X, R)

    def second_fundamental_form(self, X, R):
        return torch.einsum("fk,fkij->fij", self.face_angles(_t(X), R), R["P"])

    def flat(self, bump=0.0, sign=1):
        """Flat state X = (u, 0), with an optional small dome sign * bump * |u - c|^2 to break the up/down symmetry."""
        r2 = np.sum((self.u - self.u.mean(0)) ** 2, axis=1)
        return np.c_[self.u, sign * bump * r2]


# ---------------------------------------------------------------------- per-face form (exact sparse Hessian)
def _frame(X, en, et):
    """Components (nn, tt, nt) of 2x2 tensors X (M,K,2,2) in the frame (en, et) (M,2): (M,K,3)."""
    xn = torch.einsum("fi,fkij,fj->fk", en, X, en)
    xt = torch.einsum("fi,fkij,fj->fk", et, X, et)
    xs = torch.einsum("fi,fkij,fj->fk", en, X, et)
    return torch.stack([xn, xt, xs], -1)


def _qform(c, x, y):
    """Orthotropic bilinear form c = (c_nn, c_tt, c_nt, c_s) on frame components x, y = (nn, tt, nt)."""
    return (c[..., 0] * x[..., 0] * y[..., 0] + c[..., 1] * x[..., 1] * y[..., 1]
            + c[..., 2] * (x[..., 0] * y[..., 1] + x[..., 1] * y[..., 0]) + 4 * c[..., 3] * x[..., 2] * y[..., 2])


def _dihedral_local(xa, xb, x1, x2):
    e = xb - xa
    eh = e / e.norm()
    N1 = torch.linalg.cross(e, x1 - xa)
    N2 = torch.linalg.cross(x2 - xa, e)
    n1, n2 = N1 / N1.norm(), N2 / N2.norm()
    return torch.atan2(torch.dot(torch.linalg.cross(n1, n2), eh), torch.dot(n1, n2))


class LocalAssembler:
    """Energy, gradient and exact sparse Hessian of a KoiterModel, assembled from per-face 18x18 autodiff blocks
    (each face plus the three vertices across its edges)."""

    def __init__(self, km: KoiterModel):
        self.km = km
        opp = -np.ones((km.M, 3), int)
        f1, f2, l1, l2 = (t.numpy() for t in (km.f1, km.f2, km.l1, km.l2))
        opp[f1, l1] = km.o2.numpy()
        opp[f2, l2] = km.o1.numpy()
        S = np.c_[km.F.numpy(), opp]
        self.Sx = torch.as_tensor(np.where(S < 0, S[:, [0]], S))
        e_local = self._make_local()
        # reverse-over-reverse: torch.func.hessian (forward-over-reverse) gives NaN blocks under vmap with some torch
        # builds (seen with torch 2.14 on Python 3.10); this is exact and works everywhere
        self._e, self._g, self._h = vmap(e_local), vmap(fgrad(e_local)), vmap(jacrev(jacrev(e_local)))
        idx = (3 * self.Sx.numpy()[:, :, None] + np.arange(3)).reshape(km.M, 18)
        self.idx = idx
        self.rows = np.repeat(idx, 18, axis=1).ravel()
        self.cols = np.tile(idx, (1, 18)).ravel()

    def _make_local(self):
        km = self.km
        h, lam_l, mu = km.h, km.lam_l, km.mu

        ortho = km.ortho is not None

        def e_local(x6, gk, g, gi, area, H, r, c0, Hfree, m, en, et, Am):
            Fm = (gk[:, :, None] * x6[:3, None, :]).sum(0)
            C = Fm @ Fm.T
            if ortho:
                E = 0.5 * (C - g)
                Ef = torch.stack([en @ E @ en, et @ E @ et, en @ E @ et])
                Em = area * 0.5 * _qform(Am, Ef, Ef)
            else:
                GD = gi @ (C - g)
                tr_eps = 0.5 * torch.trace(GD)
                Em = area * 0.5 * h * (lam_l * tr_eps ** 2 + 0.5 * mu * torch.trace(GD @ GD))
            if km.barrier is not None:
                j0, kb = km.barrier
                J = torch.sqrt(torch.clamp(torch.det(C) / torch.det(g), min=0.0) + 1e-12)
                Em = Em + area * h * kb * torch.clamp(j0 - J, min=0.0) ** 3
            ths = []
            for k in range(3):
                a, b, o = x6[(k + 1) % 3], x6[(k + 2) % 3], x6[k]
                x2 = torch.where(m[k] > 0.5, a + b - o, x6[3 + k])
                ths.append(_dihedral_local(a, b, o, x2))
            T = torch.stack(ths) * (1 - m)
            T = T + torch.linalg.solve(Hfree, -m * (r + H @ T)) * m
            return Em + 0.5 * T @ H @ T + r @ T + c0

        return e_local

    def _args(self, R, detach=False):
        k = self.km
        Am = R.get("Am")
        if Am is None:
            Am = torch.zeros(k.M, 4, dtype=DTYPE)
        a = (k.gk, R["g"], R["gi"], R["areas"], R["H"], R["r"], R["c0"], R["Hfree"], k.m, R["en"], R["et"], Am)
        return tuple(t.detach() for t in a) if detach else a

    def energy(self, X, R):
        return self._e(_t(X)[self.Sx], *self._args(R)).sum()

    def grad_hess(self, X, R):
        """Gradient (3N,) and sparse Hessian (3N,3N) at X, as numpy / scipy."""
        Xs = _t(X).detach()[self.Sx]
        a = self._args(R, detach=True)
        n, M = 3 * self.km.N, self.km.M
        g = self._g(Xs, *a).reshape(M, 18).numpy()
        Hl = self._h(Xs, *a).reshape(M, 18 * 18).numpy()
        G = np.bincount(self.idx.ravel(), weights=g.ravel(), minlength=n)
        H = sp.coo_matrix((Hl.ravel(), (self.rows, self.cols)), shape=(n, n)).tocsc()
        return G, H
