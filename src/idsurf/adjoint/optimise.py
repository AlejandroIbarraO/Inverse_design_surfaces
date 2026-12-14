"""Tool 3: adjoint optimisation of a design against the forward simulation (Tool 2).

Design variables per face, on a FIXED flat layout u (usually from Tool 1):
    theta    director angle (free)
    s        stretch amplitude in (0, 1) -> (lam_par, lam_perp) through the actuation model's range
             LCE: lam = lam_min + (lam_max - lam_min) s,  lam_perp = lam^-nu
             pneumatic: lam_par = 1,  lam_t = lam_t_min + (lam_t_max - lam_t_min) s
    kappa    natural-curvature amplitude in (kappa_min, kappa_max), only when `kappa_range` is given (curvature
             modulation, e.g. the vertical channel offset of a pneumatic plate). Otherwise kappa is the model's
             fixed process constant (LCE).
Bounded variables are stored as logits (sigmoid), so L-BFGS-B works unconstrained on them.

Objective:
    J(p) = < |align(X*(p)) - v|^2 >_area  +  a_s R_s + a_theta R_theta + a_kappa R_kappa,    X*(p) = argmin_X E(X; p)
with R_* edge-based smoothness terms (R_theta = mean (1 - cos 2 dtheta), safe for a line field). The weights a_* are
RELATIVE: the regulariser is multiplied by the shape error of the initial design, so a_theta = 0.02 means "2 % of the
starting error per unit of roughness", whatever the length unit.

Gradient by the adjoint method: H mu = dJ/dX at equilibrium, then dJ/dp = d/dp [ -grad_X E(X*, p) . mu ] + dR/dp,
with H the exact sparse Hessian from Tool 2. One linear solve per evaluation.

The equilibrium is either warm-started from the previous one (fast, follows the branch of the target) or, with
ramp=N, recomputed along the actuation ramp from the flat sheet (the branch a real sheet reaches; slower, needed for
prestressed multistable designs).

Ported from the LCE project's inverse_adjoint.py.
"""
import numpy as np
import torch
from scipy.optimize import minimize
from scipy.sparse.linalg import splu

from ..actuation import LCEModel, PneumaticModel
from ..forward import KoiterModel, LocalAssembler, newton_solve, rigid_mask
from ..forward.ramp import ramp_rest

DT = torch.float64


def _logit(x):
    x = np.clip(x, 1e-4, 1 - 1e-4)
    return np.log(x / (1 - x))


def stretch_range(model):
    """(lo, hi) of the varying stretch of an actuation model."""
    if isinstance(model, LCEModel):
        return model.lam_min, model.lam_max
    if isinstance(model, PneumaticModel):
        return model.lam_t_min, model.lam_t_max
    raise TypeError("adjoint supports LCEModel and PneumaticModel")


def stretches_from_amplitude(model, s):
    """Torch map s in (0,1) -> (lam_par, lam_perp)."""
    lo, hi = stretch_range(model)
    x = lo + (hi - lo) * s
    if isinstance(model, LCEModel):
        return x, x ** (-model.nu)
    return torch.ones_like(x), x


def amplitude_from_stretches(model, lam_par, lam_perp):
    lo, hi = stretch_range(model)
    x = lam_par if isinstance(model, LCEModel) else lam_perp
    return (np.asarray(x, float) - lo) / max(hi - lo, 1e-12)


class _Stopped(Exception):
    """Raised inside L-BFGS-B when the run callback asks to stop."""


class AdjointDesigner:
    """design: dict with u, f, theta and lam_par / lam_perp (a Tool 1 design). target v (N,3) with the same vertex
    order. model: LCEModel or PneumaticModel. kappa_range: optimise kappa per face in this range; None keeps the
    model's kappa. fix_stretch: optimise theta (and kappa) only, e.g. after quantising to discrete levels."""

    def __init__(self, design, target, model, h=1.0, nu=0.3, kappa_range=None, fix_stretch=False, ramp=0,
                 ramp_sign=1, a_s=2.0, a_theta=0.02, a_kappa=1.0, newton_tol=1e-9, stop=None, device=None, reuse=0):
        self.u, self.f = np.asarray(design["u"], float), np.asarray(design["f"], int)
        self.v = np.asarray(target, float)
        self.model, self.kappa_range, self.fix_stretch = model, kappa_range, fix_stretch
        self.ramp, self.ramp_sign, self.tol = ramp, ramp_sign, newton_tol
        self.stop = stop                                                # callable: True ends run() at once
        self.reuse, self._cache = reuse, {}                             # Newton factorisation reuse (newton.solve)
        self.a_s, self.a_theta, self.a_kappa = a_s, a_theta, a_kappa
        self.km = KoiterModel(self.u, self.f, h=h, nu=nu)
        self.la = LocalAssembler(self.km, device=device)
        km, M = self.km, self.km.M
        self.M = M
        self.nu_b = getattr(model, "nu", None)
        wv = np.bincount(self.f.ravel(), weights=np.repeat(km.area0.numpy() / 3, 3), minlength=km.N)
        self.W = torch.tensor(wv / wv.sum())
        self.V = torch.tensor(self.v)
        cen = self.u[self.f].mean(1)
        d = np.linalg.norm(cen[km.f1.numpy()] - cen[km.f2.numpy()], axis=1)
        we = 1.0 / d ** 2
        self.we = torch.tensor(we / we.sum())
        s0 = amplitude_from_stretches(model, design["lam_par"], design["lam_perp"])
        self.s_fixed = torch.tensor(np.clip(s0, 0, 1)) if fix_stretch else None
        k0 = design.get("kappa")                                          # start from the design's own kappa
        if k0 is None or np.ndim(k0) != 1 or len(k0) != M:               # (continue / coarse-to-fine), else model's
            k0 = model.natural_curvature_amplitude(M)
        parts = [] if fix_stretch else [_logit(s0)]
        parts.append(np.asarray(design["theta"], float))
        if kappa_range is not None:
            klo, khi = kappa_range
            parts.append(_logit((np.clip(k0, klo, khi) - klo) / max(khi - klo, 1e-12)))
        self.p0 = np.concatenate(parts)
        self.X = self.v.copy()
        self.reg_scale = None                                            # set from the first shape error
        self.history = []
        self.best = None

    # ------------------------------------------------------------------ parametrisation
    def unpack(self, p):
        p = torch.as_tensor(p, dtype=DT)
        M, i = self.M, 0
        if self.fix_stretch:
            s = self.s_fixed
        else:
            s, i = torch.sigmoid(p[:M]), M
        theta = p[i:i + M]
        i += M
        if self.kappa_range is not None:
            klo, khi = self.kappa_range
            kappa = klo + (khi - klo) * torch.sigmoid(p[i:i + M])
        else:
            kappa = torch.as_tensor(self.model.natural_curvature_amplitude(M), dtype=DT)
        lam_par, lam_perp = stretches_from_amplitude(self.model, s)
        return dict(s=s, theta=theta, kappa=kappa, lam_par=lam_par, lam_perp=lam_perp)

    def rest(self, d):
        return self.km.rest(d["theta"], d["lam_par"], d["lam_perp"], d["kappa"], nu_b=self.nu_b)

    # ------------------------------------------------------------------ pieces of J
    def align_error(self, X):
        """Area-weighted mean squared distance to the target after the best rigid motion (differentiable)."""
        W, V = self.W, self.V
        a = X - (W[:, None] * X).sum(0)
        b = V - (W[:, None] * V).sum(0)
        U, _, VT = torch.linalg.svd(a.T @ (W[:, None] * b))
        d = torch.sign(torch.linalg.det(U @ VT)).detach()
        Q = U @ torch.diag(torch.stack([torch.tensor(1.0, dtype=DT), torch.tensor(1.0, dtype=DT), d])) @ VT
        return (W * ((a @ Q - b) ** 2).sum(1)).sum()

    def regulariser(self, d):
        f1, f2, we = self.km.f1, self.km.f2, self.we
        r = self.a_theta * (we * (1 - torch.cos(2 * (d["theta"][f1] - d["theta"][f2])))).sum()
        if not self.fix_stretch:
            r = r + self.a_s * (we * (d["s"][f1] - d["s"][f2]) ** 2).sum()
        if self.kappa_range is not None:
            span = max(self.kappa_range[1] - self.kappa_range[0], 1e-12)
            r = r + self.a_kappa * (we * ((d["kappa"][f1] - d["kappa"][f2]) / span) ** 2).sum()
        return r

    def equilibrium(self, d):
        """Equilibrium for the (detached) design d: warm start, or the ramp from flat."""
        dd = {k: v.detach().numpy() for k, v in d.items()}
        nk = dict(tol=self.tol, stop=self.stop, reuse=self.reuse, cache=self._cache)
        if self.ramp:
            X = self.km.flat(1e-4, self.ramp_sign)
            for s in np.linspace(1.0 / self.ramp, 1.0, self.ramp):
                R = ramp_rest(self.km, dd["theta"], dd["lam_par"], dd["lam_perp"], dd["kappa"], s, self.nu_b)
                X, info = newton_solve(self.la, R, X, maxit=150, **nk)
                if info.get("stopped"):
                    break
            return X, info
        R = self.km.rest(dd["theta"], dd["lam_par"], dd["lam_perp"], dd["kappa"], nu_b=self.nu_b)
        X, info = newton_solve(self.la, R, self.X, maxit=100, **nk)
        if not info["converged"] and not info.get("stopped"):           # fall back to a start from the target
            X, info = newton_solve(self.la, R, self.v, maxit=150, **nk)
        return X, info

    # ------------------------------------------------------------------ J and dJ/dp
    def objective(self, p):
        pt = torch.tensor(p, dtype=DT, requires_grad=True)
        d = self.unpack(pt)
        R = self.rest(d)
        X, info = self.equilibrium(d)
        if info.get("stopped"):
            raise _Stopped
        self.X = X
        Xt = torch.tensor(X, requires_grad=True)
        Jd = self.align_error(Xt)
        gX, = torch.autograd.grad(Jd, Xt)
        fi = np.nonzero(rigid_mask(self.u).ravel())[0]
        _, H = self.la.grad_hess(X, {k: w.detach() for k, w in R.items()})
        mu = np.zeros(3 * self.km.N)
        mu[fi] = splu(H[fi][:, fi].tocsc()).solve(gX.numpy().ravel()[fi])
        Xe = torch.tensor(X, requires_grad=True)
        gE, = torch.autograd.grad(self.km.energy(Xe, R), Xe, create_graph=True)
        if self.reg_scale is None:
            self.reg_scale = max(Jd.item(), 1e-30)
        Jr = self.reg_scale * self.regulariser(d)
        gp, = torch.autograd.grad(-(gE.ravel() * torch.tensor(mu)).sum() + Jr, pt)
        J = Jd.item() + Jr.item()
        rec = dict(J=J, rms=float(np.sqrt(Jd.item())), reg=Jr.item(), newton_it=info["it"],
                   converged=bool(info["converged"]))
        self.history.append(rec)
        if self.best is None or J < self.best[0]:
            self.best = (J, np.array(p, float), X.copy())
        return J, gp.numpy()

    def run(self, iters=100, verbose=False, callback=None):
        """L-BFGS-B from the initial design. callback(record, X) is called after every evaluation (record: an entry
        of self.history, X: its equilibrium); a truthy return stops the optimisation, and the best design so far is
        returned with res = None (also when the `stop` callable fires inside a Newton solve). Returns the best design (dict) and the scipy result."""
        def fun(p):
            J, g = self.objective(p)
            r = self.history[-1]
            if verbose:
                print(f"eval {len(self.history):4d}  J {J:.6g}  rms {r['rms']:.4g}  newton {r['newton_it']}")
            if callback is not None and callback(r, self.X):
                raise _Stopped
            return J, g
        try:
            res = minimize(fun, self.p0, jac=True, method="L-BFGS-B",
                           options=dict(maxiter=iters, maxfun=int(1.3 * iters)))
        except _Stopped:
            res = None
        return self.design(), res

    def design(self, p=None):
        """Design dict at p (default: best so far): u, f, theta (mod pi), lam_par, lam_perp, kappa, X (equilibrium),
        rms (distance to target)."""
        if p is None:
            J, p, X = self.best if self.best is not None else (None, self.p0, self.X)
        else:
            X = self.X
        d = {k: v.detach().numpy() for k, v in self.unpack(p).items()}
        rms = float(np.sqrt(self.align_error(torch.tensor(X)).item()))
        return dict(u=self.u, f=self.f, theta=np.mod(d["theta"], np.pi), lam_par=d["lam_par"],
                    lam_perp=d["lam_perp"], kappa=d["kappa"], X=X, rms=rms)


def quantise_design(design, model):
    """Snap lam_par of an LCE design to the model's discrete levels (LCEModel.levels). Returns a new design; follow with
    AdjointDesigner(..., fix_stretch=True) to re-optimise the director for the quantised stretches."""
    if not isinstance(model, LCEModel) or model.levels is None:
        raise ValueError("needs an LCEModel with levels")
    k, lam = model.quantise(design["lam_par"])
    out = dict(design)
    out.update(lam_par=lam, lam_perp=lam ** (-model.nu), level=k)
    return out
