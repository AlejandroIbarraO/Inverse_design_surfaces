"""The three tools as jobs for the GUI worker: plain functions of (ctx, inputs) that report progress and honour stop
requests. No polyscope here, so they are tested like the rest of the library.
"""
import time

import numpy as np

from ..flatten import flatten_geometric, LocalGlobal
from ..geometry import gaussian_curvature_brioschi
from ..forward import KoiterModel, LocalAssembler, newton_solve, solve_ramp, shape_error


class _Throttle:
    """True at most every `dt` seconds (keeps the event queue small for fast loops)."""

    def __init__(self, dt=0.1):
        self.dt, self.t = dt, 0.0

    def __call__(self):
        now = time.time()
        if now - self.t >= self.dt:
            self.t = now
            return True
        return False


# ----------------------------------------------------------------------------- Tool 1
def run_flatten(ctx, v, f, model, init="arap", max_iter=300, tol=1e-9):
    """Geometric flattening, then local-global. Result: design (dict), u0, history, K_brioschi (per face)."""
    ctx.report(stage=f"geometric flattening ({init})")
    u0 = flatten_geometric(v, f, method=init)
    ctx.report(stage="local-global", u=u0.copy(), it=0, energy=None)
    lg = LocalGlobal(v, f, model=model, u0=u0)
    tick = _Throttle()

    def cb(it, energy, u):
        if tick():
            ctx.report(stage="local-global", it=it + 1, energy=float(energy), u=u.copy(),
                       fraction=(it + 1) / max_iter)
        return ctx.stop_requested

    lg.solve(max_iter=max_iter, tol=tol, callback=cb)
    d = lg.design()
    try:
        K = gaussian_curvature_brioschi(d["u"], d["f"], d["theta"], d["lam_par"], d["lam_perp"])
    except Exception:                                                # noisy on tiny or degenerate meshes
        K = np.full(len(f), np.nan)
    return dict(design=d, u0=u0, history=list(lg.history), K_brioschi=K, stopped=ctx.stop_requested)


# ----------------------------------------------------------------------------- Tool 2
def _kappa_of(design, model):
    k = design.get("kappa")
    if k is not None:
        return np.asarray(k, float)
    return model.natural_curvature_amplitude(len(design["f"]))


def run_forward(ctx, design, model, target=None, h=1.0, nu=0.3, n_steps=12, sign=1, multistart=False, reuse=0):
    """Equilibrium of `design` reached by ramping the actuation from flat, keeping every ramp step (for the ramp
    slider). With multistart: the ramp with the dome up and down, and Newton from the target and its mirror.
    Result: frames [(s, X)], X, info, error (shape_error dict or None), branches {label: dict(X, E, converged,
    mean)}, chosen (label of X)."""
    km = KoiterModel(design["u"], design["f"], h=h, nu=nu)
    la = LocalAssembler(km)
    theta, lp, lt = design["theta"], design["lam_par"], design["lam_perp"]
    kappa = _kappa_of(design, model)
    nu_b = getattr(model, "nu", None)
    stop = lambda: ctx.stop_requested                               # noqa: E731
    err = (lambda X: shape_error(X, target)) if target is not None and len(target) == km.N else (lambda X: None)

    def ramp(sg, keep):
        frames = [(0.0, km.flat(1e-4, sg))]

        def cb(s, X, info):
            if keep:
                frames.append((s, X.copy()))
                ctx.report(stage=f"ramp {'+' if sg > 0 else '-'}", s=s, X=X.copy(), fraction=s,
                           E=info.get("E"), converged=info.get("converged"))
            return ctx.stop_requested

        X, info = solve_ramp(km, la, theta, lp, lt, kappa, n_steps, sg, nu_b=nu_b, callback=cb, stop=stop,
                             reuse=reuse)
        return X, info, frames

    branches = {}
    X, info, frames = ramp(sign, True)
    lab = "ramp+" if sign > 0 else "ramp-"
    branches[lab] = dict(X=X, E=info.get("E"), converged=bool(info.get("converged")), frames=frames)
    if multistart and not ctx.stop_requested:
        other = "ramp-" if sign > 0 else "ramp+"
        ctx.report(stage=f"multistart: {other}")
        Xo, io, fo = ramp(-sign, False)
        branches[other] = dict(X=Xo, E=io.get("E"), converged=bool(io.get("converged")), frames=fo)
        if target is not None and len(target) == km.N:
            R = km.rest(theta, lp, lt, kappa, nu_b=nu_b)
            for lab2, X0 in (("target+", target), ("target-", np.asarray(target) * [1, 1, -1])):
                if ctx.stop_requested:
                    break
                ctx.report(stage=f"multistart: {lab2}")
                Xt, it = newton_solve(la, R, X0, maxit=150, stop=stop, reuse=reuse)
                branches[lab2] = dict(X=Xt, E=it.get("E"), converged=bool(it.get("converged")), frames=None)
    for b in branches.values():
        e = err(b["X"])
        b["mean"] = None if e is None else e["mean"]
    return dict(frames=frames, X=X, info=info, error=err(X), branches=branches, chosen=lab,
                stopped=ctx.stop_requested)


# ----------------------------------------------------------------------------- Tool 3
def run_adjoint(ctx, design, target, model, h=1.0, nu=0.3, iters=40, kappa_range=None, fix_stretch=False, ramp=0,
                a_s=2.0, a_theta=0.02, a_kappa=1.0, quantise=False, reuse=0):
    """Adjoint correction of `design` towards `target`. quantise: snap lam to the LCE levels first and re-optimise
    the director only. Result: design (best), history, error (shape_error of the best equilibrium)."""
    from ..adjoint import AdjointDesigner, quantise_design
    if quantise:
        ctx.report(stage="quantising to levels")
        design = quantise_design(design, model)
        fix_stretch = True
    ctx.report(stage="first equilibrium")
    ad = AdjointDesigner(design, target, model, h=h, nu=nu, kappa_range=kappa_range, fix_stretch=fix_stretch,
                         ramp=ramp, a_s=a_s, a_theta=a_theta, a_kappa=a_kappa,
                         stop=lambda: ctx.stop_requested, reuse=reuse)

    def cb(rec, X):
        n = len(ad.history)
        ctx.report(stage=f"evaluation {n}", record=dict(rec), X=np.array(X, float),
                   fraction=min(n / max(1.3 * iters, 1), 1.0))
        return ctx.stop_requested

    best, res = ad.run(iters=iters, callback=cb)
    if quantise and "level" in design:
        best["level"] = design["level"]
    return dict(design=best, history=list(ad.history), error=shape_error(best["X"], target),
                message=None if res is None else str(res.message), stopped=res is None or ctx.stop_requested)
