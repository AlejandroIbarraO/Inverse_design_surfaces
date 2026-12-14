"""Actuation path from flat, multi-start equilibria, and shape comparison.

Programmed sheets are often multistable, and a design relaxed from the target can sit on a branch the real sheet never
reaches. The physical answer is the equilibrium reached by ramping the actuation from the flat sheet:
lam_par: 1 -> lam_par, lam_perp: 1 -> lam_perp, kappa: 0 -> kappa (for pneumatic plates: pressure 0 -> P).
"""
import numpy as np

from . import newton


def ramp_rest(km, theta, lam_par, lam_perp, kappa, s, nu_b=None):
    """Rest forms at fraction s in [0, 1] of the actuation (linear in the stretches and in kappa)."""
    lp = 1.0 + s * (np.asarray(lam_par, float) - 1.0)
    lt = 1.0 + s * (np.asarray(lam_perp, float) - 1.0)
    return km.rest(theta, lp, lt, s * np.asarray(kappa, float), nu_b=nu_b)


def solve_ramp(km, assembler, theta, lam_par, lam_perp, kappa=0.0, n_steps=12, sign=1, bump=1e-4, nu_b=None,
               maxit=150, tol=1e-9, verbose=False, callback=None, stop=None, reuse=0):
    """Equilibrium reached by ramping the actuation from the flat sheet in n_steps Newton solves. sign picks the
    side of the initial tiny dome (+1 / -1). callback(s, X, info) is called after every step; a truthy return stops
    the ramp there. stop: callable checked inside every Newton solve; reuse: see newton.solve (the factorisation is carried
    from one ramp step to the next). Returns X (N,3) and the info of the last step (info["s"]: the fraction reached)."""
    X = km.flat(bump, sign)
    info, cache = {}, {}
    for s in np.linspace(1.0 / n_steps, 1.0, n_steps):
        R = ramp_rest(km, theta, lam_par, lam_perp, kappa, s, nu_b)
        X, info = newton.solve(assembler, R, X, maxit=maxit, tol=tol, stop=stop, reuse=reuse, cache=cache)
        info["s"] = float(s)
        if info.get("stopped"):
            break
        if verbose:
            print(f"ramp s={s:.3f}  E={info['E']:.6g}  |g|={info['gmax']:.1e}  it={info['it']}")
        if callback is not None and callback(float(s), X, info):
            break
    return X, info


def multistart(km, assembler, theta, lam_par, lam_perp, kappa=0.0, target=None, n_steps=12, nu_b=None, maxit=150):
    """Equilibria from several starts: the ramp from flat with the dome up and down, and, when a target (N,3) is
    given, Newton from the target and from its mirror image. Returns dict label -> (X, info), plus 'best' (lowest
    converged energy) and 'ramp' (lower-energy ramp)."""
    out = {}
    for lab, sg in (("ramp+", 1), ("ramp-", -1)):
        out[lab] = solve_ramp(km, assembler, theta, lam_par, lam_perp, kappa, n_steps, sg, nu_b=nu_b, maxit=maxit)
    if target is not None:
        R = km.rest(theta, lam_par, lam_perp, kappa, nu_b=nu_b)
        for lab, X0 in (("target+", target), ("target-", np.asarray(target) * [1, 1, -1])):
            out[lab] = newton.solve(assembler, R, X0, maxit=maxit)
    conv = [k for k, (_, i) in out.items() if i.get("converged")] or list(out)
    best = min(conv, key=lambda k: out[k][1]["E"])
    ramp = min(("ramp+", "ramp-"), key=lambda k: out[k][1]["E"])
    return dict(out, best=best, ramp=ramp)


def align(X, Y, weights=None):
    """Rigidly align X (N,3) onto Y (N,3) (rotation + translation, no reflection, weighted). Returns aligned X."""
    w = np.ones(len(X)) if weights is None else np.asarray(weights, float)
    w = w / w.sum()
    cx, cy = w @ X, w @ Y
    a, b = X - cx, Y - cy
    U, _, Vt = np.linalg.svd(a.T @ (w[:, None] * b))
    D = np.eye(3)
    D[2, 2] = np.sign(np.linalg.det(U @ Vt))
    return a @ (U @ D @ Vt) + cy


def shape_error(X, target, weights=None):
    """Distance per vertex after rigid alignment: dict(mean, rms, max, per_vertex)."""
    e = np.linalg.norm(align(X, target, weights) - target, axis=1)
    w = np.ones(len(e)) if weights is None else np.asarray(weights, float)
    w = w / w.sum()
    return dict(mean=float(e.mean()), rms=float(np.sqrt(w @ e ** 2)), max=float(e.max()), per_vertex=e)
