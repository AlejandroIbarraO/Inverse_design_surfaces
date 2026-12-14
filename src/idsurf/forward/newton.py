"""Static equilibrium of a KoiterModel by Newton's method with the exact sparse Hessian (LocalAssembler).

Rigid motions are removed by fixing 6 coordinates (vertex a: x, y, z; vertex b: y, z; vertex c: z). Indefinite
Hessians are shifted (H + s I) until the step is a descent direction; backtracking (Armijo) line search.
"""
import numpy as np
import scipy.sparse as sp
import torch
from scipy.sparse.linalg import splu


def rigid_mask(u):
    """(N,3) boolean mask of FREE coordinates: 6 coordinates on 3 well-spread vertices are fixed."""
    u = np.asarray(u)[:, :2]
    c = u.mean(0)
    a = int(np.argmin(np.linalg.norm(u - c, axis=1)))
    b = int(np.argmax(np.linalg.norm(u - u[a], axis=1)))
    w, q = u[b] - u[a], u - u[a]
    d = np.abs(w[0] * q[:, 1] - w[1] * q[:, 0])
    cc = int(np.argmax(d))
    fix = np.zeros((len(u), 3), bool)
    fix[a] = True
    fix[b, 1:] = True
    fix[cc, 2] = True
    return ~fix


SLOW = 0.5                                        # refresh the Hessian when |g| falls by less than this


def _factorise(Hf, g, d0):
    """LU of Hf + s I with the smallest shift s that gives a descent direction for g. Returns (lu, s, d) or
    (None, s, None) when no shift works."""
    I = sp.identity(Hf.shape[0], format="csc")
    s = 0.0
    for _ in range(60):                           # shift until descent; bounded (an unbounded loop hung CI)
        try:
            lu = splu((Hf + s * I).tocsc())
            d = -lu.solve(g)
            if np.all(np.isfinite(d)) and g @ d < -1e-12 * np.linalg.norm(g) * np.linalg.norm(d):
                return lu, s, d
        except RuntimeError:
            pass
        s = max(2 * s, 1e-6 * d0)
    return None, s, None


def solve(assembler, R, X0, free=None, tol=1e-9, maxit=60, verbose=False, stop=None, reuse=0, cache=None):
    """Newton from X0 (N,3). Returns X (N,3) and info dict(it, E, gmax, shift, converged, hessians).

    stop: optional callable checked before every iteration; when it returns True the solve ends there with
    info["stopped"] = True.
    reuse: 0 = full Newton (a new Hessian every iteration). k > 0 = modified Newton: the factorised Hessian is kept for
    up to k iterations, and each of those costs only a gradient (about 15x cheaper). It is refreshed as soon as the
    step is not a descent direction, the line search has to shorten the step, or the gradient falls by less than
    half. Convergence is tested on the true gradient with the same tolerance, so the equilibrium is the same; only
    the path to it changes. cache: dict kept by the caller to carry the factorisation over to the next solve (for
    example the next ramp step); it must belong to the same assembler and free set."""
    R = {k: v.detach() for k, v in R.items()}
    X = np.array(X0, float)
    free = rigid_mask(assembler.km.u) if free is None else free
    fi = np.nonzero(free.ravel())[0]
    E = lambda Y: assembler.energy(torch.as_tensor(Y), R).item()
    e = E(X)
    info = dict(it=0, shift=0.0, hessians=0)
    gn, gn_prev = np.inf, np.inf
    cache = {} if cache is None else cache
    lu, age, refresh = (cache.get("lu"), cache.get("age", 0), False) if reuse > 0 else (None, 0, True)
    for it in range(maxit):
        if stop is not None and stop():
            info["stopped"] = True
            break
        fresh = refresh or lu is None or age >= reuse
        if fresh:
            G, H = assembler.grad_hess(X, R)
        else:
            G = assembler.grad(X, R)
        g = G[fi]
        gn = float(np.abs(g).max())
        if verbose:
            print(f"  newton {it:3d}  E {e:.10g}  |g| {gn:.2e}  {'H' if fresh else 'reuse'}")
        if gn < tol:
            break
        if not np.all(np.isfinite(g)):
            info.update(failed="non-finite gradient")
            break
        d = None
        if not fresh:                             # try the kept factorisation first
            d = -lu.solve(g)
            if not (np.all(np.isfinite(d)) and g @ d < -1e-12 * np.linalg.norm(g) * np.linalg.norm(d)) \
                    or gn > SLOW * gn_prev:
                d = None                          # not a descent direction, or too slow: new Hessian
                H = assembler.grad_hess(X, R)[1]
                fresh = True
        if fresh:
            Hf = H[fi][:, fi]
            d0 = abs(Hf.diagonal().mean())
            d0 = d0 if np.isfinite(d0) and d0 > 0 else 1.0
            lu, s, d = _factorise(Hf, g, d0)
            info["hessians"] += 1
            info["shift"] = max(info["shift"], s)
            age = 0
            if d is None:                         # fall back to steepest descent
                d = -g / max(d0, 1e-300)
        t, Xn = 1.0, X.copy()
        while t > 1e-10:
            Xn.ravel()[fi] = X.ravel()[fi] + t * d
            en = E(Xn)
            if en <= e + 1e-4 * t * (g @ d):
                break
            t *= 0.5
        refresh = reuse <= 0 or t < 1.0
        X, e, gn_prev = Xn.copy(), en, gn
        age += 1
        info["it"] = it + 1
    if reuse > 0:
        cache.update(lu=lu, age=age)
    info.update(E=e, gmax=gn, converged=gn < tol)
    return X, info
