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


def solve(assembler, R, X0, free=None, tol=1e-9, maxit=60, verbose=False, stop=None):
    """Newton from X0 (N,3). stop: optional callable checked before every iteration; when it returns True the
    solve ends there with info["stopped"] = True. Returns X (N,3) and info dict(it, E, gmax, shift, converged)."""
    R = {k: v.detach() for k, v in R.items()}
    X = np.array(X0, float)
    free = rigid_mask(assembler.km.u) if free is None else free
    fi = np.nonzero(free.ravel())[0]
    E = lambda Y: assembler.energy(torch.as_tensor(Y), R).item()
    e = E(X)
    info = dict(it=0, shift=0.0)
    gn = np.inf
    for it in range(maxit):
        if stop is not None and stop():
            info["stopped"] = True
            break
        G, H = assembler.grad_hess(X, R)
        g = G[fi]
        gn = float(np.abs(g).max())
        if verbose:
            print(f"  newton {it:3d}  E {e:.10g}  |g| {gn:.2e}")
        if gn < tol:
            break
        Hf = H[fi][:, fi]
        I = sp.identity(len(fi), format="csc")
        if not np.all(np.isfinite(g)):
            info.update(failed="non-finite gradient")
            break
        d0 = abs(Hf.diagonal().mean())
        d0 = d0 if np.isfinite(d0) and d0 > 0 else 1.0
        s, d = 0.0, None
        for _ in range(60):                       # shift until descent; bounded (an unbounded loop hung CI)
            try:
                dt = -splu((Hf + s * I).tocsc()).solve(g)
                if np.all(np.isfinite(dt)) and g @ dt < -1e-12 * np.linalg.norm(g) * np.linalg.norm(dt):
                    d = dt
                    break
            except RuntimeError:
                pass
            s = max(2 * s, 1e-6 * d0)
        if d is None:                             # fall back to steepest descent
            d = -g / max(d0, 1e-300)
        t, Xn = 1.0, X.copy()
        while t > 1e-10:
            Xn.ravel()[fi] = X.ravel()[fi] + t * d
            en = E(Xn)
            if en <= e + 1e-4 * t * (g @ d):
                break
            t *= 0.5
        X, e = Xn.copy(), en
        info.update(it=it + 1, shift=max(info["shift"], s))
    info.update(E=e, gmax=gn, converged=gn < tol)
    return X, info
