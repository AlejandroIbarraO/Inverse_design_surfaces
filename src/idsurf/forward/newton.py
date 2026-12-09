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


def solve(assembler, R, X0, free=None, tol=1e-9, maxit=60, verbose=False):
    """Newton from X0 (N,3). Returns X (N,3) and info dict(it, E, gmax, shift, converged)."""
    R = {k: v.detach() for k, v in R.items()}
    X = np.array(X0, float)
    free = rigid_mask(assembler.km.u) if free is None else free
    fi = np.nonzero(free.ravel())[0]
    E = lambda Y: assembler.energy(torch.as_tensor(Y), R).item()
    e = E(X)
    info = dict(it=0, shift=0.0)
    gn = np.inf
    for it in range(maxit):
        G, H = assembler.grad_hess(X, R)
        g = G[fi]
        gn = float(np.abs(g).max())
        if verbose:
            print(f"  newton {it:3d}  E {e:.10g}  |g| {gn:.2e}")
        if gn < tol:
            break
        Hf = H[fi][:, fi]
        I = sp.identity(len(fi), format="csc")
        d0 = abs(Hf.diagonal().mean())
        s = 0.0
        while True:
            try:
                d = -splu((Hf + s * I).tocsc()).solve(g)
                if g @ d < -1e-12 * np.linalg.norm(g) * np.linalg.norm(d):
                    break
            except RuntimeError:
                pass
            s = max(2 * s, 1e-6 * d0)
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
