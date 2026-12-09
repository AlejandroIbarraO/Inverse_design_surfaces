"""Triangle-mesh utilities: planar meshes, parametric target surfaces, areas, boundaries, discrete curvature.

DistMesh: P.-O. Persson and G. Strang, "A simple mesh generator in MATLAB", SIAM Review 46(2), 329-345 (2004),
re-implemented in numpy/scipy (port of LCE_inverse_design/meshing.py).
"""
import numpy as np


# ----------------------------------------------------------------------------- planar meshes
def make_grid(n, size=1.0):
    """Triangulated n x n grid on [-size/2, size/2]^2. Returns V (N,2), F (M,3), counter-clockwise."""
    xs = np.linspace(-0.5, 0.5, n) * size
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    V = np.stack([X.ravel(), Y.ravel()], axis=1)
    idx = np.arange(n * n).reshape(n, n)
    a, b = idx[:-1, :-1].ravel(), idx[1:, :-1].ravel()
    c, d = idx[1:, 1:].ravel(), idx[:-1, 1:].ravel()
    F = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    return V, F


def polar_disc(R=1.0, n_rings=12, n_inner=6):
    """Disc mesh made of rings (ring k has k * n_inner vertices). Good quality, no extra dependency.
    Returns V (N,2), F (M,3), counter-clockwise."""
    from scipy.spatial import Delaunay
    pts = [np.zeros((1, 2))]
    for k in range(1, n_rings + 1):
        m = k * n_inner
        a = np.linspace(0, 2 * np.pi, m, endpoint=False) + (0.5 * np.pi / m) * (k % 2)
        pts.append(R * k / n_rings * np.c_[np.cos(a), np.sin(a)])
    V = np.vstack(pts)
    F = Delaunay(V).simplices
    return V, orient_ccw(V, F)


def orient_ccw(V, F):
    """Reorder each planar triangle to counter-clockwise."""
    F = np.array(F, int)
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    s = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    F[s < 0] = F[s < 0][:, [0, 2, 1]]
    return F


def distmesh2d(sdf, h, bbox, pfix, n_iter=300, seed=0, dptol=1e-3, ttol=0.1, fscale=1.2, deltat=0.2):
    """Compact DistMesh (uniform size h).  bbox=((xmin,ymin),(xmax,ymax)); pfix: (k,2) points that never move."""
    from scipy.spatial import Delaunay
    rng = np.random.default_rng(seed)
    geps = 1e-3 * h; deps = np.sqrt(np.finfo(float).eps) * h
    (x0, y0), (x1, y1) = bbox
    xs = np.arange(x0, x1 + h, h)
    ys = np.arange(y0, y1 + h * np.sqrt(3) / 2, h * np.sqrt(3) / 2)
    X, Y = np.meshgrid(xs, ys); X[1::2] += h / 2
    p = np.c_[X.ravel(), Y.ravel()]
    p = p[sdf(p) < geps]
    pfix = np.asarray(pfix, float).reshape(-1, 2)
    p = np.vstack([pfix, p[np.min(np.linalg.norm(p[:, None] - pfix[None], axis=2), axis=1) > 0.4 * h]]) if len(pfix) else p
    nfix = len(pfix); pold = np.full_like(p, np.inf)
    for it in range(n_iter):
        if np.max(np.linalg.norm(p - pold, axis=1)) > ttol * h:
            pold = p.copy()
            tri = Delaunay(p).simplices
            pm = p[tri].mean(1); tri = tri[sdf(pm) < -geps]
            bars = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
        bv = p[bars[:, 0]] - p[bars[:, 1]]
        L = np.linalg.norm(bv, axis=1)
        L0 = fscale * np.sqrt((L ** 2).sum() / len(L))
        F = np.maximum(L0 - L, 0)
        Fv = (F / L)[:, None] * bv
        Ftot = np.zeros_like(p)
        np.add.at(Ftot, bars[:, 0], Fv); np.add.at(Ftot, bars[:, 1], -Fv)
        Ftot[:nfix] = 0
        p = p + deltat * Ftot
        d = sdf(p); out = d > 0
        if out.any():                                           # project exterior points back to the boundary
            gx = (sdf(p[out] + [deps, 0]) - d[out]) / deps; gy = (sdf(p[out] + [0, deps]) - d[out]) / deps
            p[out] -= np.c_[d[out] * gx, d[out] * gy]
        inside = d < -geps
        if np.max(deltat * np.linalg.norm(Ftot[inside], axis=1) / h) < dptol and it > 20:
            break
    tri = Delaunay(p).simplices
    tri = tri[sdf(p[tri].mean(1)) < -geps]
    return p, tri


def disc_mesh(h=1.0, R=10.0, seed=0):
    """Smooth-boundary disc mesh (DistMesh) with element size about h."""
    sdf = lambda q: np.hypot(q[:, 0], q[:, 1]) - R
    nb = int(round(2 * np.pi * R / h))
    a = np.linspace(0, 2 * np.pi, nb, endpoint=False)
    p, tri = distmesh2d(sdf, h, ((-R, -R), (R, R)), np.c_[R * np.cos(a), R * np.sin(a)], seed=seed)
    return p, orient_ccw(p, tri)


# ----------------------------------------------------------------------------- target surfaces
def graph_surface(V2, height):
    """Lift a planar mesh to the graph z = height(x, y). height: callable or (N,) array."""
    z = height(V2[:, 0], V2[:, 1]) if callable(height) else np.asarray(height, float)
    return np.c_[V2[:, :2], z]


def cone_from_sector(R=10.0, deficit=1.0, n_rings=12, n_inner=6):
    """Cone of slant length R and angle deficit `deficit` (radians), meshed from a polar disc: a vertex at polar
    (r, a) goes to slant distance r and azimuth a around the z axis. (The disc is not the cone's development, which
    is a sector of angle 2 pi - deficit; it only provides the mesh.) Returns V (N,3), F (M,3)."""
    V2, F = polar_disc(R, n_rings, n_inner)
    s = 1.0 - deficit / (2 * np.pi)
    r = np.hypot(V2[:, 0], V2[:, 1])
    a = np.arctan2(V2[:, 1], V2[:, 0])                    # azimuth around the axis
    rho = r * s                                            # distance from the axis
    z = -r * np.sqrt(max(1.0 - s * s, 0.0))
    return np.c_[rho * np.cos(a), rho * np.sin(a), z], F


def spherical_cap(Rs=10.0, half_angle=np.pi / 4, n_rings=12, n_inner=6):
    """Spherical cap of radius Rs and polar half-angle half_angle (geodesic polar mesh). Returns V (N,3), F (M,3)."""
    V2, F = polar_disc(1.0, n_rings, n_inner)
    t = np.hypot(V2[:, 0], V2[:, 1]) * half_angle
    a = np.arctan2(V2[:, 1], V2[:, 0])
    return np.c_[Rs * np.sin(t) * np.cos(a), Rs * np.sin(t) * np.sin(a), Rs * np.cos(t)], F


# ----------------------------------------------------------------------------- measures
def face_areas(X, F):
    """Area of each triangle, for 2D or 3D vertices."""
    X = np.asarray(X, float)
    if X.shape[1] == 2:
        X = np.c_[X, np.zeros(len(X))]
    e1, e2 = X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]]
    return 0.5 * np.linalg.norm(np.cross(e1, e2), axis=1)


def signed_areas_2d(U, F):
    """Signed area of each planar triangle (positive = counter-clockwise)."""
    e1, e2 = U[F[:, 1]] - U[F[:, 0]], U[F[:, 2]] - U[F[:, 0]]
    return 0.5 * (e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])


def boundary_vertex_mask(F, n):
    """True for vertices on a boundary edge (edge used by exactly one face)."""
    E = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
    uniq, counts = np.unique(E, axis=0, return_counts=True)
    mask = np.zeros(n, dtype=bool)
    mask[uniq[counts == 1].ravel()] = True
    return mask


def boundary_loop(F):
    """Ordered vertex indices of the longest boundary loop."""
    F = np.asarray(F, int)
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    key = np.sort(E, axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    bE = E[cnt[inv.ravel()] == 1]
    nxt = dict(zip(bE[:, 0].tolist(), bE[:, 1].tolist()))
    best, seen = [], set()
    for start in nxt:
        if start in seen:
            continue
        loop, v = [], start
        while v not in seen:
            seen.add(v)
            loop.append(v)
            v = nxt[v]
        if len(loop) > len(best):
            best = loop
    return np.asarray(best, int)


def angle_deficit(X, F):
    """Integrated Gaussian curvature per vertex, 2 pi - sum of incident angles (NaN on the boundary)."""
    ang = np.zeros(len(X))
    for k in range(3):
        a, b, c = X[F[:, k]], X[F[:, (k + 1) % 3]], X[F[:, (k + 2) % 3]]
        u, v = b - a, c - a
        cs = (u * v).sum(1) / (np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1))
        np.add.at(ang, F[:, k], np.arccos(np.clip(cs, -1, 1)))
    K = 2 * np.pi - ang
    K[boundary_vertex_mask(F, len(X))] = np.nan
    return K
