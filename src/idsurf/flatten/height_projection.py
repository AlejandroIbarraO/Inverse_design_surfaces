"""Height-gradient design for pneumatic plates (Siefert et al., baromorphs).

For a graph target z = h(x, y), take the layout as the projection (x, y). The metric of the graph is
I + grad h grad h^T: no stretch along the level lines, stretch sqrt(1 + |grad h|^2) along grad h. A pneumatic plate
whose channels follow the level lines and whose lam_t = sqrt(1 + |grad h|^2) realises it exactly.

Port of legacy/'Inverse desing baromophs.ipynb'.
E. Siefert, E. Reyssat, J. Bico, B. Roman, "Bio-inspired pneumatic shape-morphing elastomers", Nat. Mater. 18, 24 (2019).
"""
import numpy as np


def height_projection_design(v, f):
    """dict(u (N,2), f, theta (channel direction per face, mod pi), lam_t (M,)) for a graph-like target."""
    v = np.asarray(v, float)
    f = np.asarray(f, int)
    u = v[:, :2].copy()
    P = u[f]
    x, y = P[..., 0], P[..., 1]
    nx, pv = [1, 2, 0], [2, 0, 1]
    area2 = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
    gx = ((y[:, nx] - y[:, pv]) / area2[:, None] * v[f, 2]).sum(1)
    gy = ((x[:, pv] - x[:, nx]) / area2[:, None] * v[f, 2]).sum(1)
    theta = np.mod(np.arctan2(gy, gx) + np.pi / 2, np.pi)        # channels along the level lines
    return dict(u=u, f=f, theta=theta, lam_t=np.sqrt(1.0 + gx ** 2 + gy ** 2))
