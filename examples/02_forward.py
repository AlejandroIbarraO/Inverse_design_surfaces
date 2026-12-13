"""Tool 2 example: forward Koiter simulation.

    python examples/02_forward.py

1. An LCE disc with an azimuthal director (+1 defect) forms a cone with deficit 2 pi (1 - lam^(1+nu)).
2. The same disc with a natural curvature kappa (placeholder 0.1 /mm): multi-start shows the branches.
3. A Tool 1 design of a spherical cap, simulated from flat: distance to the target.
Material numbers are placeholders.
"""
import numpy as np

from idsurf.actuation import LCEModel
from idsurf.flatten import flatten
from idsurf.forward import KoiterModel, LocalAssembler, multistart, shape_error, simulate, solve_ramp
from idsurf.geometry import angle_deficit, disc_mesh, spherical_cap

lam, nu, h = 0.8, 0.5, 0.2

# 1. cone from a +1 defect
V, F = disc_mesh(1.0, 10.0)
P = V[F].mean(1)
theta = np.arctan2(P[:, 1], P[:, 0]) + np.pi / 2
km = KoiterModel(V, F, h=h)
la = LocalAssembler(km)
X, info = solve_ramp(km, la, theta, lam, lam ** -nu, 0.0, n_steps=6)
K = angle_deficit(X, F)
print(f"cone: deficit {np.nansum(K[np.linalg.norm(V, axis=1) < 5]):.4f}, "
      f"predicted {2 * np.pi * (1 - lam ** (1 + nu)):.4f}")

# 2. natural curvature picks the side and can make the sheet multistable
res = multistart(km, la, theta, lam, lam ** -nu, kappa=0.1, n_steps=6)
for k in ("ramp+", "ramp-"):
    Xk, ik = res[k]
    print(f"kappa 0.1, {k}: E {ik['E']:.5f}, apex z - rim z {Xk[np.argmin(np.linalg.norm(V, axis=1)), 2] - Xk[:, 2].mean():+.3f}")

# 3. Tool 1 -> Tool 2
v, f = spherical_cap(Rs=15.0, half_angle=np.pi / 6, n_rings=10, n_inner=6)
model = LCEModel(lam_min=0.7, lam_max=1.0, nu=nu)
design = flatten(v, f, model, init="arap", max_iter=400).design()
X, info, _ = simulate(design, model, h=h, n_steps=6)
err = min(shape_error(X, v)["mean"], shape_error(X * [1, 1, -1], v)["mean"])
print(f"cap: converged {info['converged']}, mean distance to target {err:.3f} (cap radius {15 * np.sin(np.pi / 6):.1f})")
