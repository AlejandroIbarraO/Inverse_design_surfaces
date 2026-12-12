"""End-to-end check: Tool 1 (flattening) -> Tool 2 (forward simulation) on one target, with a plot.

    python examples/03_tool1_to_tool2.py [mesh.obj] [--kappa 0.0] [--h 0.3]

Default target: a spherical cap. Material values are PLACEHOLDERS (lam in [0.70, 0.95], nu = 0.5).
Prints the fit of Tool 1 and the distance of the simulated shape to the target; saves
examples/output/tool1_to_tool2.png (needs matplotlib) and examples/output/simulated.obj.
"""
import argparse
from pathlib import Path

import numpy as np

from idsurf.actuation import LCEModel
from idsurf.flatten import flatten
from idsurf.forward import KoiterModel, LocalAssembler, multistart, shape_error
from idsurf.geometry import spherical_cap
from idsurf.io import read_obj, write_obj

ap = argparse.ArgumentParser()
ap.add_argument("mesh", nargs="?")
ap.add_argument("--kappa", type=float, default=0.0, help="natural curvature amplitude (1/length)")
ap.add_argument("--h", type=float, default=0.3, help="sheet thickness (same length unit as the mesh)")
ap.add_argument("--steps", type=int, default=6, help="actuation ramp steps")
args = ap.parse_args()

OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)
if args.mesh:
    v, f = read_obj(args.mesh)
else:
    v, f = spherical_cap(Rs=15.0, half_angle=np.pi / 6, n_rings=10, n_inner=6)
print(f"target: {len(v)} vertices, {len(f)} faces")

# Tool 1
model = LCEModel(lam_min=0.70, lam_max=0.95, nu=0.5, kappa=args.kappa)
lg = flatten(v, f, model, init="arap", max_iter=400)
d = lg.design()
print(f"Tool 1: {len(lg.history)} iterations, fit error median {np.median(d['fit_error']):.2e}, "
      f"lam in [{d['lam_par'].min():.3f}, {d['lam_par'].max():.3f}]")

# Tool 2: ramp from flat (dome up / down) and Newton from the target, lowest energy wins
km = KoiterModel(d["u"], f, h=args.h, nu=0.3)
res = multistart(km, LocalAssembler(km), d["theta"], d["lam_par"], d["lam_perp"], args.kappa, target=v,
                 n_steps=args.steps, nu_b=model.nu)
for k in ("ramp+", "ramp-", "target+", "target-"):
    X, info = res[k]
    print(f"Tool 2 {k:8s} E {info['E']:.6g}  converged {info['converged']}  "
          f"mean distance {shape_error(X, v)['mean']:.4f}")
X, info = res[res["ramp"]]
err = shape_error(X, v)
print(f"ramp from flat ({res['ramp']}): mean distance to target {err['mean']:.4f}, max {err['max']:.4f} "
      f"(target size {np.ptp(v, 0).max():.2f}); lowest-energy start: {res['best']}")
write_obj(OUT / "simulated.obj", X, f)
print("wrote", OUT / "simulated.obj")

try:
    import matplotlib.pyplot as plt
except ImportError:
    raise SystemExit
from idsurf.forward import align
Xa = align(X, v)
fig = plt.figure(figsize=(11, 4))
ax = fig.add_subplot(131)
c = d["u"][f].mean(1)
q = ax.quiver(c[:, 0], c[:, 1], np.cos(d["theta"]), np.sin(d["theta"]), d["lam_par"], headwidth=0, headlength=0,
              headaxislength=0, pivot="middle", cmap="viridis")
fig.colorbar(q, ax=ax, label="lam along director")
ax.set_aspect("equal"); ax.set_title("Tool 1: flat design")
ax = fig.add_subplot(132, projection="3d")
ax.plot_trisurf(v[:, 0], v[:, 1], v[:, 2], triangles=f, color="0.8", alpha=0.5)
ax.plot_trisurf(Xa[:, 0], Xa[:, 1], Xa[:, 2], triangles=f, cmap="viridis", alpha=0.8)
ax.set_box_aspect(np.ptp(np.vstack([v, Xa]), 0))
ax.set_title(f"Tool 2, {res['ramp']} (colour) vs target (grey)")
ax = fig.add_subplot(133)
t = ax.tripcolor(d["u"][:, 0], d["u"][:, 1], f, err["per_vertex"], shading="gouraud")
fig.colorbar(t, ax=ax, label="distance to target")
ax.set_aspect("equal"); ax.set_title("error on the flat layout")
fig.tight_layout()
fig.savefig(OUT / "tool1_to_tool2.png", dpi=150)
print("wrote", OUT / "tool1_to_tool2.png")
