"""Tool 1 example: flatten a target surface for an LCE sheet and for a pneumatic plate.

    python examples/01_flatten.py [mesh.obj]

Without an argument it uses a spherical cap. Material values are placeholders: replace them with your own.
Writes examples/output/flatten_<model>.png when matplotlib is installed.
"""
import sys
from pathlib import Path

import numpy as np

from idsurf.actuation import LCEModel, PneumaticModel
from idsurf.flatten import flatten, flatten_geometric, distortion
from idsurf.geometry import spherical_cap
from idsurf.io import read_obj

OUT = Path(__file__).resolve().parent / "output"

if len(sys.argv) > 1:
    v, f = read_obj(sys.argv[1])
else:
    v, f = spherical_cap(Rs=20.0, half_angle=np.pi / 5, n_rings=16, n_inner=6)

# 1a. geometric flattening alone
for method in ("lscm", "harmonic", "arap"):
    s = distortion(flatten_geometric(v, f, method), v, f)
    print(f"{method:9s} singular values in [{s.min():.3f}, {s.max():.3f}]")

# 1b. actuation-aware local-global, started from the geometric layout
models = {
    "lce": LCEModel(lam_min=0.70, lam_max=0.95, nu=0.5),          # PLACEHOLDER values
    "pneumatic": PneumaticModel(lam_t_min=1.0, lam_t_max=1.25),   # PLACEHOLDER values
}
for name, model in models.items():
    lg = flatten(v, f, model, init="arap", max_iter=500)
    d = lg.design()
    print(f"{name:9s} iterations {len(lg.history)}, energy {lg.history[0]:.3e} -> {lg.history[-1]:.3e}, "
          f"fit error median {np.median(d['fit_error']):.2e}, lam_par [{d['lam_par'].min():.3f}, "
          f"{d['lam_par'].max():.3f}], lam_perp [{d['lam_perp'].min():.3f}, {d['lam_perp'].max():.3f}]")
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        continue
    OUT.mkdir(exist_ok=True)
    c = d["u"][d["f"]].mean(1)
    field = d["lam_par"] if name == "lce" else d["lam_perp"]
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.triplot(d["u"][:, 0], d["u"][:, 1], d["f"], lw=0.2, color="0.7")
    q = ax.quiver(c[:, 0], c[:, 1], np.cos(d["theta"]), np.sin(d["theta"]), field, headwidth=0, headlength=0,
                  headaxislength=0, pivot="middle", cmap="viridis")
    fig.colorbar(q, ax=ax, label="lam along director" if name == "lce" else "lam_t across channels")
    ax.set_aspect("equal")
    ax.set_title(f"{name}: director in the flat layout")
    fig.savefig(OUT / f"flatten_{name}.png", dpi=150, bbox_inches="tight")
    print("wrote", OUT / f"flatten_{name}.png")
