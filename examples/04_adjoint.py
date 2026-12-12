"""Tool 3 example: adjoint correction of a Tool 1 design.

    python examples/04_adjoint.py [mesh.obj] [--kappa 0.1] [--h 0.5] [--iters 40] [--ramp 0]

1. Tool 1 designs an LCE sheet with the metric only.
2. Tool 2 shows the shape it takes with a natural curvature kappa (placeholder 0.1 /length).
3. Tool 3 corrects lam and theta per face so the simulated shape matches the target; then lam is snapped to discrete
   levels and the director re-optimised.
4. Pneumatic plate: the same, once with kappa = 0 and once with a free curvature amplitude per face (channel offset).
--ramp N recomputes every equilibrium along the actuation ramp from flat (slower, the branch a real sheet reaches).
"""
import argparse

import numpy as np

from idsurf.actuation import LCEModel, PneumaticModel
from idsurf.adjoint import AdjointDesigner, quantise_design
from idsurf.flatten import flatten
from idsurf.geometry import spherical_cap
from idsurf.io import read_obj

ap = argparse.ArgumentParser()
ap.add_argument("mesh", nargs="?")
ap.add_argument("--kappa", type=float, default=0.1)
ap.add_argument("--h", type=float, default=0.5)
ap.add_argument("--iters", type=int, default=40)
ap.add_argument("--ramp", type=int, default=0)
a = ap.parse_args()

v, f = read_obj(a.mesh) if a.mesh else spherical_cap(10.0, np.pi / 5, 8, 6)
print(f"target: {len(v)} vertices, {len(f)} faces")

# LCE (PLACEHOLDER material values)
lce = LCEModel(lam_min=0.70, lam_max=0.95, nu=0.5, kappa=a.kappa, levels=[0.70, 0.80, 0.90, 0.95])
d0 = flatten(v, f, LCEModel(0.70, 0.95, 0.5), init="arap", max_iter=400).design()
ad = AdjointDesigner(d0, v, lce, h=a.h, ramp=a.ramp)
best, res = ad.run(iters=a.iters, verbose=True)
print(f"LCE: rms distance {ad.history[0]['rms']:.4f} (metric-only design) -> {best['rms']:.4f} (adjoint), "
      f"{len(ad.history)} evaluations")
q = quantise_design(best, lce)
ad2 = AdjointDesigner(q, v, lce, h=a.h, ramp=a.ramp, fix_stretch=True)
best2, _ = ad2.run(iters=a.iters // 2)
print(f"LCE quantised to {sorted(set(np.round(q['lam_par'], 3).tolist()))}: rms {ad2.history[0]['rms']:.4f} -> "
      f"{best2['rms']:.4f} after re-optimising theta")

# pneumatic (PLACEHOLDER values)
pm = PneumaticModel(lam_t_min=1.0, lam_t_max=1.3)
dp = flatten(v, f, pm, init="arap", max_iter=400).design()
for kr in (None, (-a.kappa, a.kappa)):
    adp = AdjointDesigner(dp, v, pm, h=a.h, ramp=a.ramp, kappa_range=kr)
    bp, _ = adp.run(iters=a.iters)
    label = "kappa = 0" if kr is None else f"kappa free in {kr}"
    print(f"pneumatic, {label}: rms {adp.history[0]['rms']:.4f} -> {bp['rms']:.4f}")
