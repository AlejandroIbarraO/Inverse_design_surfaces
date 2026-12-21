# Inverse design of surfaces

Tools to design flat sheets that morph into prescribed 3D surfaces when actuated. Two mechanisms are covered, and they
share almost all the code:

* **LCE sheets** printed by direct ink writing: the print path is the nematic director; on actuation the sheet
  contracts along it, elongates across it, and curls with a natural curvature.
* **Pneumatic plates** with channels printed inside silicone (embedded DIW): inflation stretches the plate across the
  channels and not along them; a vertical offset of the channels adds curvature.

Both program a rest metric `a_bar = lam_par² n⊗n + lam_perp² t⊗t` and a natural curvature `b_bar` per face. The
material enters only through an **actuation model**.

## Three core tools

| tool | from → to | status |
|---|---|---|
| 1. **Flattening** (`idsurf.flatten`) | target surface → flat layout, director and stretch per face. Geometric flattening (LSCM, harmonic, ARAP), then actuation-aware local-global | available |
| 2. **Forward simulation** (`idsurf.forward`) | layout + rest forms (ā, b̄) → 3D equilibrium. Saint-Venant–Kirchhoff / Koiter plate in PyTorch, Newton with the exact autodiff Hessian, actuation ramp from flat, multi-start for multistable sheets | available |
| 3. **Adjoint design** (`idsurf.adjoint`) | corrects director, stretch and natural curvature per face so the simulated shape (Tool 2) matches the target; gradient by one adjoint solve with the exact Hessian; quantisation to discrete levels | available |

Toolpaths (closed-loop infill along the director) and G-code (via [py2gcode](https://github.com/AlejandroIbarraO/py2gcode))
come after the three tools. See [docs/ROADMAP.md](docs/ROADMAP.md).

## Install

```bash
pip install -e ".[dev]"
pytest -q
```

Requires numpy, scipy, libigl (LSCM and harmonic maps) and PyTorch (Tools 2 and 3). A CPU build of PyTorch is enough:
`pip install torch --index-url https://download.pytorch.org/whl/cpu`.

## Quick start

```python
import numpy as np
from idsurf.geometry import spherical_cap
from idsurf.actuation import LCEModel, PneumaticModel
from idsurf.flatten import flatten

v, f = spherical_cap(Rs=20.0, half_angle=np.pi / 5)

# placeholder material values: use your own calibration
lg = flatten(v, f, LCEModel(lam_min=0.70, lam_max=0.95, nu=0.5), init="arap")
design = lg.design()      # u (layout), theta (director in the layout), lam_par, lam_perp, fit_error

lg = flatten(v, f, PneumaticModel(lam_t_min=1.0, lam_t_max=1.25), init="arap")

# Tool 2: the shape the design actually takes, actuation ramped from the flat sheet
from idsurf.forward import simulate, shape_error
X, info, km = simulate(design, LCEModel(0.70, 0.95, nu=0.5, kappa=0.0), h=0.5)
print(shape_error(X, v)["mean"])
```

`python examples/01_flatten.py [mesh.obj]` runs Tool 1 for both models; `python examples/02_forward.py` runs Tool 2
on a +1 defect disc and on a Tool 1 design; `python examples/04_adjoint.py` runs Tool 3 for LCE (natural
curvature compensation) and pneumatic (curvature modulation) sheets.

## GUI

```bash
pip install -e ".[gui]"
idsurf-gui                       # or: python -m idsurf.gui [target.obj]
```

A [Polyscope](https://polyscope.run) window with one panel per step: **Target** (z = f(x, y) expression, spherical cap
or OBJ), **Material** (LCE or pneumatic, placeholder values, presets saved on your computer only), **Tool 1**,
**Tool 2** (slider along the actuation ramp, multistart branches), **Tool 3** (live rms plot, continue, quantise to
levels) and **Export** (OBJ, design, session, screenshot). The simulated shape, the target and the flat layout sit side
by side with the director drawn as hatching on all three, and any per-face field (director, stretches, fit error,
Brioschi K, curvature) can colour them. The tools run in a background thread with a Stop button. Units are mm.

## Conventions

* Director `n = (cos θ, sin θ)`, defined modulo π, in the flat layout. LCE: the print direction. Pneumatic: the
  channel direction.
* LCE: `lam_par = lam < 1`, `lam_perp = lam^-ν`, `b_bar = κ (lam² n⊗n − ν lam^-2ν t⊗t)`.
* Pneumatic: `lam_par = 1`, `lam_perp = lam_t > 1`; strain law `lam_t − 1 = m φ ψ P*^n` with `φ = 2R_c/D`,
  `ψ = 2R_c/H`. A channel offset `dz` above the mid-plane curls the plate across the channels,
  `b_bar = κ lam_t² t⊗t` with `κ = 12 ε_t dz / H²` at small strain (`PneumaticModel.kappa_from_offset`, from periodic
  unit-cell FEM).
* All material numbers in the code are **placeholders**. No calibration data ships with the repository.

## Layout

```
src/idsurf/
  io/          OBJ read/write
  geometry/    meshes and parametric targets, rest forms, Brioschi curvature prediction
  actuation/   ActuationModel, LCEModel, PneumaticModel
  flatten/     Tool 1: geometric flattening, local-global, height-projection design for baromorphs
  adjoint/     Tool 3: AdjointDesigner (L-BFGS-B, adjoint gradient), quantise_design
  gui/         Polyscope GUI (idsurf-gui): state, background worker, tool jobs, views
  forward/     Tool 2: Koiter energy (koiter.py), Newton (newton.py), actuation ramp, multi-start, alignment (ramp.py)
examples/      scripts and target meshes (examples/data)
tests/         pytest suite
legacy/        the original scripts and notebooks of this repository, unchanged
```

## Acknowledgments

This work was made possible by the support of:

- **ANR 2ndSkin** (Agence Nationale de la Recherche), carried out in the Mecawet group at the PMMH Laboratory (ESPCI Paris).
- **LiCER**, funded by the MSCA COFUND programme with the Institute for Advanced Studies (IAS) of the University of Luxembourg, carried out in the ESMP lab at the University of Luxembourg.

## Credits

Local-global parametrisation: Liu et al., SGP 2008; for nematic sheets, Aharoni et al., PNAS 2018. LSCM and harmonic
maps from [libigl](https://libigl.github.io). Baromorphs: Siefert et al., Nat. Mater. 2019. Discrete shape operator: Grinspun et al.,
Eurographics 2006; Chen et al., ACM TOG 2018.
