# Roadmap

Built incrementally: one phase per core tool, then fabrication and a showcase. Each phase ends with something
runnable and tests that prove it.

| phase | content | done when |
|---|---|---|
| 0. Scaffold | package, CI, shared geometry and I/O, `ActuationModel` with LCE and pneumatic models (placeholder parameters), old scripts in `legacy/` | `pip install -e .` and tests pass on CI |
| 1. Tool 1: flattening | geometric flattening (LSCM, harmonic, ARAP), actuation-aware local-global, height projection | a uniform LCE recovers the azimuthal cone, cap and saddle converge for both models, Brioschi K matches exact cases |
| 2. Tool 2: forward SVK / Koiter | PyTorch energy with rest forms (a_bar, b_bar), Newton with autodiff Hessian, actuation ramp from flat, multi-start, relaxation fallback | closed-form cones pass, a strip bends to about κ, autodiff gradient matches finite differences |
| 3. Tool 3: adjoint | adjoint gradient through Tool 2, director, stretch and curvature amplitude as design variables (pneumatic: channel offset), quantisation to discrete levels | the LCE face design reaches about 0.43 mm mean error; a pneumatic target improves with a free offset |
| 4. Toolpaths and G-code | closed-loop infill along the director, LCE region schedule, pneumatic single circuit with variable spacing, radius and offset, py2gcode backend with a guard against scientific notation | non-crossing closed loops and valid G-code for every example |
| 5. Showcase | gallery notebooks, docs, README with target, design and simulation side by side | one LCE and one pneumatic shape shown end to end |

Phases 0 to 3 are in place, with a Polyscope GUI over them (`idsurf-gui`). Sources for the next phases: the LCE project's `koiter_torch.py`, `newton.py`,
`inverse_adjoint.py`, `quantise.py`, `validate.py` and `closed_curve.py`, and the pneumatic draft's supplement
(discrete shell, local-global, Brioschi curvature).
