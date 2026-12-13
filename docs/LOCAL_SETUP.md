# Run the toolkit locally

Tested with Python 3.10 and 3.12 (CI) and 3.13. About 1 GB of disk, mostly PyTorch.

## 1. Get the code

```bash
git clone https://github.com/AlejandroIbarraO/Inverse_design_surfaces.git
cd Inverse_design_surfaces
```

## 2. Create an environment

Pick one.

**venv (any OS)**

```bash
python3 -m venv .venv
source .venv/bin/activate          # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
```

**conda**

```bash
conda create -n idsurf python=3.12 -y
conda activate idsurf
```

## 3. Install PyTorch (CPU build) first

The CPU build is enough and much smaller than the default CUDA one on Linux and Windows.

```bash
pip install torch --index-url https://download.pytorch.org/whl/cpu
```

On macOS the plain `pip install torch` is already CPU/MPS only.

## 4. Install the package

```bash
pip install -e ".[dev,viz,gui]"
```

This pulls numpy, scipy, libigl (Python bindings, prebuilt wheels), pytest, matplotlib and polyscope. `-e` (editable)
means changes in `src/idsurf` are used immediately, without reinstalling.

Check:

```bash
python -c "import idsurf, igl, torch; print(idsurf.__version__, torch.__version__)"
```

## 5. Run the tests

```bash
pytest -q                         # all 35 tests, about 2 minutes
pytest -q tests/test_flatten.py   # Tool 1 only, a few seconds
pytest -q tests/test_forward.py   # Tool 2 only
pytest -q tests/test_adjoint.py   # Tool 3 only
pytest -q tests/test_gui.py       # GUI pieces, polyscope mock backend
pytest -q -k cone -s              # by name, with print output
```

## 6. Run the examples

```bash
python examples/01_flatten.py                               # Tool 1 on a spherical cap, LCE and pneumatic
python examples/01_flatten.py examples/data/noise_surface.obj
python examples/02_forward.py                               # Tool 2: +1 defect cone, kappa branches, cap
python examples/03_tool1_to_tool2.py                        # Tool 1 -> Tool 2 end to end, with a figure
python examples/03_tool1_to_tool2.py examples/data/non_regular_lp.obj --h 0.5 --kappa 0.05
python examples/04_adjoint.py                               # Tool 3: LCE kappa compensation, pneumatic offset
python examples/04_adjoint.py --ramp 6 --iters 20           # equilibria along the ramp from flat (slower)
```

Outputs go to `examples/output/` (PNG figures and `simulated.obj`, which opens in MeshLab, Blender or polyscope).

Expected output of `03_tool1_to_tool2.py` on the default cap (numbers may differ in the last digits):

```
Tool 1: 400 iterations, fit error median 4.85e-03, lam in [0.700, 0.950]
Tool 2 ramp+    E 0.0541541  converged True  mean distance 0.5830
Tool 2 target+  E 0.00540408  converged True  mean distance 0.0461
```

The ramp from flat stops on a higher-energy branch here; the lowest-energy state (from the target) sits 0.05 from the
target. Comparing the two is the point of `multistart`.

## 7. Run the GUI

```bash
idsurf-gui                                  # or: python -m idsurf.gui
idsurf-gui examples/data/noise_surface.obj  # start from an OBJ
```

Work down the panel: load a target, set the material, then Run Tool 1, Tool 2 and Tool 3. Material presets are saved in
`~/.idsurf/materials.json`, outside the repository. Exports go to `idsurf_output/` in the folder you started from.

## 8. Use your own target and material

```python
import numpy as np
from idsurf.io import read_obj
from idsurf.actuation import LCEModel, PneumaticModel
from idsurf.flatten import flatten
from idsurf.forward import simulate, shape_error

v, f = read_obj("my_target.obj")                      # disc-like triangle mesh, units of your choice (e.g. mm)
model = LCEModel(lam_min=0.706, lam_max=0.813, nu=0.3, kappa=0.1)   # your calibration
design = flatten(v, f, model, init="arap").design()   # u, f, theta, lam_par, lam_perp, fit_error
X, info, km = simulate(design, model, h=1.0, n_steps=12)
print(shape_error(X, v)["mean"])
```

For a pneumatic plate use `PneumaticModel(lam_t_min=1.0, lam_t_max=...)`.

## Troubleshooting

* `ModuleNotFoundError: igl`: `pip install libigl`. Wheels exist for Linux, macOS and Windows on Python 3.9-3.13.
* PyTorch downloads several GB: you installed the CUDA build; uninstall and repeat step 3.
* A test is slow: Tool 2 tests run Newton with an exact Hessian on small meshes; about 1 minute in total is normal.
