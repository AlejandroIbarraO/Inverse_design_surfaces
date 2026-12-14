"""Tool 2: forward Saint-Venant-Kirchhoff / Koiter simulation of a programmed sheet (PyTorch autodiff)."""
from .koiter import KoiterModel, LocalAssembler, edge_topology, set_default_device
from .newton import rigid_mask, solve as newton_solve
from .ramp import align, multistart, ramp_rest, shape_error, solve_ramp


def simulate(design, model=None, h=1.0, Y=1.0, nu=0.3, kappa=None, n_steps=12, sign=1, verbose=False, callback=None,
             reuse=0):
    """Shape of a Tool 1 design (dict with u, f, theta, lam_par, lam_perp) reached by ramping the actuation from flat.
    kappa: natural curvature amplitude, scalar or per face (default: the design's "kappa", else the model's, else 0).
    callback(s, X, info) after every ramp step (truthy return stops). Returns X (N,3), info, KoiterModel."""
    km = KoiterModel(design["u"], design["f"], h=h, Y=Y, nu=nu)
    la = LocalAssembler(km)
    if kappa is None and design.get("kappa") is not None:
        kappa = design["kappa"]
    if kappa is None:
        kappa = model.natural_curvature_amplitude(km.M) if model is not None else 0.0
    nu_b = getattr(model, "nu", None) if model is not None else None
    X, info = solve_ramp(km, la, design["theta"], design["lam_par"], design["lam_perp"], kappa, n_steps, sign,
                         nu_b=nu_b, verbose=verbose, callback=callback, reuse=reuse)
    return X, info, km


__all__ = ["KoiterModel", "LocalAssembler", "edge_topology", "set_default_device", "rigid_mask", "newton_solve", "solve_ramp",
           "multistart", "ramp_rest", "align", "shape_error", "simulate"]
