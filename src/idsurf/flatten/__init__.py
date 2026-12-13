"""Tool 1: flattening. Geometric flattening (ARAP or conformal), then actuation-aware local-global."""
from .geometric import flatten_geometric, distortion, METHODS
from .local_global import LocalGlobal
from .height_projection import height_projection_design


def flatten(v, f, model, init="lscm", max_iter=300, tol=1e-9, verbose=False, callback=None):
    """Full Tool 1 pipeline: geometric flattening `init` ('lscm', 'harmonic', 'arap' or 'pca'), then local-global
    with the actuation `model`. callback: see LocalGlobal.solve. Returns the solved LocalGlobal; call .design() for the printing program."""
    u0 = flatten_geometric(v, f, method=init)
    lg = LocalGlobal(v, f, model=model, u0=u0)
    lg.solve(max_iter=max_iter, tol=tol, verbose=verbose, callback=callback)
    return lg


__all__ = ["flatten", "flatten_geometric", "distortion", "METHODS", "LocalGlobal", "height_projection_design"]
