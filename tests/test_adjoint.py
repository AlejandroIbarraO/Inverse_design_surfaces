import numpy as np
import pytest

torch = pytest.importorskip("torch")

from idsurf.actuation import LCEModel, PneumaticModel  # noqa: E402
from idsurf.adjoint import AdjointDesigner, quantise_design  # noqa: E402
from idsurf.flatten import flatten  # noqa: E402
from idsurf.geometry import spherical_cap  # noqa: E402


@pytest.fixture(scope="module")
def cap():
    v, f = spherical_cap(10.0, np.pi / 5, 6, 6)
    d = flatten(v, f, LCEModel(0.7, 0.95, 0.5), init="arap", max_iter=300).design()
    return v, f, d


def test_adjoint_gradient_matches_finite_differences(cap):
    v, f, d = cap
    ad = AdjointDesigner(d, v, LCEModel(0.7, 0.95, 0.5, kappa=0.1), h=0.5)
    p = ad.p0.copy()
    _, g = ad.objective(p)
    X0 = ad.X.copy()
    eps = 1e-5
    for i in np.random.default_rng(0).choice(len(p), 4, replace=False):
        e = np.zeros_like(p)
        e[i] = eps
        ad.X = X0.copy()
        Jp, _ = ad.objective(p + e)
        ad.X = X0.copy()
        Jm, _ = ad.objective(p - e)
        fd = (Jp - Jm) / (2 * eps)
        assert abs(g[i] - fd) < 1e-4 * max(abs(fd), 1e-6)


def test_adjoint_compensates_natural_curvature(cap):
    """A metric-only design simulated with kappa = 0.1 misses the target; the adjoint brings it closer, also after
    quantising lam to discrete levels and re-optimising the director."""
    v, f, d = cap
    m = LCEModel(0.7, 0.95, 0.5, kappa=0.1, levels=[0.7, 0.8, 0.9, 0.95])
    ad = AdjointDesigner(d, v, m, h=0.5)
    best, _ = ad.run(iters=25)
    assert best["rms"] < 0.5 * ad.history[0]["rms"]
    assert best["lam_par"].min() >= 0.7 - 1e-9 and best["lam_par"].max() <= 0.95 + 1e-9
    q = quantise_design(best, m)
    assert set(np.round(q["lam_par"], 6)) <= {0.7, 0.8, 0.9, 0.95}
    ad2 = AdjointDesigner(q, v, m, h=0.5, fix_stretch=True)
    best2, _ = ad2.run(iters=15)
    assert best2["rms"] <= ad2.history[0]["rms"]
    assert np.allclose(best2["lam_par"], q["lam_par"])


def test_pneumatic_curvature_modulation(cap):
    """Pneumatic plate: free curvature amplitude per face (channel offset) does at least as well as kappa = 0."""
    v, f, _ = cap
    pm = PneumaticModel(1.0, 1.3)
    d = flatten(v, f, pm, init="arap", max_iter=300).design()
    fixed, _ = AdjointDesigner(d, v, pm, h=0.5).run(iters=20)
    free_ad = AdjointDesigner(d, v, pm, h=0.5, kappa_range=(-0.1, 0.1))
    free, _ = free_ad.run(iters=20)
    assert free["rms"] < free_ad.history[0]["rms"]
    assert free["rms"] <= 1.05 * fixed["rms"]
    assert free["kappa"].min() >= -0.1 and free["kappa"].max() <= 0.1
