import numpy as np
import pytest

from idsurf.actuation import Isometric, LCEModel, PneumaticModel
from idsurf.flatten import LocalGlobal, distortion, flatten, flatten_geometric, height_projection_design
from idsurf.geometry import cone_from_sector, make_grid, rest_metric, signed_areas_2d, spherical_cap
from idsurf.io import read_obj
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "examples" / "data"


def _cylinder(n=20):
    t, y = np.meshgrid(np.linspace(0, 1.5, n), np.linspace(0, 2, n), indexing="ij")
    v = np.stack([np.cos(t), np.sin(t), y], -1).reshape(-1, 3)
    idx = np.arange(n * n).reshape(n, n)
    a, b, c, d = idx[:-1, :-1].ravel(), idx[1:, :-1].ravel(), idx[1:, 1:].ravel(), idx[:-1, 1:].ravel()
    return v, np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])


def test_arap_recovers_developable_surface():
    v, f = _cylinder()
    lg = LocalGlobal(v, f, model=Isometric())
    lg.solve(max_iter=200)
    assert lg.energy() < 1e-12 and lg.fit_error().max() < 1e-6


@pytest.mark.parametrize("method", ["pca", "lscm", "harmonic", "arap"])
def test_geometric_flattening_is_bijective_and_area_scaled(method):
    v, f = spherical_cap(10.0, np.pi / 4, 10, 6)
    u = flatten_geometric(v, f, method)
    assert np.all(signed_areas_2d(u, f) > 0)
    s = distortion(u, v, f)
    assert np.all(s > 0.7) and np.all(s < 1.3)


def test_arap_is_closer_to_isometric_than_lscm():
    v, f = spherical_cap(10.0, np.pi / 4, 10, 6)
    dev = lambda m: np.abs(np.log(distortion(flatten_geometric(v, f, m), v, f))).mean()
    assert dev("arap") < dev("lscm")


@pytest.mark.parametrize("model", [LCEModel(0.7, 1.0, 0.5), PneumaticModel(1.0, 1.3)])
def test_local_global_energy_decreases(model):
    v, f = spherical_cap(10.0, np.pi / 4, 10, 6)
    lg = flatten(v, f, model, init="lscm", max_iter=100)
    h = np.asarray(lg.history)
    # exact monotonicity holds when target() is a projection (pneumatic clip); the LCE target slaves sigma2 to
    # sigma1, so allow round-off-sized increases
    assert np.all(np.diff(h) <= 1e-6 * h[0]) and h[-1] < 1e-2 * h[0]
    d = lg.design()
    if isinstance(model, LCEModel):
        assert d["lam_par"].min() >= 0.7 - 1e-12 and d["lam_par"].max() <= 1.0 + 1e-12
    else:
        assert np.allclose(d["lam_par"], 1.0) and d["lam_perp"].max() <= 1.3 + 1e-12


def test_uniform_lce_finds_azimuthal_cone():
    """A uniform LCE sheet with an azimuthal director makes a cone of deficit 2 pi (1 - lam^(1+nu))."""
    lam, nu = 0.8, 0.5
    v, f = cone_from_sector(10.0, 2 * np.pi * (1 - lam ** (1 + nu)), 12, 6)
    lg = flatten(v, f, LCEModel(lam, lam, nu), init="lscm", max_iter=1500)
    assert np.median(lg.fit_error()) < 1e-2
    d = lg.design()
    P = lg.u[f].mean(1) - lg.u[f].mean(1).mean(0)
    azimuth = np.mod(np.arctan2(P[:, 1], P[:, 0]) + np.pi / 2, np.pi)
    dtheta = np.abs(np.angle(np.exp(2j * (d["theta"] - azimuth)))) / 2
    assert np.median(dtheta) < 0.05


def test_height_projection_metric_is_exact():
    V, F = make_grid(15, 2.0)
    v = np.c_[V, 0.3 * np.sin(V[:, 0]) * np.cos(V[:, 1])]
    d = height_projection_design(v, F)
    a = rest_metric(d["theta"], 1.0, d["lam_t"])
    lg = LocalGlobal(v, F, u0=d["u"])
    assert np.allclose(a, lg.target_metric(), atol=1e-10)


def test_example_meshes_flatten():
    v, f = read_obj(DATA / "non_regular_lp.obj")
    lg = flatten(v, f, LCEModel(0.8, 0.8, 0.5), init="lscm", max_iter=50)
    assert np.isfinite(lg.u).all() and lg.history[-1] < lg.history[0]
