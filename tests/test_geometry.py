import numpy as np

from idsurf.geometry import (make_grid, rest_metric, natural_curvature, principal_from_metric,
                             gaussian_curvature_brioschi, boundary_loop, angle_deficit, cone_from_sector)
from idsurf.io import read_obj, write_obj


def test_rest_metric_convention():
    lam, nu = 0.8, 0.5
    a = rest_metric(np.array([0.0, np.pi / 2]), lam, lam ** -nu)
    assert np.allclose(a[0], np.diag([0.64, 1.25]))
    assert np.allclose(a[1], np.diag([1.25, 0.64]))
    theta, s_small, s_large = principal_from_metric(a)
    assert np.allclose(theta, [0.0, np.pi / 2]) and np.allclose(s_small, lam) and np.allclose(s_large, lam ** -nu)


def test_natural_curvature_convention():
    b = natural_curvature(np.array([0.0]), 0.8, 0.8 ** -0.3, kappa=0.1, nu=0.3)[0]
    assert np.allclose(b, np.diag([0.1 * 0.64, -0.3 * 0.1 * 0.8 ** -0.6]))


def test_brioschi_matches_paraboloid():
    """Graph z = c r^2 / 2: metric I + grad h grad h^T, exact K = c^2 / (1 + c^2 r^2)^2."""
    from idsurf.flatten import height_projection_design
    V, F = make_grid(41, 2.0)
    c = 0.8
    d = height_projection_design(np.c_[V, 0.5 * c * (V ** 2).sum(1)], F)
    K = gaussian_curvature_brioschi(d["u"], F, d["theta"], 1.0, d["lam_t"])
    P = V[F].mean(1)
    r2 = (P ** 2).sum(1)
    exact = c ** 2 / (1 + c ** 2 * r2) ** 2
    inner = r2 < 0.25
    assert np.max(np.abs(K[inner] - exact[inner])) < 1e-2 * exact.max()


def test_cone_angle_deficit():
    deficit = 1.0
    v, f = cone_from_sector(10.0, deficit, 12, 6)
    K = angle_deficit(v, f)
    apex = np.argmin(np.linalg.norm(v[:, :2], axis=1))
    assert abs(np.nansum(K) - deficit) < 1e-2          # total discrete curvature = the cone's deficit
    assert K[apex] > 0.9 * deficit                         # concentrated at the apex


def test_boundary_loop_and_obj_roundtrip(tmp_path):
    V, F = make_grid(6, 1.0)
    assert len(boundary_loop(F)) == 4 * 5
    p = write_obj(tmp_path / "g.obj", V, F)
    v2, f2 = read_obj(p)
    assert np.allclose(v2[:, :2], V) and np.array_equal(f2, F)
