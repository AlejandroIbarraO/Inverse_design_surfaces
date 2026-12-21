import numpy as np

from idsurf.actuation import LCEModel, PneumaticModel, Isometric


def test_lce_target_and_stretches():
    m = LCEModel(lam_min=0.7, lam_max=0.9, nu=0.5)
    s = m.target(np.array([[2.0, 0.5], [1.0, 1.0], [1.2, 0.9]]))
    assert np.allclose(s[:, 0], [1 / 0.7, 1 / 0.9, 1.2])
    assert np.allclose(s[:, 1], s[:, 0] ** -0.5)
    lam_par, lam_perp = m.stretches(s)
    assert np.allclose(lam_par, 1 / s[:, 0]) and np.allclose(lam_perp, lam_par ** -0.5)


def test_lce_quantise():
    m = LCEModel(0.70, 0.82, levels=[0.706, 0.763, 0.797, 0.813])
    k, lv = m.quantise(np.array([0.70, 0.78, 0.81]))
    assert np.array_equal(k, [0, 1, 3]) and np.allclose(lv, [0.706, 0.763, 0.813])


def test_pneumatic_target_and_strain_law():
    m = PneumaticModel(lam_t_min=1.0, lam_t_max=1.2)
    s = m.target(np.array([[1.3, 0.7], [1.0, 0.95]]))
    assert np.allclose(s[:, 0], 1.0) and np.allclose(s[:, 1], [1 / 1.2, 0.95])
    lam_par, lam_perp = m.stretches(s)
    assert np.allclose(lam_par, 1.0) and np.allclose(lam_perp, [1.2, 1 / 0.95])
    R = m.channel_radius(1.1, D=2.0, H=3.0, P_star=0.5)
    assert np.isclose(m.lam_t(R, D=2.0, H=3.0, P_star=0.5), 1.1)


def test_rest_forms_shapes():
    a, b = LCEModel(kappa=0.1).rest_forms(np.zeros(5), 0.8, 0.8 ** -0.5)
    assert a.shape == b.shape == (5, 2, 2) and np.all(b[:, 0, 0] > 0)
    a, b = Isometric().rest_forms(np.zeros(3), 1.0, 1.0)
    assert np.allclose(a, np.eye(2)) and np.allclose(b, 0)


def test_pneumatic_natural_curvature_is_across_the_channels():
    a, b = PneumaticModel(kappa=0.1).rest_forms(np.zeros(3), 1.0, 1.1)
    assert np.allclose(b[:, 0, 0], 0.0)                          # nothing along the channels (n = x)
    assert np.allclose(b[:, 1, 1], 0.1 * 1.1 ** 2)
