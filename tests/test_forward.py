import numpy as np
import pytest

torch = pytest.importorskip("torch")

from idsurf.actuation import PneumaticModel  # noqa: E402
from idsurf.forward import KoiterModel, LocalAssembler, newton_solve, shape_error, simulate, solve_ramp  # noqa: E402
from idsurf.geometry import angle_deficit, disc_mesh, make_grid  # noqa: E402


def _cone_case(h_edge=1.5, R=6.0, h=0.3):
    V, F = disc_mesh(h_edge, R)
    P = V[F].mean(1)
    theta = np.arctan2(P[:, 1], P[:, 0]) + np.pi / 2          # azimuthal director
    return V, F, theta, KoiterModel(V, F, h=h)


def test_autodiff_gradient_and_hessian_match_finite_differences():
    V, F, theta, km = _cone_case()
    la = LocalAssembler(km)
    R = km.rest(theta, 0.85, 0.85 ** -0.5, kappa=0.1)
    rng = np.random.default_rng(0)
    X = np.c_[V, 0.3 * rng.normal(size=len(V))]
    Xt = torch.tensor(X, requires_grad=True)
    e = km.energy(Xt, R)
    g, = torch.autograd.grad(e, Xt)
    G, H = la.grad_hess(X, R)
    assert abs(la.energy(X, R).item() - e.item()) < 1e-12
    assert np.allclose(G, g.numpy().ravel(), atol=1e-12)
    d, eps = rng.normal(size=X.shape), 1e-6
    fd = (km.energy(X + eps * d, R) - km.energy(X - eps * d, R)).item() / (2 * eps)
    assert abs(fd - (g.numpy() * d).sum()) < 1e-6 * abs(fd)
    fdh = (la.grad_hess(X + eps * d, R)[0] - la.grad_hess(X - eps * d, R)[0]) / (2 * eps)
    Hd = H @ d.ravel()
    assert np.abs(Hd - fdh).max() < 1e-6 * np.abs(Hd).max()


def test_unprogrammed_flat_sheet_has_zero_energy():
    V, F = make_grid(8, 5.0)
    km = KoiterModel(V, F)
    R = km.rest(0.0, 1.0, 1.0, 0.0)
    X = torch.tensor(km.flat(), requires_grad=True)
    e = km.energy(X, R)
    g, = torch.autograd.grad(e, X)
    assert e.item() < 1e-20 and g.abs().max().item() < 1e-12


def test_azimuthal_lce_disc_forms_cone_with_predicted_deficit():
    """Modes, Bhattacharya & Warner 2011: deficit 2 pi (1 - lam^(1+nu))."""
    lam, nu = 0.8, 0.5
    # h = 0.3: thick enough that the ramp has a single branch (at h = 0.1 it can stop on a buckled state whose
    # result depends on round-off, i.e. on the platform)
    V, F, theta, km = _cone_case(h_edge=1.2, R=8.0, h=0.3)
    X, info = solve_ramp(km, LocalAssembler(km), theta, lam, lam ** -nu, 0.0, n_steps=4)
    assert info["converged"]
    K = angle_deficit(X, F)
    inner = np.linalg.norm(V, axis=1) < 4.0
    expected = 2 * np.pi * (1 - lam ** (1 + nu))
    assert abs(np.nansum(K[inner]) - expected) < 0.03 * expected


def test_natural_curvature_bends_narrow_strip_to_kappa():
    """A narrow free strip with b_bar = kappa n n (lam = 1) bends to about kappa along the director."""
    L, W, kappa = 25.0, 3.0, 0.1
    xs, ys = np.linspace(-L / 2, L / 2, 26), np.linspace(-W / 2, W / 2, 4)
    X2, Y2 = np.meshgrid(xs, ys, indexing="ij")
    V = np.c_[X2.ravel(), Y2.ravel()]
    idx = np.arange(V.shape[0]).reshape(len(xs), len(ys))
    a, b, c, d = idx[:-1, :-1].ravel(), idx[1:, :-1].ravel(), idx[1:, 1:].ravel(), idx[:-1, 1:].ravel()
    F = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    km = KoiterModel(V, F, h=1.0, nu=0.3)
    X, info = solve_ramp(km, LocalAssembler(km), 0.0, 1.0, 1.0, kappa, n_steps=4)
    assert info["converged"]
    P = X[idx[:, 1]]                                             # one line of vertices along the strip
    chord = np.linalg.norm(P[-1] - P[0])
    # chord of an arc of length L and curvature k: 2 sin(k L / 2) / k  -> solve for k
    ks = np.linspace(0.01, 0.2, 20001)
    k = ks[np.argmin(np.abs(2 * np.sin(ks * L / 2) / ks - chord))]
    assert 0.85 * kappa < k < 1.02 * kappa
    # kappa > 0: the -z side (first printed layer) is concave, so the ends drop below the middle
    assert P[[0, -1], 2].mean() < P[len(P) // 2, 2]


def test_tool1_design_round_trip_and_multistability():
    """Tool 1 -> Tool 2: a uniform LCE design of a cone. The lowest-energy equilibrium over several starts lands on the
    target; ramps from flat may stop on other (buckled) branches, which multistart reports."""
    from idsurf.actuation import LCEModel
    from idsurf.flatten import flatten
    from idsurf.forward import multistart
    from idsurf.geometry import cone_from_sector
    lam, nu = 0.8, 0.5
    v, f = cone_from_sector(8.0, 2 * np.pi * (1 - lam ** (1 + nu)), 8, 6)
    d = flatten(v, f, LCEModel(lam, lam, nu), init="lscm", max_iter=800).design()
    km = KoiterModel(d["u"], f, h=0.1)
    res = multistart(km, LocalAssembler(km), d["theta"], d["lam_par"], d["lam_perp"], 0.0, target=v, n_steps=4)
    X, info = res[res["best"]]
    assert info["converged"]
    assert shape_error(X, v)["mean"] < 0.02 * 8.0
    assert all(res[k][1]["E"] >= info["E"] - 1e-12 for k in ("ramp+", "ramp-", "target+", "target-"))


def test_simulate_runs_from_a_design():
    from idsurf.actuation import LCEModel
    V, F, theta, _ = _cone_case()
    d = dict(u=V, f=F, theta=theta, lam_par=np.full(len(F), 0.85), lam_perp=np.full(len(F), 0.85 ** -0.5))
    X, info, km = simulate(d, LCEModel(0.85, 0.85, 0.5, kappa=0.05), h=0.3, n_steps=2)
    assert info["converged"] and X.shape == (len(V), 3)


def _strip(L=25.0, W=3.0):
    xs, ys = np.linspace(-L / 2, L / 2, 26), np.linspace(-W / 2, W / 2, 4)
    X2, Y2 = np.meshgrid(xs, ys, indexing="ij")
    V = np.c_[X2.ravel(), Y2.ravel()]
    idx = np.arange(V.shape[0]).reshape(len(xs), len(ys))
    a, b, c, d = idx[:-1, :-1].ravel(), idx[1:, :-1].ravel(), idx[1:, 1:].ravel(), idx[:-1, 1:].ravel()
    return V, np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)]), idx


def test_pneumatic_offset_curls_strip_across_the_channels():
    """Pneumatic b_bar = kappa t t: a strip with channels across it (director along y) bends along its length,
    one with channels along it does not."""
    from idsurf.actuation.base import curvature_coeffs
    L, kappa = 25.0, 0.1
    V, F, idx = _strip(L)
    nu_b = curvature_coeffs(PneumaticModel())
    assert tuple(nu_b) == (0.0, 1.0)
    km = KoiterModel(V, F, h=1.0, nu=0.3)
    la = LocalAssembler(km)
    X, info = solve_ramp(km, la, np.pi / 2, 1.0, 1.0, kappa, n_steps=4, nu_b=nu_b)
    assert info["converged"]
    P = X[idx[:, 1]]
    chord = np.linalg.norm(P[-1] - P[0])
    ks = np.linspace(0.01, 0.2, 20001)
    k = ks[np.argmin(np.abs(2 * np.sin(ks * L / 2) / ks - chord))]
    assert 0.85 * kappa < k < 1.02 * kappa
    X, info = solve_ramp(km, la, 0.0, 1.0, 1.0, kappa, n_steps=4, nu_b=nu_b)
    assert info["converged"]
    P = X[idx[:, 1]]
    assert np.linalg.norm(P[-1] - P[0]) > 0.995 * L          # no bending along the channels


def test_pneumatic_kappa_from_offset():
    m = PneumaticModel()
    assert np.isclose(m.kappa_from_offset(1.0001, 0.25, 3.0), 12 * 1e-4 * 0.25 / 9, rtol=1e-3)
    assert m.kappa_from_offset(1.1, 0.0, 3.0) == 0.0
    assert m.kappa_from_offset(1.1, -0.25, 3.0) < 0 < m.kappa_from_offset(1.1, 0.25, 3.0)


def test_orthotropic_with_isotropic_coefficients_matches_isotropic_model():
    V, F, idx = _strip(20.0, 4.0)
    rng = np.random.default_rng(0)
    X = np.c_[V, 0.3 * rng.standard_normal(len(V))]
    theta = rng.uniform(0, np.pi, len(F))
    km = KoiterModel(V, F, h=0.8, nu=0.4)
    R = km.rest(theta, 0.9, 1.1, kappa=0.05, nu_b=(0.3, 1.0))
    E_iso = float(km.energy(X, R))
    g_iso, _ = LocalAssembler(km).grad_hess(X, R)
    km.set_orthotropic(*km.isotropic_coeffs())
    R2 = km.rest(theta, 0.9, 1.1, kappa=0.05, nu_b=(0.3, 1.0))
    assert np.isclose(float(km.energy(X, R2)), E_iso, rtol=1e-10)
    g_ort, _ = LocalAssembler(km).grad_hess(X, R2)
    assert np.allclose(g_ort, g_iso, rtol=1e-8, atol=1e-10)


def test_orthotropic_bending_stiffness_scales_strip_curvature_response():
    """A strip with a natural curvature across a stiff direction still bends to kappa (stress-free), and the energy
    of a forced flat state scales with D_tt."""
    V, F, idx = _strip(25.0, 3.0)
    km = KoiterModel(V, F, h=1.0, nu=0.3)
    A, D = km.isotropic_coeffs()
    km.set_orthotropic(A, (D[0], 2 * D[1], D[2], D[3]))
    R = km.rest(np.pi / 2, 1.0, 1.0, kappa=0.1, nu_b=(0.0, 1.0))
    X, info = solve_ramp(km, LocalAssembler(km), np.pi / 2, 1.0, 1.0, 0.1, n_steps=4, nu_b=(0.0, 1.0))
    assert info["converged"]
    P = X[idx[:, 1]]
    chord = np.linalg.norm(P[-1] - P[0])
    ks = np.linspace(0.01, 0.2, 20001)
    k = ks[np.argmin(np.abs(2 * np.sin(ks * 25.0 / 2) / ks - chord))]
    assert 0.85 * 0.1 < k < 1.02 * 0.1
    flat = np.c_[V, np.zeros(len(V))]
    E2 = float(km.energy(flat, R))
    km.set_orthotropic(A, D)
    E1 = float(km.energy(flat, km.rest(np.pi / 2, 1.0, 1.0, kappa=0.1, nu_b=(0.0, 1.0))))
    assert np.isclose(E2 / E1, 2.0, rtol=0.05)
