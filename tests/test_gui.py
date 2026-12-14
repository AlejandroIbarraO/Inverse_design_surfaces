"""GUI pieces: height expressions, hatching, the tool jobs, the worker, sessions, and the app on polyscope's mock
backend (skipped when polyscope is not installed)."""
import time

import numpy as np
import pytest

from idsurf.actuation import LCEModel, PneumaticModel
from idsurf.geometry import polar_disc
from idsurf.geometry.hatching import as_curve_network, embed, hatch
from idsurf.geometry.targets import EXAMPLES, graph_target, parse_height
from idsurf.gui import pipeline
from idsurf.gui.state import AppState
from idsurf.gui.worker import Worker


class Ctx:
    def __init__(self, stop_after=None):
        self.events, self.stop_after = [], stop_after

    @property
    def stop_requested(self):
        return self.stop_after is not None and len(self.events) >= self.stop_after

    def report(self, **p):
        self.events.append(p)


def test_height_expressions():
    h = parse_height("0.1 * (x**2 - y**2) + sin(r)")
    assert np.isclose(h(1.0, 2.0), 0.1 * (1 - 4) + np.sin(np.sqrt(5)))
    for expr in EXAMPLES.values():
        v, f = graph_target(expr, "disc", 10.0, 4)
        assert np.all(np.isfinite(v)) and f.max() < len(v)
    v, f = graph_target("0 * x", "square", 5.0, 4)
    assert v.shape == (25, 3) and np.allclose([v[:, 0].min(), v[:, 0].max()], [-5, 5])
    for bad in ["__import__('os')", "x.real", "open('f')", "[1, 2]", "'a'", "lambda: 1", "y + q"]:
        with pytest.raises(ValueError):
            parse_height(bad)
    with pytest.raises(ValueError):                                  # not finite on the domain
        graph_target("sqrt(5 - r)", "disc", 10.0, 4)


def test_hatching_follows_the_director():
    U, F = polar_disc(10.0, 6, 6)
    theta = np.random.default_rng(0).uniform(0, np.pi, len(F))
    face, bary = hatch(U, F, theta, 0.5)
    assert len(face) > len(F)
    assert np.allclose(bary.sum(2), 1) and np.all(bary >= -1e-12)
    P = embed(face, bary, U, F)
    d = P[:, 1] - P[:, 0]
    assert np.allclose(d[:, 0] * np.sin(theta[face]) - d[:, 1] * np.cos(theta[face]), 0, atol=1e-10)
    face, bary = hatch(U, F, np.zeros(len(F)), 1.0)                  # x-aligned strokes on the lines y = k
    P = embed(face, bary, U, F)
    assert np.allclose(P[:, 0, 1], np.round(P[:, 0, 1])) and np.allclose(P[:, 0, 1], P[:, 1, 1])
    nodes, edges = as_curve_network(P)
    assert nodes.shape == (2 * len(P), 2) and edges.shape == (len(P), 2)


def test_jobs_run_and_stop():
    v, f = graph_target("sqrt(15**2 - r**2)", "disc", 8.0, 4)
    ctx = Ctx()
    r1 = pipeline.run_flatten(ctx, v, f, LCEModel(0.7, 0.95, 0.5), "arap", 200)
    d = r1["design"]
    assert d["theta"].shape == (len(f),) and len(r1["history"]) > 1 and ctx.events
    assert not r1["stopped"]
    r = pipeline.run_flatten(Ctx(stop_after=3), v, f, LCEModel(0.7, 0.95, 0.5), "arap", 200)
    assert r["stopped"] and len(r["history"]) < len(r1["history"])

    model = LCEModel(0.7, 0.95, 0.5, kappa=0.05)
    r2 = pipeline.run_forward(Ctx(), d, model, v, h=0.5, n_steps=4, multistart=True)
    assert [s for s, _ in r2["frames"]] == pytest.approx([0, 0.25, 0.5, 0.75, 1.0])
    assert set(r2["branches"]) == {"ramp+", "ramp-", "target+", "target-"}
    assert r2["error"]["mean"] >= 0
    r2s = pipeline.run_forward(Ctx(stop_after=2), d, model, v, h=0.5, n_steps=6)
    assert r2s["stopped"] and len(r2s["frames"]) < 7

    ctx = Ctx(stop_after=3)
    r3 = pipeline.run_adjoint(ctx, d, v, model, h=0.5, iters=20)
    assert r3["stopped"] and len(r3["history"]) <= 3
    assert r3["design"]["rms"] <= r3["history"][0]["rms"] + 1e-12

    lev = LCEModel(0.7, 0.95, 0.5, kappa=0.05, levels=[0.7, 0.8, 0.95])
    r4 = pipeline.run_adjoint(Ctx(), d, v, lev, h=0.5, iters=2, quantise=True)
    assert set(np.round(r4["design"]["lam_par"], 6)) <= {0.7, 0.8, 0.95}

    pm = PneumaticModel(1.0, 1.25)
    dp = pipeline.run_flatten(Ctx(), v, f, pm, "arap", 200)["design"]
    r5 = pipeline.run_adjoint(Ctx(), dp, v, pm, h=0.5, iters=2, kappa_range=(-0.1, 0.1))
    k = r5["design"]["kappa"]
    assert k.shape == (len(f),) and np.all((k >= -0.1) & (k <= 0.1))


def test_worker_reports_and_stops():
    w = Worker()

    def job(ctx, n):
        for i in range(n):
            ctx.report(i=i)
            if ctx.stop_requested:
                return "stopped"
            time.sleep(0.01)
        return "done"

    assert w.submit("a", job, 3)
    w.join(5)
    ev = w.poll()
    assert [e[0] for e in ev] == ["progress"] * 3 + ["done"] and ev[-1][2] == "done" and w.name is None
    assert w.submit("b", job, 10_000)
    assert not w.submit("c", job, 1)                                   # one job at a time
    w.stop()
    w.join(5)
    assert w.poll()[-1] == ("done", "b", "stopped")

    def bad(ctx):
        raise RuntimeError("boom")

    w.submit("d", bad)
    w.join(5)
    kind, name, tb = w.poll()[-1]
    assert kind == "error" and "boom" in tb


def test_session_and_presets(tmp_path):
    s = AppState()
    s.target.resolution = 4
    s.load_target()
    s.tool1 = pipeline.run_flatten(Ctx(), s.v, s.f, s.material.model(flatten=True), "arap", 50)
    s.material.lam_min = 0.71
    s.save_session(tmp_path / "s.npz")
    t = AppState()
    t.load_session(tmp_path / "s.npz")
    assert t.material.lam_min == 0.71 and np.allclose(t.v, s.v)
    assert np.allclose(t.design()["theta"], s.design()["theta"])
    paths = s.export(tmp_path / "out")
    assert {p.name for p in paths} >= {"target.obj", "layout.obj", "design.npz", "design.json"}
    s.save_preset("mine", tmp_path / "presets.json")
    s.material.lam_min = 0.5
    s.apply_preset("mine", tmp_path / "presets.json")
    assert s.material.lam_min == 0.71
    s.material.kind = "Pneumatic"
    assert isinstance(s.material.model(), PneumaticModel)
    s.material.kind, s.material.levels = "LCE", "0.7, 0.8"
    assert np.allclose(s.material.model().levels, [0.7, 0.8])


def test_app_on_mock_backend():
    ps = pytest.importorskip("polyscope")
    from idsurf.gui.app import App

    app = App()
    app.state.target.resolution = 4
    app.init("openGL_mock")

    def wait():
        t = time.time()
        while (app.worker.busy or app.worker.name) and time.time() - t < 120:
            ps.frame_tick()
            time.sleep(0.01)
        ps.frame_tick()

    assert ps.has_surface_mesh("target")
    app.run_tool1()
    wait()
    assert app.state.tool1 is not None and ps.has_surface_mesh("flat layout")
    assert ps.has_curve_network("hatching (flat layout)")
    app.state.settings.n_steps = 3
    app.run_tool2()
    wait()
    assert ps.has_surface_mesh("simulated") and len(app.state.tool2["frames"]) == 4
    app.state.settings.adj_iters = 2
    app.run_tool3()
    wait()
    assert app.state.source == "tool3", app.state.message
    for colour in app.views.colour_options():
        app.views.set_colour(colour)
    app.views.sim_mode = "overlay"
    app.views.refresh()
    for _ in range(3):
        ps.frame_tick()
    assert not app.state.message.startswith("ERROR"), app.state.message


def test_stop_interrupts_newton_and_adjoint_mid_solve():
    from idsurf.forward import KoiterModel, LocalAssembler, newton_solve
    v, f = graph_target("sqrt(15**2 - r**2)", "disc", 8.0, 4)
    d = pipeline.run_flatten(Ctx(), v, f, LCEModel(0.7, 0.95, 0.5), "arap", 200)["design"]
    km = KoiterModel(d["u"], d["f"], h=0.5)
    R = km.rest(d["theta"], d["lam_par"], d["lam_perp"], 0.05)
    calls = []
    X, info = newton_solve(LocalAssembler(km), R, km.flat(1e-4), maxit=50, stop=lambda: calls.append(1) or len(calls) > 2)
    assert info["stopped"] and info["it"] == 2 and not info["converged"]

    class Later(Ctx):                                    # stop requested while the first equilibrium is solving
        @property
        def stop_requested(self):
            return len(self.events) >= 2 and time.time() > self.t

    ctx = Later()
    ctx.t = time.time() + 0.2
    model = LCEModel(0.7, 0.95, 0.5, kappa=0.05)
    r = pipeline.run_adjoint(ctx, d, v, model, h=0.5, iters=50, ramp=6)
    assert r["stopped"] and len(r["history"]) < 50 and time.time() - ctx.t < 2.0
    ctx = Later()
    ctx.t = time.time() + 0.2
    r = pipeline.run_forward(ctx, d, model, v, h=0.5, n_steps=30, multistart=True)
    assert r["stopped"] and "target-" not in r["branches"] and time.time() - ctx.t < 2.0


def test_continue_keeps_per_face_kappa_and_device_fallback():
    from idsurf.adjoint import AdjointDesigner
    from idsurf.forward import set_default_device
    import torch
    v, f = graph_target("sqrt(15**2 - r**2)", "disc", 8.0, 4)
    pm = PneumaticModel(1.0, 1.25)
    d = pipeline.run_flatten(Ctx(), v, f, pm, "arap", 200)["design"]
    d["kappa"] = np.linspace(-0.05, 0.05, len(f))
    ad = AdjointDesigner(d, v, pm, h=0.5, kappa_range=(-0.1, 0.1))
    assert np.allclose(ad.unpack(ad.p0)["kappa"].numpy(), d["kappa"])
    expected = "cuda" if torch.cuda.is_available() else "cpu"
    assert set_default_device("cuda") == expected
    assert set_default_device("cpu") == "cpu"
