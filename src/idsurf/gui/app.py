"""idsurf GUI: target -> material -> Tool 1 (flatten) -> Tool 2 (forward) -> Tool 3 (adjoint) -> export.

    idsurf-gui                 # or: python -m idsurf.gui
    idsurf-gui my_target.obj

The panel on the right walks through the pipeline from top to bottom; every step can be re-run on its own. The
tools run in a background thread, so the window stays live and shows the solvers' progress; "Stop" ends a run at its
next step and keeps what it has. Units are millimetres.
"""
import sys
import traceback

import numpy as np
import polyscope as ps
import polyscope.imgui as psim

import torch

from ..forward import set_default_device, shape_error
from ..geometry.targets import EXAMPLES
from . import pipeline
from .state import AppState
from .views import LAYOUT, SIM, TARGET, Views
from .worker import Worker

RED = (1.0, 0.45, 0.4, 1.0)
GREY = (0.65, 0.65, 0.65, 1.0)
GREEN = (0.5, 0.9, 0.5, 1.0)
OPEN = psim.ImGuiTreeNodeFlags_DefaultOpen
INITS = ["arap", "lscm", "harmonic", "pca"]


def _f32(x):
    return np.asarray(x, dtype=np.float32)


class App:
    def __init__(self, state=None):
        self.state = state or AppState()
        self.worker = Worker()
        self.views = Views()
        self.stage, self.fraction = "", 0.0
        self.lg_energy, self.adj_rms = [], []
        self.ramp_index = 0
        self.preset_name = "my material"
        self.preset_choice = 0
        self.session_path = "idsurf_session.npz"
        self.example_choice = 0

    # ================================================================== setup
    def init(self, backend=None):
        ps.set_program_name("idsurf")
        ps.set_print_prefix("[idsurf] ")
        if backend is None:
            ps.init()
        else:
            ps.init(backend)
        ps.set_up_dir("z_up")
        ps.set_front_dir("neg_y_front")
        ps.set_ground_plane_mode("shadow_only")
        ps.set_user_callback(self.callback)
        if self.state.settings.use_gpu:
            self.state.settings.use_gpu = set_default_device("cuda") != "cpu"
        if self.state.v is None:
            self.load_target()

    def run(self):
        ps.show()

    # ================================================================== actions
    def say(self, text, error=False):
        self.state.message = ("ERROR: " if error else "") + text

    def load_target(self):
        try:
            self.state.load_target()
        except ValueError as err:
            self.say(str(err), error=True)
            return
        s = self.state
        self.lg_energy, self.adj_rms = [], []
        self.views.set_target(s.v, s.f, s.target_curvature())
        self.say(f"target: {s.name}, {len(s.v)} vertices, {len(s.f)} faces")

    def _model(self, flatten=False):
        try:
            return self.state.material.model(flatten=flatten)
        except ValueError as err:
            self.say(f"material: {err}", error=True)
            return None

    def run_tool1(self):
        s, m = self.state, self._model(flatten=True)
        if s.v is None or m is None:
            return
        self.lg_energy = []
        self.worker.submit("tool1", pipeline.run_flatten, s.v, s.f, m, s.settings.flatten_init,
                           s.settings.flatten_iters, s.settings.flatten_tol)

    def run_tool2(self):
        s, m = self.state, self._model()
        d = s.design()
        if d is None or m is None:
            self.say("run Tool 1 first", error=True)
            return
        st = s.settings
        self.worker.submit("tool2", pipeline.run_forward, d, m, s.v, s.material.h, s.material.nu_plate, st.n_steps,
                           st.sign, st.multistart, st.reuse)

    def run_tool3(self, start="tool1", quantise=False):
        s, m = self.state, self._model()
        d = s.design(start)
        if d is None or m is None:
            self.say("run Tool 1 first", error=True)
            return
        if quantise and (s.material.kind != "LCE" or m.levels is None):
            self.say("quantising needs an LCE material with levels", error=True)
            return
        st = s.settings
        self.adj_rms = []
        self.worker.submit("tool3", pipeline.run_adjoint, d, s.v, m, s.material.h, s.material.nu_plate, st.adj_iters,
                           s.kappa_range(), st.adj_fix_stretch, st.adj_ramp, st.a_s, st.a_theta, st.a_kappa, quantise,
                           st.reuse)

    def show_design(self):
        s = self.state
        d = s.design()
        if d is None:
            return
        K = s.tool1.get("K_brioschi") if s.source == "tool1" else None
        self.views.set_design(d, K, s.hatch_spacing())

    def show_sim(self, X):
        e = shape_error(X, self.state.v)
        self.views.set_sim(X, e["per_vertex"])
        return e

    # ================================================================== worker events
    def poll(self):
        for kind, name, payload in self.worker.poll():
            if kind == "progress":
                self._safe(self._progress, name, payload)
            elif kind == "done":
                self.stage, self.fraction = "", 0.0
                self._safe(self._done, name, payload)
            else:
                self.stage, self.fraction = "", 0.0
                print(payload, file=sys.stderr)
                self.say(f"{name} failed: {payload.strip().splitlines()[-1]}", error=True)

    def _safe(self, fn, *args):
        """Apply one event; a display error must not drop the events after it."""
        try:
            fn(*args)
        except Exception:
            traceback.print_exc()
            self.say(traceback.format_exc().strip().splitlines()[-1], error=True)

    def _progress(self, name, p):
        self.stage = p.get("stage", self.stage)
        self.fraction = p.get("fraction", self.fraction)
        if name == "tool1":
            if p.get("energy") is not None:
                self.lg_energy.append(np.log10(max(p["energy"], 1e-300)))
            if p.get("u") is not None:
                self.views.set_layout_only(p["u"])
        elif name == "tool2" and p.get("X") is not None:
            self.views.set_sim(p["X"])
        elif name == "tool3" and p.get("record") is not None:
            self.adj_rms.append(p["record"]["rms"])
            self.views.set_sim(p["X"])

    def _done(self, name, r):
        s = self.state
        if name == "tool1":
            s.tool1, s.tool2, s.source = r, None, "tool1"
            self.views.clear_sim()
            self.show_design()
            d = r["design"]
            self.say(f"Tool 1: {len(r['history'])} iterations, fit error median {np.median(d['fit_error']):.2e}"
                     + (" (stopped)" if r["stopped"] else ""))
        elif name == "tool2":
            s.tool2 = r
            self.ramp_index = len(r["frames"]) - 1
            e = self.show_sim(r["X"])
            conv = "converged" if r["info"].get("converged") else "NOT converged"
            self.say(f"Tool 2 ({r['chosen']}): mean distance {e['mean']:.4g} mm, {conv}"
                     + (" (stopped)" if r["stopped"] else ""))
        elif name == "tool3":
            h = r["history"]
            if not h:
                self.say("Tool 3 stopped before its first evaluation finished; nothing changed")
                return
            s.tool3, s.source = r, "tool3"
            self.show_design()
            self.show_sim(r["design"]["X"])
            self.say(f"Tool 3: rms {h[0]['rms']:.4g} -> {r['design']['rms']:.4g} mm in {len(h)} evaluations"
                     + (" (stopped)" if r["stopped"] else "") + ". Run Tool 2 on it to check the ramp from flat.")

    # ================================================================== GUI
    def callback(self):
        try:
            self.poll()
            psim.PushItemWidth(170)
            self.panel_status()
            busy = self.worker.busy
            psim.BeginDisabled(busy)
            self.panel_target()
            self.panel_material()
            self.panel_tool1()
            self.panel_tool2()
            self.panel_tool3()
            self.panel_export()
            psim.EndDisabled()
            self.panel_display()
            psim.PopItemWidth()
        except Exception:                                            # never take the window down
            traceback.print_exc()
            self.say(traceback.format_exc().strip().splitlines()[-1], error=True)

    def panel_status(self):
        if self.worker.busy:
            psim.Text(f"Running {self.worker.name}: {self.stage}  ({self.worker.elapsed:.0f} s)")
            psim.ProgressBar(float(np.clip(self.fraction, 0, 1)))
            if psim.Button("Stop"):
                self.worker.stop()
        if self.state.message:
            col = RED if self.state.message.startswith("ERROR") else GREEN
            psim.PushTextWrapPos(0.0)
            psim.TextColored(col, self.state.message)
            psim.PopTextWrapPos()
        psim.Separator()

    # ------------------------------------------------------------------ 1. target
    def panel_target(self):
        if not psim.CollapsingHeader("1. Target", OPEN):
            return
        t = self.state.target
        for src, label in (("expression", "z = f(x, y)"), ("cap", "spherical cap"), ("obj", "OBJ file")):
            if psim.RadioButton(label, t.source == src):
                t.source = src
            psim.SameLine()
        psim.NewLine()
        if t.source == "expression":
            _, t.expr = psim.InputText("z =", t.expr)
            names = ["examples..."] + list(EXAMPLES)
            ch, i = psim.Combo("##examples", 0, names)
            if ch and i > 0:
                t.expr = EXAMPLES[names[i]]
            psim.TextColored(GREY, "variables x, y, r; sin cos exp sqrt tanh ... (numpy)")
            ch, i = psim.Combo("domain", ["disc", "square"].index(t.domain), ["disc", "square"])
            t.domain = ["disc", "square"][i]
            _, t.size = psim.InputFloat("radius / half side (mm)", t.size, 1.0, 5.0)
            _, t.resolution = psim.InputInt("resolution", t.resolution)
        elif t.source == "cap":
            _, t.size = psim.InputFloat("sphere radius (mm)", t.size, 1.0, 5.0)
            _, t.resolution = psim.InputInt("rings", t.resolution)
        else:
            _, t.obj_path = psim.InputText("path", t.obj_path)
        t.resolution = int(np.clip(t.resolution, 2, 80))
        if psim.Button("Load target"):
            self.load_target()
        s = self.state
        if s.v is not None:
            psim.TextColored(GREY, f"{s.name}: {len(s.v)} vertices, {len(s.f)} faces, "
                             f"mean edge {s.mean_edge():.3g} mm")

    # ------------------------------------------------------------------ 2. material
    def panel_material(self):
        if not psim.CollapsingHeader("2. Material", OPEN):
            return
        m = self.state.material
        kinds = ["LCE", "Pneumatic"]
        _, i = psim.Combo("actuation", kinds.index(m.kind), kinds)
        m.kind = kinds[i]
        if m.kind == "LCE":
            _, m.lam_min = psim.InputFloat("lam min", m.lam_min, 0.01)
            _, m.lam_max = psim.InputFloat("lam max", m.lam_max, 0.01)
            _, m.nu_lce = psim.InputFloat("nu (lam_perp = lam^-nu)", m.nu_lce, 0.05)
            _, m.levels = psim.InputText("levels (optional)", m.levels)
        else:
            _, m.lam_t_min = psim.InputFloat("lam_t min", m.lam_t_min, 0.01)
            _, m.lam_t_max = psim.InputFloat("lam_t max", m.lam_t_max, 0.01)
        _, m.kappa = psim.InputFloat("natural curvature kappa (1/mm)", m.kappa, 0.01, 0.1, "%.4f")
        _, m.h = psim.InputFloat("thickness h (mm)", m.h, 0.1)
        _, m.nu_plate = psim.InputFloat("plate Poisson ratio", m.nu_plate, 0.05)
        psim.TextColored(GREY, "defaults are placeholders: enter your calibration")
        if psim.TreeNode("presets (saved on this computer)"):
            _, self.preset_name = psim.InputText("name", self.preset_name)
            if psim.Button("Save preset"):
                self.state.save_preset(self.preset_name)
                self.say(f"preset '{self.preset_name}' saved")
            presets = list(self.state.load_presets())
            if presets:
                self.preset_choice = min(self.preset_choice, len(presets) - 1)
                _, self.preset_choice = psim.Combo("saved", self.preset_choice, presets)
                psim.SameLine()
                if psim.Button("Load"):
                    self.state.apply_preset(presets[self.preset_choice])
                    self.say(f"preset '{presets[self.preset_choice]}' loaded")
            psim.TreePop()

    # ------------------------------------------------------------------ 3. Tool 1
    def panel_tool1(self):
        if not psim.CollapsingHeader("3. Tool 1: flatten", OPEN):
            return
        st = self.state.settings
        _, i = psim.Combo("initial flattening", INITS.index(st.flatten_init), INITS)
        st.flatten_init = INITS[i]
        _, st.flatten_iters = psim.InputInt("local-global iterations", st.flatten_iters, 50)
        st.flatten_iters = max(st.flatten_iters, 1)
        if psim.Button("Run Tool 1"):
            self.run_tool1()
        if self.lg_energy:
            psim.PlotLines("log10 energy", _f32(self.lg_energy), graph_size=(0, 60))
        r = self.state.tool1
        if r is not None:
            d = r["design"]
            psim.TextColored(GREY, f"lam_par [{d['lam_par'].min():.3f}, {d['lam_par'].max():.3f}]  "
                             f"lam_perp [{d['lam_perp'].min():.3f}, {d['lam_perp'].max():.3f}]")
            fe = d.get("fit_error")
            if fe is not None:
                psim.TextColored(GREY, f"fit error median {np.median(fe):.2e}, max {np.max(fe):.2e}")

    # ------------------------------------------------------------------ 4. Tool 2
    def panel_tool2(self):
        if not psim.CollapsingHeader("4. Tool 2: forward simulation", OPEN):
            return
        s, st = self.state, self.state.settings
        self._gpu_option()
        self._source_selector()
        _, st.n_steps = psim.InputInt("ramp steps", st.n_steps)
        st.n_steps = max(st.n_steps, 1)
        _, up = psim.Checkbox("dome up at start", st.sign > 0)
        st.sign = 1 if up else -1
        _, st.multistart = psim.Checkbox("multistart (both domes, from target)", st.multistart)
        if psim.Button("Run Tool 2"):
            self.run_tool2()
        r = s.tool2
        if r is None:
            return
        frames = r.get("frames") or []
        if len(frames) > 1:
            ch, self.ramp_index = psim.SliderInt("actuation ramp", self.ramp_index, 0, len(frames) - 1,
                                                 f"s = {frames[min(self.ramp_index, len(frames) - 1)][0]:.2f}")
            if ch:
                self.show_sim(frames[self.ramp_index][1])
        if r.get("error") is not None:
            e = r["error"]
            psim.TextColored(GREY, f"distance to target: mean {e['mean']:.4g}, rms {e['rms']:.4g}, max {e['max']:.4g}")
        if len(r.get("branches", {})) > 1:
            psim.Text("branches (lowest energy is the most stable):")
            for lab, b in r["branches"].items():
                txt = f"{lab}: E {b['E']:.4g}, " + ("ok" if b["converged"] else "not converged")
                if b.get("mean") is not None:
                    txt += f", mean dist {b['mean']:.3g}"
                if psim.RadioButton(txt, r["chosen"] == lab):
                    r["chosen"], r["X"] = lab, b["X"]
                    r["frames"] = b["frames"] or [(1.0, b["X"])]
                    self.ramp_index = len(r["frames"]) - 1
                    r["error"] = self.show_sim(b["X"])

    def _gpu_option(self):
        st = self.state.settings
        _, st.reuse = psim.InputInt("Newton: reuse Hessian up to (iterations, 0 = full)", st.reuse)
        st.reuse = max(st.reuse, 0)
        if not torch.cuda.is_available():
            psim.TextColored(GREY, "GPU: not available (CPU build of PyTorch or no CUDA device)")
            return
        ch, st.use_gpu = psim.Checkbox(f"use GPU ({torch.cuda.get_device_name(0)}) for Tools 2 and 3", st.use_gpu)
        if ch:
            set_default_device("cuda" if st.use_gpu else "cpu")

    def _source_selector(self):
        s = self.state
        if s.tool3 is None:
            return
        ch, i = psim.Combo("design", ["tool1", "tool3"].index(s.source), ["Tool 1 design", "Tool 3 design"])
        if ch:
            s.source = ["tool1", "tool3"][i]
            self.show_design()

    # ------------------------------------------------------------------ 5. Tool 3
    def panel_tool3(self):
        if not psim.CollapsingHeader("5. Tool 3: adjoint design", OPEN):
            return
        s, st = self.state, self.state.settings
        _, st.adj_iters = psim.InputInt("iterations", st.adj_iters, 10)
        st.adj_iters = max(st.adj_iters, 1)
        label = "free curvature per face (channel offset)" if s.material.kind == "Pneumatic" else \
            "free curvature per face"
        _, st.adj_kappa_free = psim.Checkbox(label, st.adj_kappa_free)
        if st.adj_kappa_free:
            _, st.adj_kappa_lo = psim.InputFloat("kappa min (1/mm)", st.adj_kappa_lo, 0.01, 0.1, "%.4f")
            _, st.adj_kappa_hi = psim.InputFloat("kappa max (1/mm)", st.adj_kappa_hi, 0.01, 0.1, "%.4f")
        _, st.adj_fix_stretch = psim.Checkbox("keep stretches fixed (director only)", st.adj_fix_stretch)
        _, st.adj_ramp = psim.InputInt("ramp steps per equilibrium (0 = warm start)", st.adj_ramp)
        st.adj_ramp = max(st.adj_ramp, 0)
        if psim.TreeNode("regularisation"):
            _, st.a_s = psim.InputFloat("stretch smoothness", st.a_s, 0.1)
            _, st.a_theta = psim.InputFloat("director smoothness", st.a_theta, 0.01, 0.1, "%.4f")
            _, st.a_kappa = psim.InputFloat("curvature smoothness", st.a_kappa, 0.1)
            psim.TreePop()
        if psim.Button("Run from Tool 1"):
            self.run_tool3("tool1")
        if s.tool3 is not None:
            psim.SameLine()
            if psim.Button("Continue from best"):
                self.run_tool3("tool3")
        if s.material.kind == "LCE" and s.material.levels.strip():
            src = "tool3" if s.tool3 is not None else "tool1"
            if psim.Button("Quantise to levels + re-optimise director"):
                self.run_tool3(src, quantise=True)
        if self.adj_rms:
            psim.PlotLines("rms distance", _f32(self.adj_rms), graph_size=(0, 60),
                           overlay_text=f"{self.adj_rms[-1]:.4g}")

    # ------------------------------------------------------------------ 6. export
    def panel_export(self):
        if not psim.CollapsingHeader("6. Export"):
            return
        st = self.state.settings
        _, st.export_dir = psim.InputText("folder", st.export_dir)
        if psim.Button("Export OBJ + design"):
            paths = self.state.export()
            self.say(f"wrote {len(paths)} files to {st.export_dir}")
        psim.SameLine()
        if psim.Button("Screenshot"):
            ps.screenshot()
            self.say("screenshot saved in the working folder")
        _, self.session_path = psim.InputText("session file", self.session_path)
        if psim.Button("Save session"):
            self.state.save_session(self.session_path)
            self.say(f"session saved to {self.session_path}")
        psim.SameLine()
        if psim.Button("Load session"):
            self.load_session(self.session_path)

    def load_session(self, path):
        try:
            self.state.load_session(path)
        except (OSError, KeyError, ValueError) as err:
            self.say(f"could not load {path}: {err}", error=True)
            return
        s = self.state
        if s.v is None:
            return
        self.views.set_target(s.v, s.f, s.target_curvature())
        self.show_design()
        if s.tool2 is not None:
            self.show_sim(s.tool2["X"])
        self.say(f"session loaded: {s.name}")

    # ------------------------------------------------------------------ display
    def panel_display(self):
        if not psim.CollapsingHeader("Display", OPEN):
            return
        v = self.views
        for which in (TARGET, LAYOUT, SIM):
            ch, on = psim.Checkbox(which, v.show[which])
            if ch:
                v.set_visible(which, on)
            if which != SIM:
                psim.SameLine()
        ch, on = psim.Checkbox("hatching along the director", v.show_hatching)
        if ch:
            v.show_hatching = on
            v.refresh()
        st = self.state.settings
        ch, st.hatch_spacing = psim.InputFloat("hatch spacing (mm, 0 = auto)", st.hatch_spacing, 0.1)
        if ch:
            st.hatch_spacing = max(st.hatch_spacing, 0.0)
            self.show_design()
        opts = v.colour_options()
        i = opts.index(v.colour) if v.colour in opts else 0
        ch, i = psim.Combo("colour by", i, opts)
        if ch:
            v.set_colour(opts[i])
        modes = ["beside", "overlay"]
        ch, i = psim.Combo("simulated shape", modes.index(v.sim_mode), ["beside the target", "aligned on the target"])
        if ch:
            v.sim_mode = modes[i]
            v.refresh()
            v.frame()


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    app = App()
    if argv and argv[0] in ("-h", "--help"):
        print(__doc__)
        return
    if argv:
        app.state.target.source, app.state.target.obj_path = "obj", argv[0]
    app.init()
    app.run()


if __name__ == "__main__":
    main()
