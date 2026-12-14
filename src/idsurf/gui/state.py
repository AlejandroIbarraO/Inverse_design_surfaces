"""Everything the GUI knows: inputs (target, material, tool settings) and results of the three tools.

No polyscope here. Units are millimetres throughout (target coordinates, thickness h, curvature in 1/mm).
"""
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from ..actuation import LCEModel, PneumaticModel
from ..geometry import angle_deficit, face_areas, spherical_cap
from ..geometry.targets import graph_target
from ..io import read_obj, write_obj

PRESETS_FILE = Path.home() / ".idsurf" / "materials.json"     # local only: calibrations never go in the repository


@dataclass
class Material:
    """Actuation model inputs. Every default is a PLACEHOLDER: enter your own calibration."""
    kind: str = "LCE"                       # "LCE" or "Pneumatic"
    lam_min: float = 0.70                   # LCE: strongest contraction along the director
    lam_max: float = 0.95                   # LCE: weakest contraction
    nu_lce: float = 0.5                     # LCE: transverse exponent, lam_perp = lam^-nu
    kappa: float = 0.0                      # natural curvature amplitude (1/mm), both models
    levels: str = ""                        # LCE: discrete lam values, e.g. "0.706, 0.75, 0.813"
    lam_t_min: float = 1.0                  # pneumatic: transverse stretch range
    lam_t_max: float = 1.25
    h: float = 0.5                          # sheet thickness (mm), Tools 2 and 3
    nu_plate: float = 0.3                   # Poisson ratio of the plate in the Koiter energy

    def levels_array(self):
        txt = self.levels.replace(";", ",").strip()
        if not txt:
            return None
        return np.array([float(x) for x in txt.split(",") if x.strip()])

    def model(self, flatten=False):
        """ActuationModel. flatten=True drops the natural curvature (Tool 1 only uses the metric)."""
        kappa = 0.0 if flatten else self.kappa
        if self.kind == "LCE":
            return LCEModel(lam_min=self.lam_min, lam_max=self.lam_max, nu=self.nu_lce, kappa=kappa,
                            levels=self.levels_array())
        return PneumaticModel(lam_t_min=self.lam_t_min, lam_t_max=self.lam_t_max, kappa=kappa)


@dataclass
class TargetSettings:
    source: str = "expression"              # "expression", "cap" or "obj"
    expr: str = "sqrt(15**2 - r**2)"
    domain: str = "disc"                    # "disc" or "square"
    size: float = 10.0                      # disc radius / half side (mm)
    resolution: int = 10
    obj_path: str = ""


@dataclass
class Settings:
    flatten_init: str = "arap"
    flatten_iters: int = 400
    flatten_tol: float = 1e-9
    n_steps: int = 12
    sign: int = 1
    multistart: bool = False
    adj_iters: int = 40
    adj_kappa_free: bool = False            # pneumatic: free curvature per face (channel offset)
    adj_kappa_lo: float = -0.1
    adj_kappa_hi: float = 0.1
    adj_fix_stretch: bool = False
    adj_ramp: int = 0
    use_gpu: bool = False                   # per-face Hessian blocks on CUDA (Tools 2 and 3)
    reuse: int = 5                          # Newton keeps a factorised Hessian up to this many iterations (0 = full)
    a_s: float = 2.0
    a_theta: float = 0.02
    a_kappa: float = 0.5
    hatch_spacing: float = 0.0              # 0 = automatic (mean edge length)
    export_dir: str = "idsurf_output"


@dataclass
class AppState:
    target: TargetSettings = field(default_factory=TargetSettings)
    material: Material = field(default_factory=Material)
    settings: Settings = field(default_factory=Settings)
    v: np.ndarray = None                    # target vertices (N,3)
    f: np.ndarray = None                    # faces (M,3)
    name: str = ""
    tool1: dict = None                      # run_flatten result
    tool2: dict = None                      # run_forward result
    tool3: dict = None                      # run_adjoint result
    source: str = "tool1"                   # design used by Tool 2 and the hatching: "tool1" or "tool3"
    message: str = ""

    # ------------------------------------------------------------------ target
    def load_target(self):
        """Build the target from the settings. Clears every result. Raises ValueError with a readable message."""
        t = self.target
        if t.source == "expression":
            v, f = graph_target(t.expr, t.domain, t.size, t.resolution)
            name = f"z = {t.expr}"
        elif t.source == "cap":
            v, f = spherical_cap(Rs=t.size, half_angle=np.pi / 5, n_rings=t.resolution)
            name = f"spherical cap R = {t.size:g}"
        else:
            p = Path(t.obj_path).expanduser()
            if not p.is_file():
                raise ValueError(f"no such file: {p}")
            v, f = read_obj(str(p))
            name = p.name
        if len(f) == 0:
            raise ValueError("the target has no faces")
        self.v, self.f, self.name = np.asarray(v, float), np.asarray(f, int), name
        self.tool1 = self.tool2 = self.tool3 = None
        self.source = "tool1"

    def target_curvature(self):
        """Gaussian curvature per vertex (angle deficit / one third of the incident area), NaN on the boundary."""
        A = np.bincount(self.f.ravel(), weights=np.repeat(face_areas(self.v, self.f) / 3, 3), minlength=len(self.v))
        return angle_deficit(self.v, self.f) / np.maximum(A, 1e-300)

    def mean_edge(self):
        e = self.v[self.f] - self.v[self.f][:, [1, 2, 0]]
        return float(np.linalg.norm(e, axis=2).mean())

    def hatch_spacing(self):
        return self.settings.hatch_spacing if self.settings.hatch_spacing > 0 else 0.4 * self.mean_edge()

    # ------------------------------------------------------------------ designs
    def design(self, source=None):
        """The design of Tool 1 or Tool 3 (None if that tool has not run)."""
        source = source or self.source
        r = self.tool3 if source == "tool3" else self.tool1
        return None if r is None else r["design"]

    def kappa_range(self):
        s = self.settings
        return (s.adj_kappa_lo, s.adj_kappa_hi) if s.adj_kappa_free else None

    # ------------------------------------------------------------------ presets (local file)
    @staticmethod
    def load_presets(path=PRESETS_FILE):
        try:
            return json.loads(Path(path).read_text())
        except (OSError, ValueError):
            return {}

    def save_preset(self, name, path=PRESETS_FILE):
        presets = self.load_presets(path)
        presets[name] = asdict(self.material)
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text(json.dumps(presets, indent=2))

    def apply_preset(self, name, path=PRESETS_FILE):
        known = set(asdict(Material()))
        self.material = Material(**{k: v for k, v in self.load_presets(path)[name].items() if k in known})

    # ------------------------------------------------------------------ session and export
    def save_session(self, path):
        """Inputs and results in one .npz (arrays) with the settings as JSON inside."""
        arrays = {}
        if self.v is not None:
            arrays.update(v=self.v, f=self.f)
        for tool in ("tool1", "tool3"):
            d = self.design(tool)
            if d is not None:
                for k, x in d.items():
                    if x is not None:
                        arrays[f"{tool}_{k}"] = np.asarray(x)
        if self.tool2 is not None:
            arrays["tool2_X"] = self.tool2["X"]
        meta = dict(target=asdict(self.target), material=asdict(self.material), settings=asdict(self.settings),
                    name=self.name, source=self.source)
        arrays["meta"] = np.array(json.dumps(meta))
        np.savez_compressed(path, **arrays)

    def load_session(self, path):
        z = np.load(path, allow_pickle=False)
        meta = json.loads(str(z["meta"]))
        self.target = TargetSettings(**meta["target"])
        self.material = Material(**meta["material"])
        self.settings = Settings(**meta["settings"])
        self.name, self.source = meta["name"], meta.get("source", "tool1")
        self.v = z["v"] if "v" in z else None
        self.f = z["f"] if "f" in z else None
        self.tool1 = self.tool2 = self.tool3 = None
        for tool in ("tool1", "tool3"):
            d = {k[len(tool) + 1:]: z[k] for k in z.files if k.startswith(tool + "_")}
            if d:
                setattr(self, tool, dict(design=d, history=[]))
        if "tool2_X" in z:
            self.tool2 = dict(X=z["tool2_X"], frames=[(1.0, z["tool2_X"])], branches={}, error=None, chosen="saved")
        if self.source == "tool3" and self.tool3 is None:
            self.source = "tool1"

    def export(self, folder=None):
        """Write the target, layout and simulated shape (OBJ) and the active design (npz + JSON). Returns the paths."""
        out = Path(folder or self.settings.export_dir).expanduser()
        out.mkdir(parents=True, exist_ok=True)
        paths = []
        if self.v is not None:
            write_obj(str(out / "target.obj"), self.v, self.f)
            paths.append(out / "target.obj")
        d = self.design()
        if d is not None:
            write_obj(str(out / "layout.obj"), np.c_[d["u"], np.zeros(len(d["u"]))], d["f"])
            np.savez(out / "design.npz", **{k: np.asarray(x) for k, x in d.items() if x is not None})
            summary = dict(source=self.source, model=asdict(self.material), faces=int(len(d["f"])),
                           lam_par=[float(np.min(d["lam_par"])), float(np.max(d["lam_par"]))],
                           lam_perp=[float(np.min(d["lam_perp"])), float(np.max(d["lam_perp"]))])
            (out / "design.json").write_text(json.dumps(summary, indent=2))
            paths += [out / "layout.obj", out / "design.npz", out / "design.json"]
        if self.tool2 is not None:
            write_obj(str(out / "simulated.obj"), self.tool2["X"], self.f)
            paths.append(out / "simulated.obj")
        return paths
