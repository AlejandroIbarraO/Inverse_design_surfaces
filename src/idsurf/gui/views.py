"""Polyscope structures: the target, the flat layout next to it, the simulated shape, and the hatching on each.

Layout of the scene (z up): the target sits where its coordinates put it, the flat layout lies at the height of the
target's lowest point, to its right (+x), and the simulated shape is rigidly aligned onto the target ("overlay") or
placed to its left ("beside"). All three share the faces, so every per-face field and the hatching show on all of them.
"""
import numpy as np
import polyscope as ps

from ..forward import align
from ..geometry.hatching import as_curve_network, embed, hatch

TARGET, LAYOUT, SIM = "target", "flat layout", "simulated"
GAP = 0.15                                     # gap between the shapes, as a fraction of the target width

# name -> (colour map, range or None)
FIELD_STYLE = {
    "director theta": ("phase", (0.0, np.pi)),
    "lam_par": ("viridis", None),
    "lam_perp": ("viridis", None),
    "fit error": ("reds", None),
    "K (Brioschi)": ("coolwarm", "sym"),
    "kappa": ("coolwarm", "sym"),
    "level": ("viridis", None),
    "K target": ("coolwarm", "sym"),
    "distance to target": ("reds", None),
}


def _range(x, rule):
    if rule is None or not np.any(np.isfinite(x)):
        return None
    if rule == "sym":
        m = float(np.nanpercentile(np.abs(x), 98)) or 1.0
        return (-m, m)
    return rule


def design_fields(design, K_brioschi=None):
    """Per-face fields of a design dict, for colouring."""
    out = {"director theta": design["theta"], "lam_par": design["lam_par"], "lam_perp": design["lam_perp"]}
    if design.get("fit_error") is not None:
        out["fit error"] = design["fit_error"]
    if design.get("kappa") is not None and np.ndim(design["kappa"]) == 1:
        out["kappa"] = design["kappa"]
    if design.get("level") is not None:
        out["level"] = np.asarray(design["level"], float)
    if K_brioschi is not None:
        out["K (Brioschi)"] = K_brioschi
    return out


class Views:
    def __init__(self):
        self.colour = "director theta"         # field shown on every mesh, "none" for plain shading
        self.show = {TARGET: True, LAYOUT: True, SIM: True}
        self.show_hatching = True
        self.sim_mode = "beside"               # "beside" (left of the target) or "overlay" (aligned on it)
        self.v = self.f = None
        self.fields = {}                       # face fields of the active design
        self.target_K = None
        self.sim_X = None
        self.sim_error = None
        self._hatch = None                     # (face, bary)
        self._hatch_n = {}                     # curve network name -> node count
        self._u = None

    # ------------------------------------------------------------------ placement
    def _width(self):
        return float(np.ptp(self.v[:, 0])) or 1.0

    def layout_positions(self, u):
        u = np.asarray(u, float)[:, :2]
        g = GAP * self._width()
        dx = self.v[:, 0].max() + g - u[:, 0].min()
        dy = self.v[:, 1].mean() - u[:, 1].mean()
        return np.c_[u[:, 0] + dx, u[:, 1] + dy, np.full(len(u), self.v[:, 2].min())]

    def sim_positions(self, X):
        Y = align(np.asarray(X, float), self.v)
        if self.sim_mode == "beside":
            Y = Y.copy()
            Y[:, 0] -= self._width() * (1 + GAP)
        return Y

    # ------------------------------------------------------------------ structures
    def set_target(self, v, f, K):
        ps.remove_all_structures()
        self._hatch_n = {}
        self.v, self.f, self.target_K = np.asarray(v, float), np.asarray(f, int), K
        self.fields, self.sim_X, self.sim_error, self._hatch, self._u = {}, None, None, None, None
        m = ps.register_surface_mesh(TARGET, self.v, self.f, color=(0.80, 0.80, 0.85), edge_width=0.5,
                                     smooth_shade=True, enabled=self.show[TARGET])
        self._add_quantities(m, {"K target": (K, "vertices")})
        self.frame()

    def frame(self):
        """Camera from the front and above, framing the target, the layout to its right and room on the left."""
        w = self._width()
        lo, hi = self.v.min(0), self.v.max(0)
        c = 0.5 * (lo + hi)
        c[0] += 0.5 * w * (1 + GAP) if self.sim_mode == "overlay" else 0.0
        c[0] += 0.3 * w                                              # leave room for the panel on the right
        span = 4.4 * w if self.sim_mode == "beside" else 3.0 * w
        ps.look_at(tuple(c + [0.0, -0.7 * span, 0.6 * span]), tuple(c))

    def set_design(self, design, K_brioschi=None, spacing=1.0):
        """Show a design: the flat layout, its fields on every mesh, and the hatching."""
        self._u = np.asarray(design["u"], float)
        self.fields = design_fields(design, K_brioschi)
        self._hatch = hatch(self._u, self.f, design["theta"], spacing)
        self._spacing = spacing
        self.refresh()

    def set_layout_only(self, u):
        """Intermediate layout while Tool 1 runs (no fields yet)."""
        self._u = np.asarray(u, float)
        m = ps.register_surface_mesh(LAYOUT, self.layout_positions(self._u), self.f, color=(0.95, 0.85, 0.65),
                                     edge_width=0.5, enabled=self.show[LAYOUT])
        m.set_back_face_policy("identical")

    def set_sim(self, X, error=None):
        first = self.sim_X is None
        self.sim_X = np.asarray(X, float)
        self.sim_error = error
        if first or not ps.has_surface_mesh(SIM):
            self.refresh()
        else:
            ps.get_surface_mesh(SIM).update_vertex_positions(self.sim_positions(self.sim_X))
            if error is not None:
                self._add_quantities(ps.get_surface_mesh(SIM), {"distance to target": (error, "vertices")})
            self._update_hatching(SIM)

    def clear_sim(self):
        self.sim_X = self.sim_error = None
        self.refresh()

    def refresh(self):
        """(Re)build every structure from the current data."""
        if self.v is None:
            return
        face = {k: (x, "faces") for k, x in self.fields.items()}
        m = ps.register_surface_mesh(TARGET, self.v, self.f, color=(0.80, 0.80, 0.85), edge_width=0.5,
                                     smooth_shade=True, enabled=self.show[TARGET])
        self._add_quantities(m, dict(face, **{"K target": (self.target_K, "vertices")}))
        if getattr(self, "_u", None) is not None:
            m = ps.register_surface_mesh(LAYOUT, self.layout_positions(self._u), self.f, color=(0.95, 0.85, 0.65),
                                         edge_width=0.5, enabled=self.show[LAYOUT])
            m.set_back_face_policy("identical")
            self._add_quantities(m, face)
        elif ps.has_surface_mesh(LAYOUT):
            ps.remove_surface_mesh(LAYOUT)
        if self.sim_X is not None:
            m = ps.register_surface_mesh(SIM, self.sim_positions(self.sim_X), self.f, color=(0.55, 0.75, 0.95),
                                         edge_width=0.5, smooth_shade=True, enabled=self.show[SIM])
            q = dict(face)
            if self.sim_error is not None:
                q["distance to target"] = (self.sim_error, "vertices")
            self._add_quantities(m, q)
        elif ps.has_surface_mesh(SIM):
            ps.remove_surface_mesh(SIM)
        for s in (TARGET, LAYOUT, SIM):
            self._update_hatching(s)

    def _add_quantities(self, mesh, q):
        for name, (x, on) in q.items():
            if x is None:
                continue
            x = np.nan_to_num(np.asarray(x, float), nan=0.0)
            cmap, rule = FIELD_STYLE.get(name, ("viridis", None))
            kw = dict(defined_on=on, cmap=cmap, enabled=(name == self.colour))
            r = _range(x, rule)
            if r is not None:
                kw["vminmax"] = r
            mesh.add_scalar_quantity(name, x, **kw)

    def _positions(self, which):
        if which == TARGET:
            return self.v
        if which == LAYOUT:
            return None if getattr(self, "_u", None) is None else self.layout_positions(self._u)
        return None if self.sim_X is None else self.sim_positions(self.sim_X)

    def _update_hatching(self, which):
        name = f"hatching ({which})"
        P = self._positions(which)
        if self._hatch is None or P is None or not self.show_hatching or len(self._hatch[0]) == 0:
            if ps.has_curve_network(name):
                ps.remove_curve_network(name)
            self._hatch_n.pop(name, None)
            return
        nodes, edges = as_curve_network(embed(*self._hatch, P, self.f))
        if ps.has_curve_network(name) and self._hatch_n.get(name) == len(nodes):
            ps.get_curve_network(name).update_node_positions(nodes)
        else:
            c = ps.register_curve_network(name, nodes, edges, color=(0.15, 0.15, 0.2),
                                          enabled=self.show[which])
            c.set_radius(0.04 * self._spacing, relative=False)
            self._hatch_n[name] = len(nodes)
        ps.get_curve_network(name).set_enabled(self.show[which])

    # ------------------------------------------------------------------ toggles
    def set_colour(self, name):
        self.colour = name
        self.refresh()

    def set_visible(self, which, on):
        self.show[which] = on
        if ps.has_surface_mesh(which):
            ps.get_surface_mesh(which).set_enabled(on)
        self._update_hatching(which)

    def colour_options(self):
        return ["none"] + list(self.fields) + ["K target", "distance to target"]
