"""Target surfaces from a height expression z = f(x, y), for quick experiments without an OBJ file.

The expression is plain Python/numpy syntax in the variables x, y and r = sqrt(x^2 + y^2), for example
``0.05 * (x**2 - y**2)`` (saddle), ``sqrt(15**2 - r**2)`` (spherical cap) or ``2 * cos(r / 3)``. Only arithmetic,
numbers, x, y, r, pi, e and the functions in FUNCTIONS are accepted: the expression is checked before it is evaluated,
so it cannot run arbitrary code.
"""
import ast

import numpy as np

from .mesh import make_grid, orient_ccw, polar_disc

FUNCTIONS = {
    "sin": np.sin, "cos": np.cos, "tan": np.tan, "arcsin": np.arcsin, "arccos": np.arccos, "arctan": np.arctan,
    "arctan2": np.arctan2, "sinh": np.sinh, "cosh": np.cosh, "tanh": np.tanh, "exp": np.exp, "log": np.log,
    "sqrt": np.sqrt, "abs": np.abs, "sign": np.sign, "minimum": np.minimum, "maximum": np.maximum,
    "where": np.where, "clip": np.clip,
}
CONSTANTS = {"pi": np.pi, "e": np.e}
VARIABLES = ("x", "y", "r")
EXAMPLES = {
    "spherical cap": "sqrt(15**2 - r**2)",
    "saddle": "0.04 * (x**2 - y**2)",
    "paraboloid": "-0.03 * r**2",
    "cone": "-0.4 * r",
    "ripple": "1.5 * cos(r / 2)",
    "monkey saddle": "0.002 * (x**3 - 3 * x * y**2)",
    "gaussian bump": "6 * exp(-r**2 / 40)",
}

_NODES = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Call, ast.Name, ast.Load, ast.Constant, ast.Compare,
          ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.Mod, ast.FloorDiv, ast.USub, ast.UAdd,
          ast.Lt, ast.LtE, ast.Gt, ast.GtE, ast.Eq, ast.NotEq)


def parse_height(expr):
    """Check `expr` and return a function h(x, y) -> z (vectorised). Raises ValueError on anything not allowed."""
    try:
        tree = ast.parse(expr.strip(), mode="eval")
    except SyntaxError as err:
        raise ValueError(f"syntax error in {expr!r}: {err.msg}") from None
    names = set(FUNCTIONS) | set(CONSTANTS) | set(VARIABLES)
    for node in ast.walk(tree):
        if not isinstance(node, _NODES):
            raise ValueError(f"not allowed in a height expression: {type(node).__name__}")
        if isinstance(node, ast.Name) and node.id not in names:
            raise ValueError(f"unknown name {node.id!r}; use x, y, r, pi, e or one of {sorted(FUNCTIONS)}")
        if isinstance(node, ast.Call) and not (isinstance(node.func, ast.Name) and node.func.id in FUNCTIONS):
            raise ValueError("only the listed numpy functions can be called")
        if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float)):
            raise ValueError("only numeric constants are allowed")
    code = compile(tree, "<height>", "eval")

    def h(x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        env = dict(FUNCTIONS, **CONSTANTS, x=x, y=y, r=np.hypot(x, y))
        with np.errstate(all="ignore"):
            z = eval(code, {"__builtins__": {}}, env)                 # noqa: S307 (checked above)
        return np.broadcast_to(np.asarray(z, float), x.shape).copy()

    return h


def graph_target(expr, domain="disc", size=10.0, resolution=12):
    """Triangle mesh of z = f(x, y) over a disc of radius `size` (`resolution` rings) or a square of side
    2 * size (`resolution` + 1 vertices per side), centred at the origin. Returns V (N,3), F (M,3).
    Raises ValueError if the expression is invalid or not finite on the domain."""
    h = parse_height(expr)
    resolution = max(int(resolution), 2)
    if domain == "disc":
        V2, F = polar_disc(R=size, n_rings=resolution, n_inner=6)
    elif domain == "square":
        V2, F = make_grid(resolution + 1, size=2.0 * size)
        F = orient_ccw(V2, F)
    else:
        raise ValueError("domain must be 'disc' or 'square'")
    V2 = np.asarray(V2, float)[:, :2]
    z = h(V2[:, 0], V2[:, 1])
    if not np.all(np.isfinite(z)):
        raise ValueError(f"{expr!r} is not finite everywhere on the {domain} of size {size}")
    return np.c_[V2, z], np.asarray(F, int)
