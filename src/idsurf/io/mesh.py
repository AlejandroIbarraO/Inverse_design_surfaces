"""Minimal Wavefront OBJ reader and writer (no compiled dependency)."""
import numpy as np


def read_obj(filename):
    """Vertices (N,3) and triangles (M,3) of an OBJ file. Polygons are fan-triangulated."""
    v, f = [], []
    with open(filename) as fh:
        for line in fh:
            t = line.split()
            if not t:
                continue
            if t[0] == "v":
                v.append([float(x) for x in t[1:4]])
            elif t[0] == "f":
                idx = [int(x.split("/")[0]) for x in t[1:]]
                idx = [i - 1 if i > 0 else len(v) + i for i in idx]   # negative indices are relative
                f += [[idx[0], idx[i], idx[i + 1]] for i in range(1, len(idx) - 1)]
    return np.asarray(v, float), np.asarray(f, int)


def write_obj(filename, V, F):
    """Write vertices (N,2|3) and triangles (M,3). 2D vertices get z = 0."""
    V = np.asarray(V, float)
    if V.shape[1] == 2:
        V = np.c_[V, np.zeros(len(V))]
    with open(filename, "w") as fh:
        fh.writelines(f"v {a:.9g} {b:.9g} {c:.9g}\n" for a, b, c in V)
        fh.writelines(f"f {a + 1} {b + 1} {c + 1}\n" for a, b, c in np.asarray(F, int))
    return filename
