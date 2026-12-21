"""Actuation models: the only place where the material enters.

The flattening tool computes, per face, the singular values (sigma1 >= sigma2) of the map
J = d(layout)/d(target). An actuation model says which singular values it can realise (`target`), and converts a
solved design into rest forms (a_bar, b_bar) for the forward simulation (`rest_forms`).

Inverse-map convention: the layout is the UNACTUATED sheet, the target the actuated one. A sheet that stretches by
lam_par along n and lam_perp across n has inverse singular values 1/lam_par and 1/lam_perp. Subclasses declare
which of the two singular values belongs to the director through `director_axis` (0: largest, 1: smallest).

All material numbers are user inputs. Defaults are placeholders, not measurements.
"""
import numpy as np


def curvature_coeffs(model):
    """Shape of the natural curvature b_bar for the Koiter model (its `nu_b` argument): the model's `b_coeffs`
    (c_n, c_t) if it sets them, else its Poisson ratio `nu` (LCE form), else None (the elastic nu)."""
    if model is None:
        return None
    c = getattr(model, "b_coeffs", None)
    return c if c is not None else getattr(model, "nu", None)


class ActuationModel:
    #: index of the singular value (0 = largest, 1 = smallest) that lies along the director
    director_axis = 0
    #: (c_n, c_t) in b_bar = kappa (c_n lam_par^2 n n + c_t lam_perp^2 t t); None: LCE form (1, -nu)
    b_coeffs = None

    def target(self, sigma):
        """(M,2) current singular values, descending -> (M,2) admissible singular values, descending."""
        raise NotImplementedError

    def stretches(self, sigma_target):
        """(M,2) admissible inverse singular values -> (lam_par, lam_perp) forward stretches per face."""
        s = np.asarray(sigma_target, float)
        i = self.director_axis
        return 1.0 / s[:, i], 1.0 / s[:, 1 - i]

    def natural_curvature_amplitude(self, n_faces):
        """kappa per face (curvature of the rest form). Zero unless the model sets it."""
        return np.zeros(n_faces)

    def rest_forms(self, theta, lam_par, lam_perp, kappa=None, nu=0.3):
        from ..geometry.restforms import rest_metric, natural_curvature
        a = rest_metric(theta, lam_par, lam_perp)
        k = self.natural_curvature_amplitude(len(np.atleast_1d(theta))) if kappa is None else kappa
        shape = self.b_coeffs if self.b_coeffs is not None else nu
        return a, natural_curvature(theta, lam_par, lam_perp, k, shape)

    @staticmethod
    def _desc(s):
        return np.sort(s, axis=1)[:, ::-1]


class Isometric(ActuationModel):
    """No stretch: local-global becomes ARAP (as-rigid-as-possible) flattening."""

    def target(self, sigma):
        return np.ones_like(sigma)


class FixedStretch(ActuationModel):
    """Same singular values (s1, s2) on every face, applied in descending order."""

    def __init__(self, s1=1.2, s2=0.8):
        self.s1, self.s2 = s1, s2

    def target(self, sigma):
        return self._desc(np.tile([self.s1, self.s2], (sigma.shape[0], 1)))


class ClampedStretch(ActuationModel):
    """Clip each singular value into [lo_i, hi_i]."""

    def __init__(self, lo=(1.0, 1.0), hi=(1.0, 1.0)):
        self.lo, self.hi = np.asarray(lo, float), np.asarray(hi, float)

    def target(self, sigma):
        return self._desc(np.clip(sigma, self.lo, self.hi))
