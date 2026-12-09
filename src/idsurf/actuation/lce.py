"""Liquid crystal elastomer sheets printed by direct ink writing (director = print direction).

On actuation the sheet contracts by lam < 1 along the director and elongates by lam^-nu across it, and it curls
with a natural curvature kappa (b_bar = kappa (lam^2 n n - nu lam^-2nu t t)).

Placeholders: lam_min, lam_max, nu, kappa and the optional discrete `levels` must come from your own calibration
(e.g. free strips printed with a uniform director). When only a few process settings are available (for example
one lam per layer height), pass them as `levels`: the flattening tool works with the continuous range and a later
quantisation step snaps lam to the levels.
"""
from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

from .base import ActuationModel


@dataclass
class LCEModel(ActuationModel):
    lam_min: float = 0.7          # PLACEHOLDER: strongest contraction available
    lam_max: float = 0.9          # PLACEHOLDER: weakest contraction available
    nu: float = 0.5               # PLACEHOLDER: transverse exponent (0.5 = thin incompressible sheet)
    kappa: float = 0.0            # PLACEHOLDER: natural curvature amplitude (1/length), 0 = none
    levels: Optional[Sequence[float]] = field(default=None)   # optional discrete lam values

    director_axis = 0             # inverse singular value 1/lam > 1 is the largest

    def __post_init__(self):
        if not (0 < self.lam_min <= self.lam_max):
            raise ValueError("need 0 < lam_min <= lam_max")
        if self.levels is not None:
            self.levels = np.sort(np.asarray(self.levels, float))

    def target(self, sigma):
        s1 = np.clip(sigma[:, 0], 1.0 / self.lam_max, 1.0 / self.lam_min)
        return np.stack([s1, s1 ** (-self.nu)], axis=1)

    def natural_curvature_amplitude(self, n_faces):
        return np.full(n_faces, float(self.kappa))

    def quantise(self, lam):
        """Nearest discrete level for each lam (identity when no levels are set). Returns (index, lam_level)."""
        lam = np.asarray(lam, float)
        if self.levels is None:
            return np.zeros(lam.shape, int), lam
        k = np.argmin(np.abs(lam[..., None] - self.levels), axis=-1)
        return k, self.levels[k]
