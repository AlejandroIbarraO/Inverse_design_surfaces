"""Pneumatic plates with embedded channels (baromorphs) printed by embedded direct ink writing.

Inflation stretches the plate by lam_t > 1 perpendicular to the channels and leaves it unstretched along them, so the
director is the channel direction:  a_bar = n n^T + lam_t^2 t t^T.

Strain law (pneumatic draft, fitted on parallel-channel samples): eps_t = lam_t - 1 = m phi psi P*^n, with
phi = 2 R_c / D (in-plane channel density), psi = 2 R_c / H (vertical density), P* = P / mu. Defaults m = n = 2
and the lam_t range are PLACEHOLDERS for your own calibration.

Natural curvature: a vertical offset of the channels from the mid-plane makes the plate curl on inflation. The
offset -> kappa relation is not modelled yet; `kappa` is a user input (0 = channels on the mid-plane).
"""
from dataclasses import dataclass

import numpy as np

from .base import ActuationModel


@dataclass
class PneumaticModel(ActuationModel):
    lam_t_min: float = 1.0        # PLACEHOLDER
    lam_t_max: float = 1.15       # PLACEHOLDER
    m: float = 2.0                # PLACEHOLDER strain-law prefactor
    n: float = 2.0                # PLACEHOLDER pressure exponent
    kappa: float = 0.0            # PLACEHOLDER natural curvature amplitude

    director_axis = 0             # inverse singular values: 1 along the channels (largest), 1/lam_t across

    def __post_init__(self):
        if not (1.0 <= self.lam_t_min <= self.lam_t_max):
            raise ValueError("need 1 <= lam_t_min <= lam_t_max")

    def target(self, sigma):
        s2 = np.clip(sigma[:, 1], 1.0 / self.lam_t_max, 1.0 / self.lam_t_min)
        return np.stack([np.ones(len(sigma)), s2], axis=1)

    def natural_curvature_amplitude(self, n_faces):
        return np.full(n_faces, float(self.kappa))

    # ------------------------------------------------------------------ strain law
    def lam_t(self, R_c, D, H, P_star):
        """Transverse stretch for channel radius R_c, spacing D, plate thickness H and normalised pressure P*."""
        phi, psi = 2 * np.asarray(R_c, float) / D, 2 * np.asarray(R_c, float) / H
        return 1.0 + self.m * phi * psi * np.asarray(P_star, float) ** self.n

    def channel_radius(self, lam_t, D, H, P_star):
        """Inverse of lam_t(): R_c = 0.5 sqrt((lam_t - 1) D H / (m P*^n))."""
        eps = np.maximum(np.asarray(lam_t, float) - 1.0, 0.0)
        return 0.5 * np.sqrt(eps * D * H / (self.m * np.asarray(P_star, float) ** self.n))
