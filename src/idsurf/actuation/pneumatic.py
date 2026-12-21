"""Pneumatic plates with embedded channels (baromorphs) printed by embedded direct ink writing.

Inflation stretches the plate by lam_t > 1 perpendicular to the channels and leaves it unstretched along them, so the
director is the channel direction:  a_bar = n n^T + lam_t^2 t t^T.

Strain law (pneumatic draft, fitted on parallel-channel samples): eps_t = lam_t - 1 = m phi psi P*^n, with
phi = 2 R_c / D (in-plane channel density), psi = 2 R_c / H (vertical density), P* = P / mu. Defaults m = n = 2
and the lam_t range are PLACEHOLDERS for your own calibration.

Natural curvature: a vertical offset dz of the channels from the mid-plane makes the plate curl ACROSS the channels on
inflation, b_bar = kappa lam_t^2 t t^T (no n n term: nothing is strained along the channels). Periodic plane-strain
unit-cell FEM (incompressible neo-Hookean, 80 geometries, psi = 0.3-0.6, phi = 0.3-0.75, dz/H <= 0.15) gives

    kappa = C(eps_t) eps_t dz / H^2,   C = 12 / (1 + 0.49 eps_t + 2.63 eps_t^2),   eps_t = lam_t - 1

i.e. the beam eigenstrain-moment result (C = 12) at small strain. dz > 0 (channels towards +z) gives kappa > 0: the
plate curls away from the channels, its -z side concave. `kappa_from_offset` implements it; `kappa` stays a user
input (0 = channels on the mid-plane).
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
    b_coeffs = (0.0, 1.0)         # b_bar = kappa lam_t^2 t t: the offset curls the plate across the channels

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

    # ------------------------------------------------------------------ channel offset -> natural curvature
    @staticmethod
    def kappa_from_offset(lam_t, dz, H):
        """Natural curvature amplitude of a plate of thickness H whose channels sit dz above the mid-plane, at
        transverse stretch lam_t (unit-cell FEM fit, see the module docstring). Scalars or arrays."""
        eps = np.asarray(lam_t, float) - 1.0
        C = 12.0 / (1.0 + 0.49 * eps + 2.63 * eps ** 2)
        return C * eps * np.asarray(dz, float) / np.asarray(H, float) ** 2
