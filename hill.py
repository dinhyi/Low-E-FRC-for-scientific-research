"""Spherical Hill FRC. SI except eV for temperature and mWb where labelled."""
from dataclasses import dataclass, asdict
import math

import numpy as np
from scipy.constants import elementary_charge as Q, proton_mass as MP, mu_0 as MU, c as C


@dataclass(frozen=True)
class Hill:
    radius: float = 0.4
    peak: float = 2e21
    ti: float = 750.0
    fraction: float = 0.10
    # Only the dipole tail is screened. This is a periodic model, not a vessel.
    screen_start: float = 0.52
    screen_end: float = 0.76
    half_box: float = 0.80

    def __post_init__(self):
        if not (0 < self.radius < self.screen_start < self.screen_end < self.half_box):
            raise ValueError("separatrix, screening layer and box must be nested")
        if not (0 < self.fraction < 1 and 0 < self.peak < math.inf and 0 < self.ti < 1e5):
            raise ValueError("invalid density, background fraction or temperature")

    @property
    def te(self):
        return self.ti / 5

    @property
    def bg(self):
        return self.fraction * self.peak

    @property
    def bc(self):
        return math.sqrt(8 * MU * Q * (self.ti + self.te) * (self.peak - self.bg) / 5)

    @property
    def flux(self):
        return math.pi * self.bc * self.radius**2 / 4

    def density(self, r, z):
        u = (r / self.radius)**2
        return self.bg + (self.peak - self.bg) * 4 * u * np.maximum(0, 1-u-(z/self.radius)**2)

    def potential_factor(self, r, z):
        # A=(-y F, x F, 0), psi=r^2 F, poloidal flux=2*pi*psi.
        R = np.hypot(r, z)
        a = self.radius
        u = np.clip((R-self.screen_start)/(self.screen_end-self.screen_start), 0, 1)
        w = 1 - u**3 * (10 - 15*u + 6*u**2)
        return self.bc * np.where(R < a, 0.5*((R/a)**2-1),
                                  (1-w*(a/np.maximum(R,a))**3)/3)

    def report(self):
        return {**asdict(self), "te_eV": self.te, "n_bg_m3": self.bg,
                "length_m": 2*self.radius, "elongation": 1.0,
                "radius_O_m": self.radius/math.sqrt(2), "center_Bz_T": -self.bc,
                "uniform_Bz_T": 2*self.bc/3, "closed_flux_mWb": 1000*self.flux,
                "mean_inside_m3": self.bg + (self.peak-self.bg)*16/35,
                "ion_thermal_speed_1D_ms": math.sqrt(Q*self.ti/MP),
                "ion_skin_depth_peak_m": math.sqrt(MP/(MU*self.peak*Q**2)),
                "gyroperiod_at_center_s": 2*math.pi*MP/(Q*self.bc),
                "thermal_gyroradius_at_center_m": math.sqrt(2*MP*Q*self.ti)/(Q*self.bc),
                "edge_scale_m": self.radius*self.fraction/(8*(1-self.fraction)),
                "alfven_time_reference_s": self.radius*math.sqrt(MU*MP*self.peak)/self.bc}

