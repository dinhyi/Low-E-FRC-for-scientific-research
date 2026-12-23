"""Single source for the pressure, density and flux derivative (SI, eV)."""
from abc import ABC, abstractmethod
from dataclasses import dataclass

import numpy as np
from scipy.constants import mu_0 as MU0, proton_mass as MP, elementary_charge as QE

RS, NP, TI, TE = 0.40, 2.e21, 750., 150.
NB = NP / 10
PB, DP = NB * QE * (TI + TE), (NP - NB) * QE * (TI + TE)


class PressureLaw(ABC):
    @abstractmethod
    def value(self, u):
        """Dimensionless excess pressure f."""

    @abstractmethod
    def slope(self, u):
        """df/du, NOT dp/dpsi."""

    @abstractmethod
    def curvature(self, u):
        """d²f/du²."""

    def both(self, u):
        return self.value(u), self.slope(u)

    def pressure(self, u):
        return PB + DP * self.value(u)

    def density(self, u):
        return NB + (NP - NB) * self.value(u)

    @property
    def sep_ratio(self):
        return float(self.density(0.) / NP)


class HillLaw(PressureLaw):
    b = 0.

    def value(self, u):
        return np.maximum(0., u)

    def slope(self, u):
        return np.asarray(np.asarray(u) > 0, dtype=float)

    def curvature(self, u):
        # No ordinary second derivative on the current sheet.
        return np.where(np.asarray(u) == 0, np.nan, 0.)


@dataclass(frozen=True)
class SmoothSOLLaw(PressureLaw):
    b: float

    def __post_init__(self):
        if not 0 < self.b < 1:
            raise ValueError("SOL half width must be in (0,1)")

    def _t(self, u):
        return np.clip(.5 + np.asarray(u) / (2 * self.b), 0., 1.)

    def value(self, u):
        t = self._t(u)
        return np.where(np.asarray(u) >= self.b, u, self.b * t**3 * (2 - t))

    def slope(self, u):
        t = self._t(u)
        return t*t*(3 - 2*t)

    def curvature(self, u):
        t = self._t(u)
        return 3*t*(1-t)/self.b


def law_for(b):
    return HillLaw() if b == 0 else SmoothSOLLaw(float(b))
