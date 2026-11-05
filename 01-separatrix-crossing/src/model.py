"""
Physical model: torque-free asymmetric rigid body in angular-momentum form.

State: h = (h1, h2, h3), the angular momentum expressed in the body frame
(principal axes), with principal moments of inertia I1 < I2 < I3.
Equations (see theory/governing_equations.md, Section 3):
    dh1/dt = (1/I3 - 1/I2) h2 h3
    dh2/dt = (1/I1 - 1/I3) h3 h1
    dh3/dt = (1/I2 - 1/I1) h1 h2
Normalised units are used: only the ratios of I1, I2, I3 and the size H of the
angular momentum matter physically.
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class RigidBody:
    I1: float
    I2: float
    I3: float

    def __post_init__(self):
        if not (0.0 < self.I1 < self.I2 < self.I3):
            raise ValueError("Require 0 < I1 < I2 < I3 (strictly asymmetric body)")

    # Constant coefficients of the three equations
    @property
    def c1(self) -> float:
        return 1.0 / self.I3 - 1.0 / self.I2

    @property
    def c2(self) -> float:
        return 1.0 / self.I1 - 1.0 / self.I3

    @property
    def c3(self) -> float:
        return 1.0 / self.I2 - 1.0 / self.I1

    def rhs(self, t: float, h) -> np.ndarray:
        """Time derivative of h. The system is autonomous, so t is not used."""
        h1, h2, h3 = h
        return np.array([self.c1 * h2 * h3, self.c2 * h3 * h1, self.c3 * h1 * h2])

    # Invariants (work for h of shape (3,) or (3, N))
    def kinetic_energy(self, h) -> np.ndarray:
        h = np.asarray(h)
        return 0.5 * (h[0] ** 2 / self.I1 + h[1] ** 2 / self.I2 + h[2] ** 2 / self.I3)

    @staticmethod
    def momentum_magnitude(h) -> np.ndarray:
        return np.sqrt(np.sum(np.asarray(h) ** 2, axis=0))

    # Quantities that define the separatrix (derived in Sections 5 to 6)
    def separatrix_energy(self, H: float) -> float:
        """Energy level of the separatrix for angular momentum magnitude H."""
        return H**2 / (2.0 * self.I2)

    def separatrix_slope(self) -> float:
        """s in the separatrix planes h3 = +/- s h1."""
        return float(np.sqrt((self.I2 - self.I1) * self.I3 / ((self.I3 - self.I2) * self.I1)))

    def saddle_growth_rate(self, H: float) -> float:
        """lambda: exponential growth rate near the intermediate-axis equilibrium."""
        return float(
            H / self.I2 * np.sqrt((self.I3 - self.I2) * (self.I2 - self.I1) / (self.I1 * self.I3))
        )
