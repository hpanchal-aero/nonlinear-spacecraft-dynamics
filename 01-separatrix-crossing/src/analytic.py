"""
Analytical polhode results for the torque-free asymmetric rigid body.
Derivation: theory/analytical_results.md.

Notation (all positive for I1 < I2 < I3):
    c1a = |c1| = 1/I2 - 1/I3,   c3a = |c3| = 1/I1 - 1/I2,   c2 = 1/I1 - 1/I3 = c1a + c3a
    dT  = T - T_sep,   T_sep = H^2 / (2 I2)
    A^2 = H^2 + 2 dT / c1a,    B^2 = H^2 - 2 dT / c3a      (h2 oscillates with amplitude min(A, B))
"""
import numpy as np
from scipy.special import ellipkm1


def _constants(body):
    c1a = 1.0 / body.I2 - 1.0 / body.I3
    c3a = 1.0 / body.I1 - 1.0 / body.I2
    return c1a, c3a


def polhode_parameters(body, T, H):
    """Return (region, Omega, kprime2) for the closed polhode of energy T and momentum H."""
    c1a, c3a = _constants(body)
    T_min, T_max = H**2 / (2 * body.I3), H**2 / (2 * body.I1)
    if not (T_min <= T <= T_max):
        raise ValueError(f"T = {T} outside the physical range [{T_min}, {T_max}]")
    dT = T - body.separatrix_energy(H)
    if dT == 0.0:
        raise ValueError("T equals T_sep: the period is infinite on the separatrix")
    A2 = H**2 + 2.0 * dT / c1a
    B2 = H**2 - 2.0 * dT / c3a
    M2 = max(A2, B2)
    kprime2 = 2.0 * abs(dT) * (1.0 / c1a + 1.0 / c3a) / M2
    omega = np.sqrt(M2 * c1a * c3a)
    region = "around axis 1" if dT > 0 else "around axis 3"
    return region, omega, kprime2


def polhode_period(body, T, H):
    """Exact period P = 4 K(k) / Omega of the polhode (also of all components of h)."""
    _, omega, kprime2 = polhode_parameters(body, T, H)
    return 4.0 * ellipkm1(kprime2) / omega


def start_state_h2_zero(body, T, H):
    """Point on the polhode of energy T with h2 = 0 and h1, h3 > 0 (so h2 increases)."""
    c2 = 1.0 / body.I1 - 1.0 / body.I3
    h1 = np.sqrt((2.0 * T - H**2 / body.I3) / c2)
    h3 = np.sqrt((H**2 / body.I1 - 2.0 * T) / c2)
    return np.array([h1, 0.0, h3])
