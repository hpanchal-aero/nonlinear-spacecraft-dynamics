"""
Separatrix map for an arbitrary body-fixed torque direction g = (g1, 0, g3) (1-3 plane).
Generalises separatrix_map.run_map (which handles axes 1, 2, 3); the loop is the same, only the kick differs:
    K_n = 2 eps (pi/lam) sech(pi omega / (2 lam)) * (c3a g1 A - c1a g3 sigma3_n B),
sigma3_n alternating from flip to flip, starting with -1. See theory/perturbation_theory.md.
Orbits start at a linger midpoint with S0 = 2 dT > 0 (orbit around +e1, h2 > 0, h3 = 0). Nothing is fitted.
"""
import numpy as np

from perturbed import _constants
from separatrix_map import half_period


def kick_direction(body, H, g, eps, omega, sigma3):
    c3a, c1a, A, B, lam = _constants(body, H)
    pref = 2.0 * eps * (np.pi / lam) / np.cosh(np.pi * omega / (2.0 * lam))
    return pref * (c3a * g[0] * A - c1a * g[2] * sigma3 * B)


def run_map_dir(body, H, g, eps, omega, phase, dT, tobs, frozen=False, alternate=True,
                n_flips=None, max_flips=100000):
    """Returns (S, t_c, t_mid, crossed, t_cross) exactly as separatrix_map.run_map."""
    if dT <= 0.0:
        raise ValueError("the map is implemented for dT > 0 (orbit around axis 1)")
    S = 2.0 * dT
    T0 = half_period(body, H, S)
    t_c = 0.5 * T0
    sigma3 = -1.0
    Ss, tcs, tms = [S], [], []
    for _ in range(n_flips if n_flips is not None else max_flips):
        psi = omega * t_c + phase
        S_new = S + kick_direction(body, H, g, eps, omega, sigma3) * np.cos(psi)
        tcs.append(t_c)
        Ss.append(S_new)
        if S_new <= 0.0:
            t_mid = t_c + (0.5 * half_period(body, H, S_new) if S_new < 0.0 else 0.0)
            tms.append(t_mid)
            return Ss, tcs, tms, bool(t_mid <= tobs), t_mid
        T = T0 if frozen else half_period(body, H, S_new)
        t_mid = t_c + 0.5 * T
        tms.append(t_mid)
        if t_mid > tobs:
            return Ss, tcs, tms, False, np.nan
        t_c += T
        S = S_new
        if alternate:
            sigma3 = -sigma3
    return Ss, tcs, tms, False, np.nan
