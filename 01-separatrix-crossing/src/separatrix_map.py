"""
Separatrix map for the rigid body with a small body-fixed periodic torque (axes 1 and 3).

Orbits start at a linger midpoint with S0 = 2 dT > 0 (orbit around +e1, h2 > 0, h3 = 0).
Per flip n, with centre time t_c and torque phase psi = omega t_c + phase:
    S_n = S_{n-1} + K cos(psi)                 first-order kick, closed form (theory/perturbation_theory.md)
    t_c -> t_c + T_half(S_n)                   exact half-period of the orbit with energy S_n (theory/analytical_results.md)
K = 2 eps (c3a g1 A - c1a g3 sigma3 B) (pi/lam) sech(pi omega / (2 lam)).
For axis 3, sigma3 = sign of h3 at the flip centre alternates between flips (starting with -1 because the
orbit starts at h2 > 0, h3 = 0, and h2 must decrease through the first flip).
Nothing is fitted. A 'crossing' is S_n <= 0 at a linger midpoint within the observation window tobs.
"""
import numpy as np

from analytic import polhode_period
from perturbed import _constants


def half_period(body, H, S):
    """Time between consecutive flip centres for an orbit with S = 2 (T - T_sep), S != 0."""
    return 0.5 * polhode_period(body, body.separatrix_energy(H) + 0.5 * S, H)


def kick_amplitude(body, H, axis, eps, omega, sigma3=1.0):
    c3a, c1a, A, B, lam = _constants(body, H)
    pref = 2.0 * eps * (np.pi / lam) / np.cosh(np.pi * omega / (2.0 * lam))
    if axis == 1:
        return pref * c3a * A
    if axis == 3:
        return -pref * c1a * B * sigma3
    if axis == 2:
        return 0.0
    raise ValueError("axis must be 1, 2 or 3")


def run_map(body, H, axis, eps, omega, phase, dT, tobs, frozen=False, alternate=True,
            n_flips=None, max_flips=100000):
    """
    Iterate the map. Returns (S, t_c, t_mid, crossed, t_cross):
      S      : S0 followed by S after each flip;
      t_c    : flip-centre times;
      t_mid  : time of the linger midpoint after each flip;
      crossed: True if some S_n <= 0 with its midpoint time <= tobs; t_cross is that time (nan otherwise).
    frozen=True keeps the period at T_half(S0) (no feedback of S onto the phase); alternate=False keeps
    sigma3 = -1 at every flip (negative control for the sign-alternation hypothesis).
    """
    if dT <= 0.0:
        raise ValueError("the map is implemented for dT > 0 (orbit around axis 1)")
    S = 2.0 * dT
    T0 = half_period(body, H, S)
    t_c = 0.5 * T0
    sigma3 = -1.0
    Ss, tcs, tms = [S], [], []
    for _ in range(n_flips if n_flips is not None else max_flips):
        psi = omega * t_c + phase
        S_new = S + kick_amplitude(body, H, axis, eps, omega, sigma3) * np.cos(psi)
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
