"""
Weakly perturbed rigid body: a small body-fixed periodic torque.

    dh/dt = h x omega + tau(t),     tau(t) = eps * g * cos(omega_f * t + phase)

g = (g1, g2, g3) is a fixed direction in the body frame (principal axes).
First-order theory (theory/perturbation_theory.md): the function
    S(h) = 2T - |h|^2/I2 = c3a h1^2 - c1a h3^2
vanishes on the separatrix and is conserved without torque. With torque,
    dS/dt = 2 (c3a h1 tau1 - c1a h3 tau3),
so S is conserved exactly under a torque along axis 2.
Predictions below are for the separatrix arc with signs (h1, h3, h2) = (+, +, increasing).
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad


@dataclass(frozen=True)
class PeriodicTorque:
    direction: tuple   # (g1, g2, g3) in the body frame
    eps: float         # amplitude
    omega_f: float     # forcing frequency
    phase: float = 0.0

    def value(self, t):
        g = np.asarray(self.direction, dtype=float)
        return self.eps * np.cos(self.omega_f * t + self.phase) * g


def make_rhs(body, torque):
    """Right-hand side of the perturbed equations, for scipy's solve_ivp."""
    def rhs(t, h):
        return body.rhs(t, h) + torque.value(t)
    return rhs


def _constants(body, H):
    c3a = 1.0 / body.I1 - 1.0 / body.I2
    c1a = 1.0 / body.I2 - 1.0 / body.I3
    a = (body.I3 - body.I2) * body.I1
    b = (body.I2 - body.I1) * body.I3
    lam = body.saddle_growth_rate(H)
    A = H * np.sqrt(a / (a + b))
    B = H * np.sqrt(b / (a + b))
    return c3a, c1a, A, B, lam


def separatrix_arc_state(body, H, t):
    """Exact unperturbed separatrix arc, t = 0 at mid-flip (h2 = 0). Shape (3,) or (3, N)."""
    _, _, A, B, lam = _constants(body, H)
    t = np.asarray(t, dtype=float)
    sech = 1.0 / np.cosh(lam * t)
    return np.array([A * sech, H * np.tanh(lam * t), B * sech])


def delta_S_finite_window(body, H, direction, eps, omega_f, psi, L):
    """First-order change in S over t in [-L, L] along the unperturbed arc; psi = phase at mid-flip."""
    c3a, c1a, A, B, lam = _constants(body, H)
    g1, _, g3 = direction

    def integrand(tp):
        sech = 1.0 / np.cosh(lam * tp)
        return 2.0 * eps * np.cos(omega_f * tp + psi) * (c3a * g1 * A * sech - c1a * g3 * B * sech)

    val, _ = quad(integrand, -L, L, limit=400)
    return val


def delta_S_infinite_window(body, H, direction, eps, omega_f, psi):
    """Closed form for the whole flip (L -> infinity)."""
    c3a, c1a, A, B, lam = _constants(body, H)
    g1, _, g3 = direction
    C = c3a * g1 * A - c1a * g3 * B
    return 2.0 * eps * C * (np.pi / lam) / np.cosh(np.pi * omega_f / (2.0 * lam)) * np.cos(psi)
