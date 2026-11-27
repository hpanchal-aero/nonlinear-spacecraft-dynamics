"""
Bao and Neishtadt (SIAM J. Appl. Dyn. Syst. 18(1), 150-171, 2019; arXiv:1712.05357): rotation of a body with
slowly changing geometry of masses.  Equation of motion in the frame of principal axes (their Eq. 4):
    dG/dt = G x ( I^-1(tau) G - eps f(tau) ),   d tau / dt = eps,   I = diag(A, B, C),  A > B > C.
Their (x, y, z) axes carry (A, B, C). Our (I1, I2, I3) = (C, B, A); the proper rotation G = M h, M = [[0,0,1],[0,-1,0],[1,0,0]].
D2, D3: libration around +/- the A axis (sign of G1); D1, D4: circulation around +/- the C axis.
The action is computed here by quadrature of the area between the orbit and L = 0, NOT from their elliptic-integral formula.
Model used for the validation: A = 3, C = 1, |G| = 1, B(tau) = B0 - DB tau (B decreases, so dS/dtau > 0).
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

A, C, G = 3.0, 1.0, 1.0
B0, DB = 2.0, 0.6


def B_of(tau):
    return B0 - DB * tau


def k_of(tau):
    B = B_of(tau)
    return np.sqrt((1.0 / B - 1.0 / A) / (1.0 / C - 1.0 / A))


def sep_area(tau):
    """S = area of each of D2, D3 (their Eq. 8)."""
    return 4.0 * G * np.arcsin(k_of(tau))


def theta_of(tau, h=1e-6):
    """Theta = (1/2) dS/dtau."""
    return 0.5 * (sep_area(tau + h) - sep_area(tau - h)) / (2.0 * h)


def area_under_orbit(energy, tau):
    """2 pi I: area between the orbit H0 = energy and L = 0 over l in [0, 2 pi] (domain D1, L >= 0)."""
    B = B_of(tau)

    def L_of_l(l):
        a = np.sin(l) ** 2 / A + np.cos(l) ** 2 / B
        return np.sqrt(max((2.0 * energy - a * G**2) / (1.0 / C - a), 0.0))

    val, _ = quad(L_of_l, 0.0, 0.5 * np.pi, epsabs=1e-13, epsrel=1e-13, limit=400)
    return 4.0 * val


def energy_for_area(area, tau=0.0):
    B = B_of(tau)
    lo = G**2 / (2.0 * B) * (1.0 + 1e-12)
    hi = G**2 / (2.0 * C) * (1.0 - 1e-12)
    return brentq(lambda e: area_under_orbit(e, tau) - area, lo, hi, xtol=1e-15, rtol=1e-14)


def capture_probabilities(theta, rho):
    """(P_{1,2}, P_{1,3}) from their Eqs. 16-18; for rho < 0 the labels of D2 and D3 are exchanged."""
    r = abs(2.0 * rho) / theta
    if r < 1.0:
        p2, p3 = (1.0 + r) / 2.0, (1.0 - r) / 2.0
    else:
        k = int(np.floor((r + 1.0) / 2.0))  # (2k - 1) <= r < (2k + 1)
        if k % 2 == 1:
            p2, p3 = ((2 * k + 1) - r) / 2.0, (r - (2 * k - 1)) / 2.0
        else:
            p2, p3 = (r - (2 * k - 1)) / 2.0, ((2 * k + 1) - r) / 2.0
    return (p3, p2) if rho < 0 else (p2, p3)


def initial_state(energy, l, tau=0.0):
    """Point of D1 (L > 0) with kinetic energy `energy` and Andoyer-Deprit angle l, |G| = G."""
    B = B_of(tau)
    a = np.sin(l) ** 2 / A + np.cos(l) ** 2 / B
    L = np.sqrt((2.0 * energy - a * G**2) / (1.0 / C - a))
    s = np.sqrt(G**2 - L**2)
    return np.array([s * np.sin(l), s * np.cos(l), L])


def make_rhs(eps, f):
    f = np.asarray(f, dtype=float)

    def rhs(t, y):
        B = B_of(eps * t)
        w = np.array([y[0] / A, y[1] / B, y[2] / C]) - eps * f
        return np.cross(y, w)

    return rhs


def excess_energy(t, y, eps):
    """E = kinetic energy minus the separatrix energy G^2 / (2 B(tau)); E > 0 in D1 and D4, E < 0 in D2 and D3."""
    B = B_of(eps * t)
    return 0.5 * (y[0] ** 2 / A + y[1] ** 2 / B + y[2] ** 2 / C) - 0.5 * float(y @ y) / B
