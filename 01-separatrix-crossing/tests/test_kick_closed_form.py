"""
Stage 5, check V9 (no ODE integration):
  (a) the quadrature in delta_S_finite_window does not depend on the size of eps
      (guards against the default absolute tolerance of scipy.quad being too loose);
  (b) the finite-window kick converges to the closed form (pi/lam) sech(pi Omega / (2 lam)) as the
      window L grows, with truncation error shrinking roughly like exp(-lam L).

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_kick_closed_form.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from model import RigidBody  # noqa: E402
from perturbed import _constants, delta_S_finite_window, delta_S_infinite_window  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
G = (1.0, 0.0, 0.0)
OMEGAS = [0.1, 0.3, 0.6, 1.0]
LAM = BODY.saddle_growth_rate(H0)


def window_tight(om, L):
    """Same integral as delta_S_finite_window (eps = 1, psi = 0) with strict tolerances."""
    c3a, c1a, A, B, lam = _constants(BODY, H0)

    def f(t):
        return 2.0 * np.cos(om * t) * c3a * G[0] * A / np.cosh(lam * t)

    val, _ = quad(f, -L, L, limit=4000, epsabs=1e-13, epsrel=1e-12)
    return val


def test_v9a_quadrature_independent_of_eps():
    print(f"\n{'Omega':>6s} {'(eps=1e-7)/1e-7':>16s} {'eps=1':>14s} {'strict quad':>14s} {'rel diff':>10s}")
    for om in OMEGAS:
        small = delta_S_finite_window(BODY, H0, G, 1e-7, om, 0.0, 12.0) / 1e-7
        one = delta_S_finite_window(BODY, H0, G, 1.0, om, 0.0, 12.0)
        strict = window_tight(om, 12.0)
        rel = abs(small - strict) / abs(strict)
        print(f"{om:6.2f} {small:16.8e} {one:14.8e} {strict:14.8e} {rel:10.1e}")
        assert rel < 1e-6 and abs(one - strict) / abs(strict) < 1e-6


def test_v9b_window_converges_to_closed_form():
    Ls = (12.0, 24.0, 48.0, 96.0)
    print(f"\nrelative difference |window - closed form| / |closed form|; "
          f"exp(-lam L) = " + ", ".join(f"{np.exp(-LAM * L):.1e}" for L in Ls))
    print(f"{'Omega':>6s} {'closed form':>13s} " + " ".join(f"{'L=' + str(int(L)):>10s}" for L in Ls))
    for om in OMEGAS:
        closed = delta_S_infinite_window(BODY, H0, G, 1.0, om, 0.0)
        rels = [abs(window_tight(om, L) - closed) / abs(closed) for L in Ls]
        print(f"{om:6.2f} {closed:13.6e} " + " ".join(f"{r:10.2e}" for r in rels))
        assert rels[-1] < 1e-6, f"Omega = {om}: not converged at L = 96"
        assert rels[-1] < rels[0]
