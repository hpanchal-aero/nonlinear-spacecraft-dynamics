"""
Checks of the Bao-Neishtadt implementation (src/bao_neishtadt.py).

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_bao_neishtadt.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from bao_neishtadt import (A, B_of, C, G, area_under_orbit, capture_probabilities,  # noqa: E402
                           make_rhs, sep_area, theta_of)
from model import RigidBody  # noqa: E402


def test_quadrature_action_equals_separatrix_area():
    print()
    for tau in (0.0, 0.3, 0.6):
        S = sep_area(tau)
        area = area_under_orbit(G**2 / (2.0 * B_of(tau)) * (1.0 + 1e-10), tau)
        print(f"tau = {tau}: S = {S:.9f}, quadrature area just above the separatrix = {area:.9f}, relative {abs(area - S) / S:.1e}")
        assert abs(area - S) / S < 1e-6
    print(f"S(0) = {sep_area(0.0):.12f}, 2 pi / 3 = {2 * np.pi / 3:.12f} (Stage 2: 4 arctan(1/sqrt(3)))")
    assert abs(sep_area(0.0) - 2.0 * np.pi / 3.0) < 1e-12
    top = area_under_orbit(G**2 / (2.0 * C) * (1.0 - 1e-12), 0.0)
    assert abs(top - 2.0 * np.pi * G) < 1e-6


def test_probability_formulas():
    theta = 0.6
    for rho in np.linspace(-1.5, 1.5, 61):
        p2, p3 = capture_probabilities(theta, rho)
        assert abs(p2 + p3 - 1.0) < 1e-12 and -1e-12 <= p2 <= 1.0 + 1e-12
        q2, q3 = capture_probabilities(theta, -rho)
        assert abs(p2 - q3) < 1e-12
    assert capture_probabilities(theta, 0.0) == (0.5, 0.5)
    for r in (1.0, 3.0, 5.0):  # branches meet continuously at integer r = 2 rho / Theta
        lo = capture_probabilities(theta, 0.5 * theta * (r - 1e-9))[0]
        hi = capture_probabilities(theta, 0.5 * theta * (r + 1e-9))[0]
        assert abs(lo - hi) < 1e-6, f"discontinuity at r = {r}"
    print("\nprobability formulas: sum to 1, antisymmetric under rho -> -rho, continuous at r = 1, 3, 5")


def test_rhs_equals_body_model_under_proper_rotation():
    M = np.array([[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]])
    assert abs(np.linalg.det(M) - 1.0) < 1e-14
    body = RigidBody(1.0, 2.0, 3.0)  # (I1, I2, I3) = (C, B(0), A)
    rhs = make_rhs(0.0, (0.0, 0.0, 0.0))
    rng = np.random.default_rng(1)
    worst = 0.0
    for _ in range(20):
        g = rng.normal(size=3)
        worst = max(worst, np.max(np.abs(rhs(0.0, g) - M @ body.rhs(0.0, M.T @ g))))
    print(f"\nmax |paper rhs - M (our rhs)(M^T G)| = {worst:.2e}")
    assert worst < 1e-14


def test_momentum_magnitude_conserved():
    eps, f = 2e-3, (0.3, 0.2, 0.3)
    y0 = np.array([0.5, 0.6, np.sqrt(1 - 0.25 - 0.36)])
    sol = solve_ivp(make_rhs(eps, f), (0.0, 200.0), y0, method="DOP853", rtol=1e-11, atol=1e-13)
    dev = np.max(np.abs(np.linalg.norm(sol.y, axis=0) - 1.0))
    print(f"\nmax ||G| - 1| over 200 time units: {dev:.2e}")
    assert dev < 1e-9
