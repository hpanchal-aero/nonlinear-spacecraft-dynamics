"""
Stage 4, check V7: exact polhode period (Jacobi elliptic functions) versus the integrator.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_period.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from analytic import polhode_parameters, polhode_period, start_state_h2_zero  # noqa: E402
from model import RigidBody  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
T_SEP = BODY.separatrix_energy(H0)
LAM = BODY.saddle_growth_rate(H0)
# Energy offsets dT = T - T_sep. Allowed range here: -0.0833 < dT < +0.25.
DELTAS = [0.2, 0.05, 1e-2, 1e-4, -0.06, -0.02, -1e-2, -1e-4]


def measure_period(T):
    """Integrate from h2 = 0; the first two zero crossings of h2 are at P/2 and P."""
    P = polhode_period(BODY, T, H0)
    h0 = start_state_h2_zero(BODY, T, H0)
    sol = solve_ivp(BODY.rhs, (0.0, 1.3 * P), h0, method="DOP853", rtol=1e-13, atol=1e-15,
                    events=lambda t, h: h[1])
    te = sol.t_events[0]
    ye = sol.y_events[0]
    keep = te > 1e-9  # an event is reported at t = 0 because h2(0) = 0; discard it
    return P, h0, te[keep], ye[keep]


def test_v7_period_matches_integrator():
    print(f"\nlambda = {LAM:.6f}; separatrix asymptote: P ~ (2/lambda) ln(1/|dT|) = "
          f"{2 / LAM:.4f} ln(1/|dT|)")
    print(f"{'dT':>9s} {'region':>14s} {'k prime^2':>10s} {'P formula':>11s} {'P numeric':>11s} "
          f"{'rel err P':>10s} {'rel err P/2':>11s} {'recurrence':>11s} {'P-asymptote':>12s}")
    for dT in DELTAS:
        T = T_SEP + dT
        region, _, kp2 = polhode_parameters(BODY, T, H0)
        P, h0, te, ye = measure_period(T)
        assert len(te) >= 2, f"dT = {dT}: fewer than two zero crossings found"
        err_P = abs(te[1] - P) / P
        err_half = abs(2.0 * te[0] - P) / P
        recur = np.max(np.abs(ye[1] - h0))  # full state returns after one period
        asym = P - (2.0 / LAM) * np.log(1.0 / abs(dT))
        print(f"{dT:9.1e} {region:>14s} {kp2:10.2e} {P:11.5f} {te[1]:11.5f} "
              f"{err_P:10.1e} {err_half:11.1e} {recur:11.1e} {asym:12.4f}")
        assert err_P < 1e-7 and err_half < 1e-7, f"dT = {dT}: period mismatch"
        assert recur < 1e-7, f"dT = {dT}: state did not return after one period"


def test_v7_small_oscillation_limits():
    c1a = 1 / BODY.I2 - 1 / BODY.I3
    c3a = 1 / BODY.I1 - 1 / BODY.I2
    c2 = c1a + c3a
    T_max, T_min = H0**2 / (2 * BODY.I1), H0**2 / (2 * BODY.I3)
    P1 = polhode_period(BODY, T_max * (1 - 1e-9), H0)
    P3 = polhode_period(BODY, T_min * (1 + 1e-9), H0)
    exp1 = 2 * np.pi / (H0 * np.sqrt(c2 * c3a))   # linearised period around axis 1
    exp3 = 2 * np.pi / (H0 * np.sqrt(c1a * c2))   # linearised period around axis 3
    print(f"\naxis 1: P = {P1:.6f}, linear theory {exp1:.6f}; "
          f"axis 3: P = {P3:.6f}, linear theory {exp3:.6f}")
    assert abs(P1 - exp1) / exp1 < 1e-5
    assert abs(P3 - exp3) / exp3 < 1e-5


def test_v7_logarithmic_slope_near_separatrix():
    for sign in (+1, -1):
        d1, d2 = sign * 1e-9, sign * 1e-11
        slope = (polhode_period(BODY, T_SEP + d2, H0) - polhode_period(BODY, T_SEP + d1, H0)) \
            / np.log(abs(d1) / abs(d2))
        print(f"\nside {sign:+d}: dP/d ln(1/|dT|) = {slope:.5f}, 2/lambda = {2 / LAM:.5f}")
        assert abs(slope - 2 / LAM) / (2 / LAM) < 1e-3
