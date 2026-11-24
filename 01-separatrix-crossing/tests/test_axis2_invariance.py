"""
S = 2T - |h|^2/I2 is conserved EXACTLY under a body-fixed torque along axis 2 (any amplitude, any time
dependence). With dh/dt = h x omega + tau:  d(2T)/dt = 2 omega.tau,  d(H^2)/dt = 2 h.tau, hence
    dS/dt = 2 tau . (omega - h/I2),   (omega - h/I2)_i = h_i (1/I_i - 1/I2),
whose axis-2 component is identically zero. As a control, an axis-1 torque must change S.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_axis2_invariance.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from analysis import classify_region, separatrix_function  # noqa: E402
from model import RigidBody  # noqa: E402
from perturbed import PeriodicTorque, make_rhs  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)


def run(direction, eps, omega, dT, t_end=400.0):
    c3a = 1.0 / BODY.I1 - 1.0 / BODY.I2
    h1 = np.sqrt(2.0 * dT / c3a)
    h0 = np.array([h1, np.sqrt(1.0 - h1**2), 0.0])
    rhs = make_rhs(BODY, PeriodicTorque(direction, eps, omega, phase=0.7))
    sol = solve_ivp(rhs, (0.0, t_end), h0, method="DOP853", rtol=1e-13, atol=1e-15,
                    t_eval=np.linspace(0.0, t_end, 8001))
    assert sol.success
    S = separatrix_function(BODY, sol.y)
    return S - S[0], BODY.momentum_magnitude(sol.y), classify_region(BODY, sol.y)


def test_axis2_torque_conserves_S_exactly():
    print(f"\n{'dT':>7s} {'Omega':>6s} {'eps':>7s} {'max|S-S0|':>11s} {'|h| min':>9s} {'|h| max':>9s} {'labels':>7s}")
    for dT in (1e-4, 1e-2):
        for om in (0.197, 0.3, 1.0):
            for eps in (1e-2, 3e-2):
                dS, Hm, lab = run((0.0, 1.0, 0.0), eps, om, dT)
                print(f"{dT:7.0e} {om:6.3f} {eps:7.0e} {np.max(np.abs(dS)):11.2e} {Hm.min():9.4f} "
                      f"{Hm.max():9.4f} {len(np.unique(lab)):7d}")
                assert np.max(np.abs(dS)) < 1e-9
                assert Hm.max() - Hm.min() > 1e-3, "test would be vacuous: |h| did not change"
                assert Hm.max() < 10.0
                assert len(np.unique(lab)) == 1


def test_axis1_control_changes_S():
    dS, _, _ = run((1.0, 0.0, 0.0), 1e-2, 0.3, 1e-2)
    print(f"\ncontrol, axis 1 torque: max|S-S0| = {np.max(np.abs(dS)):.2e}")
    assert np.max(np.abs(dS)) > 1e-4
