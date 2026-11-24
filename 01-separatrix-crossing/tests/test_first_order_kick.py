"""
Stage 5, check V8: first-order change of S during one separatrix flip, versus direct integration.

Start exactly on the separatrix at t = -L, integrate with the torque to t = +L, and compare the
change in S with the first-order prediction. The torque phase at mid-flip is psi.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_first_order_kick.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from analysis import separatrix_function  # noqa: E402
from model import RigidBody  # noqa: E402
from perturbed import (PeriodicTorque, delta_S_finite_window, delta_S_infinite_window,  # noqa: E402
                       make_rhs, separatrix_arc_state)

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
L = 12.0
EPS = 1e-7
OMEGAS = [0.1, 0.3, 0.6, 1.0]
PSIS = [0.0, 2.0]
R2 = 1.0 / np.sqrt(2.0)
AXES = {"axis 1": (1.0, 0.0, 0.0), "axis 3": (0.0, 0.0, 1.0),
        "mixed 1+3": (R2, 0.0, R2), "axis 2": (0.0, 1.0, 0.0)}


def numeric_delta_S(direction, eps, omega_f, psi):
    """Change in S from t = -L to t = +L, integrating the perturbed equations."""
    torque = PeriodicTorque(direction, eps, omega_f, phase=psi - omega_f * L)  # integration time = t + L
    h0 = separatrix_arc_state(BODY, H0, -L)
    sol = solve_ivp(make_rhs(BODY, torque), (0.0, 2.0 * L), h0, method="DOP853",
                    rtol=1e-13, atol=1e-16)
    assert sol.success
    return float(separatrix_function(BODY, sol.y[:, -1]) - separatrix_function(BODY, h0))


def test_v8_first_order_kick_matches_integration():
    print(f"\nL = {L}, eps = {EPS:g}; error is |numeric - finite-window prediction| / (kick amplitude)")
    print(f"{'torque':>10s} {'Omega':>6s} {'psi':>5s} {'numeric dS':>12s} {'pred (window)':>14s} "
          f"{'pred (infinite)':>16s} {'error':>9s}")
    for name in ("axis 1", "axis 3", "mixed 1+3"):
        g = AXES[name]
        for om in OMEGAS:
            amp = abs(delta_S_finite_window(BODY, H0, g, EPS, om, 0.0, L))
            for psi in PSIS:
                num = numeric_delta_S(g, EPS, om, psi)
                pred = delta_S_finite_window(BODY, H0, g, EPS, om, psi, L)
                inf = delta_S_infinite_window(BODY, H0, g, EPS, om, psi)
                err = abs(num - pred) / amp
                print(f"{name:>10s} {om:6.2f} {psi:5.1f} {num:12.4e} {pred:14.4e} {inf:16.4e} {err:9.1e}")
                assert err < 0.02, f"{name}, Omega={om}, psi={psi}: error {err:.3e}"


def test_v8_axis2_torque_gives_no_first_order_kick():
    eps = 1e-8  # smaller, so second-order effects (proportional to eps^2) are even less visible
    print(f"\neps = {eps:g}; kick for torque along axis 2 compared with the axis-1 kick")
    print(f"{'Omega':>6s} {'axis-1 kick':>12s} {'max |axis-2 kick|':>18s} {'ratio':>9s}")
    for om in OMEGAS:
        amp1 = abs(delta_S_finite_window(BODY, H0, AXES["axis 1"], eps, om, 0.0, L))
        worst = max(abs(numeric_delta_S(AXES["axis 2"], eps, om, psi)) for psi in PSIS)
        print(f"{om:6.2f} {amp1:12.3e} {worst:18.3e} {worst / amp1:9.1e}")
        assert worst < 0.02 * amp1


def test_v8_kick_is_linear_in_amplitude():
    g, om, psi = AXES["axis 1"], 0.3, 0.0
    eps_list = (5e-8, 1e-7, 2e-7)
    vals = [numeric_delta_S(g, e, om, psi) / e for e in eps_list]
    print("\nkick / eps for eps = " + ", ".join(f"{e:g}" for e in eps_list)
          + ": " + ", ".join(f"{v:.6e}" for v in vals))
    for v in vals:
        assert abs(v / vals[1] - 1.0) < 0.02
