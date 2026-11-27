"""
Checks of the main formulas and of the separatrix map for a second body, I = (1, 1.5, 4).

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_second_body.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from analysis import separatrix_function  # noqa: E402
from analytic import polhode_period, start_state_h2_zero  # noqa: E402
from bodies import BODY2, start_state  # noqa: E402
from perturbed import (PeriodicTorque, _constants, delta_S_finite_window, make_rhs,  # noqa: E402
                       separatrix_arc_state)
from separatrix_map import half_period, run_map  # noqa: E402

H0 = 1.0
DIRS = {1: (1.0, 0.0, 0.0), 3: (0.0, 0.0, 1.0)}
DT = 1e-4
S0 = 2 * DT
N = 12


def eps_for_kick(axis, omega, kick):
    c3a, c1a, A, B, lam = _constants(BODY2, H0)
    C = c3a * A if axis == 1 else c1a * B
    return kick * S0 / (2.0 * C * (np.pi / lam) / np.cosh(np.pi * omega / (2.0 * lam)))


def test_period_formula_second_body():
    T_sep = BODY2.separatrix_energy(H0)
    print(f"\nbody 2: s = {BODY2.separatrix_slope():.4f}, lambda = {BODY2.saddle_growth_rate(H0):.4f}")
    worst = 0.0
    for dT in (0.05, 1e-2, 1e-4, -0.02, -1e-3):
        T = T_sep + dT
        P = polhode_period(BODY2, T, H0)
        sol = solve_ivp(BODY2.rhs, (0.0, 1.3 * P), start_state_h2_zero(BODY2, T, H0), method="DOP853",
                        rtol=1e-13, atol=1e-15, events=lambda t, h: h[1])
        te = sol.t_events[0][sol.t_events[0] > 1e-9]
        err = abs(te[1] - P) / P
        worst = max(worst, err)
        print(f"dT = {dT:8.1e}: P formula {P:10.5f}, P integrator {te[1]:10.5f}, relative error {err:.1e}")
    assert worst < 1e-8


def numeric_delta_S(axis, eps, omega, psi, L=12.0):
    torque = PeriodicTorque(DIRS[axis], eps, omega, phase=psi - omega * L)
    h0 = separatrix_arc_state(BODY2, H0, -L)
    sol = solve_ivp(make_rhs(BODY2, torque), (0.0, 2.0 * L), h0, method="DOP853", rtol=1e-13, atol=1e-16)
    assert sol.success
    return float(separatrix_function(BODY2, sol.y[:, -1]) - separatrix_function(BODY2, h0))


def test_first_order_kick_and_axis_ratio_second_body():
    eps, L = 1e-7, 12.0
    worst = 0.0
    print(f"\n{'axis':>4s} {'Omega':>6s} {'psi':>4s} {'numeric':>12s} {'prediction':>12s} {'error/amp':>10s}")
    for axis in (1, 3):
        for om in (0.1, 0.3, 0.6):
            amp = abs(delta_S_finite_window(BODY2, H0, DIRS[axis], eps, om, 0.0, L))
            for psi in (0.0, 2.0):
                num = numeric_delta_S(axis, eps, om, psi)
                pred = delta_S_finite_window(BODY2, H0, DIRS[axis], eps, om, psi, L)
                err = abs(num - pred) / amp
                worst = max(worst, err)
                print(f"{axis:4d} {om:6.2f} {psi:4.1f} {num:12.4e} {pred:12.4e} {err:10.1e}")
    assert worst < 1e-3
    r = numeric_delta_S(1, eps, 0.3, 0.0) / numeric_delta_S(3, eps, 0.3, 0.0)
    s = BODY2.separatrix_slope()
    print(f"axis 1 / axis 3 kick ratio (numerical): {r:.5f}; -s = {-s:.5f}")
    assert abs(r / (-s) - 1.0) < 1e-3


def simulate(axis, eps, omega, phase, t_end):
    rhs = make_rhs(BODY2, PeriodicTorque(DIRS[axis], eps, omega, phase))
    h0 = start_state(BODY2, H0, DT)
    sol = solve_ivp(rhs, (0.0, t_end), h0, method="DOP853", rtol=1e-12, atol=1e-14,
                    events=[lambda t, h: rhs(t, h)[1], lambda t, h: h[1]])
    t_ev = sol.t_events[0]
    y_ev = np.asarray(sol.y_events[0]).reshape(-1, 3)
    keep = t_ev > 1e-9
    te = np.concatenate([[0.0], t_ev[keep]])
    ye = np.vstack([h0, y_ev[keep]])
    tz = sol.t_events[1]
    tc = []
    for k in range(len(te) - 1):
        z = [t for t in tz if te[k] < t < te[k + 1]]
        tc.append(z[0] if len(z) == 1 else np.nan)
    return separatrix_function(BODY2, ye.T), np.array(tc)


def errors(axis, eps, omega, phase, alternate=True, show=False):
    S_sim, tc_sim = simulate(axis, eps, omega, phase, t_end=60.0 * N)
    Sm, tcm, _, _, _ = run_map(BODY2, H0, axis, eps, omega, phase, DT, tobs=np.inf, n_flips=N, alternate=alternate)
    assert len(S_sim) >= N + 1 and not np.any(np.isnan(tc_sim[:N])), "simulation too short"
    dS = np.abs(S_sim[1:N + 1] - np.array(Sm[1:N + 1])) / S0
    dt = np.abs(tc_sim[:N] - np.array(tcm[:N]))
    if show:
        print(f"{'flip':>4s} {'S sim/S0':>9s} {'S map/S0':>9s} {'tc sim':>8s} {'tc map':>8s}")
        for n in range(N):
            print(f"{n + 1:4d} {S_sim[n + 1] / S0:9.4f} {Sm[n + 1] / S0:9.4f} {tc_sim[n]:8.2f} {tcm[n]:8.2f}")
    return dS.max(), dt.max()


def test_map_axis1_first_resonance_second_body():
    T0 = half_period(BODY2, H0, S0)
    om = 2.0 * np.pi / T0
    print(f"\nbody 2, T_half(S0) = {T0:.3f}; axis 1 at Omega = 2 pi / T_half = {om:.4f}, kick = 0.15 S0, phase 1.0")
    dS, dt = errors(1, eps_for_kick(1, om, 0.15), om, 1.0, show=True)
    print(f"max |S_sim - S_map| / S0 = {dS:.3e}; max |t_c error| = {dt:.3f}")
    assert dS < 0.02 and dt < 1.0


def test_map_axis3_first_resonance_and_negative_control_second_body():
    T0 = half_period(BODY2, H0, S0)
    om = np.pi / T0
    print(f"\nbody 2, axis 3 at Omega = pi / T_half = {om:.4f}, kick = 0.15 S0, phase 1.0")
    eps = eps_for_kick(3, om, 0.15)
    dS, dt = errors(3, eps, om, 1.0, show=True)
    dS_wrong, _ = errors(3, eps, om, 1.0, alternate=False)
    print(f"with sign alternation: max error {dS:.3e} S0, max |t_c error| {dt:.3f}; WITHOUT: {dS_wrong:.3e} S0")
    assert dS < 0.02 and dt < 1.0
    assert dS_wrong > 3.0 * dS and dS_wrong > 0.05
