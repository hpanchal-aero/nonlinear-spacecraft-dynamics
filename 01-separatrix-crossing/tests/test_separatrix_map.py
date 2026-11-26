"""
Stage 6: the separatrix map (first-order kick + exact period, no fitted parameters) versus full simulation,
flip by flip, plus a negative control for the sign alternation of the axis-3 kick.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_separatrix_map.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE / "src"))
sys.path.insert(0, str(HERE / "experiments" / "parameter_studies"))
from analysis import separatrix_function  # noqa: E402
from crossing_ensemble import DIRECTIONS, start_state  # noqa: E402
from model import RigidBody  # noqa: E402
from perturbed import PeriodicTorque, make_rhs  # noqa: E402
from separatrix_map import run_map  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
DT = 1e-4
S0 = 2 * DT
N = 12


def simulate(axis, eps, omega, phase, t_end):
    """S at linger midpoints and flip-centre times from the full equations."""
    rhs = make_rhs(BODY, PeriodicTorque(DIRECTIONS[axis], eps, omega, phase))
    h0 = start_state(DT)
    sol = solve_ivp(rhs, (0.0, t_end), h0, method="DOP853", rtol=1e-12, atol=1e-14,
                    events=[lambda t, h: rhs(t, h)[1], lambda t, h: h[1]])
    t_ev = sol.t_events[0]
    y_ev = np.asarray(sol.y_events[0]).reshape(-1, 3)
    keep = t_ev > 1e-9  # the solver reports a spurious event at t = 0 (dh2/dt = 0 there)
    te = np.concatenate([[0.0], t_ev[keep]])
    ye = np.vstack([h0, y_ev[keep]])
    tz = sol.t_events[1]
    tc = []
    for k in range(len(te) - 1):
        z = [t for t in tz if te[k] < t < te[k + 1]]
        tc.append(z[0] if len(z) == 1 else np.nan)
    return separatrix_function(BODY, ye.T), np.array(tc)


def errors(axis, eps, omega, phase, alternate=True, show=False):
    S_sim, tc_sim = simulate(axis, eps, omega, phase, t_end=45.0 * N)
    Sm, tcm, _, _, _ = run_map(BODY, H0, axis, eps, omega, phase, DT, tobs=np.inf, n_flips=N,
                               alternate=alternate)
    assert len(S_sim) >= N + 1 and not np.any(np.isnan(tc_sim[:N])), "simulation too short"
    dS = np.abs(S_sim[1:N + 1] - np.array(Sm[1:N + 1])) / S0
    dt = np.abs(tc_sim[:N] - np.array(tcm[:N]))
    if show:
        print(f"{'flip':>4s} {'S sim/S0':>9s} {'S map/S0':>9s} {'tc sim':>8s} {'tc map':>8s}")
        for n in range(N):
            print(f"{n + 1:4d} {S_sim[n + 1] / S0:9.4f} {Sm[n + 1] / S0:9.4f} {tc_sim[n]:8.2f} {tcm[n]:8.2f}")
    return dS.max(), dt.max()


def test_map_axis1_resonant():
    print("\naxis 1, eps = 1e-5, Omega = 0.197, phase = 0 (the Run C case)")
    dS, dt = errors(1, 1e-5, 0.197, 0.0, show=True)
    print(f"max |S_sim - S_map| / S0 = {dS:.3e}; max |t_c error| = {dt:.3f}")
    assert dS < 0.05 and dt < 1.0


def test_map_axis3_resonant_with_alternation_and_negative_control():
    print("\naxis 3, eps = 1e-5, Omega = 0.295, phase = 1.0 (predicted axis-3 resonance)")
    dS, dt = errors(3, 1e-5, 0.295, 1.0, show=True)
    dS_wrong, _ = errors(3, 1e-5, 0.295, 1.0, alternate=False)
    print(f"with sign alternation:    max |S_sim - S_map| / S0 = {dS:.3e}, max |t_c error| = {dt:.3f}")
    print(f"WITHOUT sign alternation: max |S_sim - S_map| / S0 = {dS_wrong:.3e}")
    assert dS < 0.05 and dt < 1.0
    assert dS_wrong > 3.0 * dS and dS_wrong > 0.1, "negative control did not discriminate"
