"""
The general-direction map must reproduce separatrix_map.run_map for axes 1 and 3 (same loop; the kick is
written with a different operation order, so last-digit differences are expected and may be amplified when S is
tiny). Its kick must also be linear in the torque direction, and the blind angle must kill alternate kicks.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_separatrix_map_general.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from model import RigidBody  # noqa: E402
from separatrix_map import kick_amplitude, run_map  # noqa: E402
from separatrix_map_general import kick_direction, run_map_dir  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0


def test_reproduces_axis_maps():
    n = 0
    worst12, worst_all = 0.0, 0.0
    mismatches = []
    for axis, g in ((1, (1.0, 0.0, 0.0)), (3, (0.0, 0.0, 1.0))):
        for om in (0.1, 0.197, 0.3, 0.45):
            for eps in (1e-5, 1e-4):
                for ph in (0.0, 1.0, 2.0, 4.0):
                    for dT in (1e-5, 1e-4, 1e-3):
                        a = run_map(BODY, H0, axis, eps, om, ph, dT, tobs=1300.0)
                        b = run_map_dir(BODY, H0, g, eps, om, ph, dT, tobs=1300.0)
                        Sa, Sb = np.array(a[0]), np.array(b[0])
                        m = min(len(Sa), len(Sb))
                        dev = np.abs(Sa[:m] - Sb[:m]) / (2 * dT)
                        worst12 = max(worst12, dev[:13].max())
                        worst_all = max(worst_all, dev.max())
                        margin = min(np.abs(Sa).min(), np.abs(Sb).min()) / (2 * dT)
                        if a[3] != b[3] or len(Sa) != len(Sb):
                            mismatches.append((axis, om, eps, ph, dT, margin))
                        n += 1
    print(f"\n{n} parameter combinations compared")
    print(f"largest |S_old - S_new| / S0: first 13 entries {worst12:.2e}; whole run {worst_all:.2e}")
    print(f"crossing flag or run length differs in {len(mismatches)} of {n}")
    for e in mismatches:
        print(f"   axis {e[0]}, Omega {e[1]}, eps {e[2]}, phase {e[3]}, dT {e[4]}: smallest |S|/S0 reached = {e[5]:.2e}")
    assert worst12 < 1e-9
    for e in mismatches:
        assert e[-1] < 1e-6, f"mismatch not explained by a near-boundary run: {e}"


def test_kick_is_linear_in_direction():
    for sigma3 in (+1.0, -1.0):
        for beta in np.radians([0.0, 20.0, 45.0, 60.0, 90.0]):
            g = (np.cos(beta), 0.0, np.sin(beta))
            k = kick_direction(BODY, H0, g, 1e-4, 0.3, sigma3)
            k1 = kick_amplitude(BODY, H0, 1, 1e-4, 0.3, sigma3)
            k3 = kick_amplitude(BODY, H0, 3, 1e-4, 0.3, sigma3)
            assert abs(k - (g[0] * k1 + g[2] * k3)) < 1e-18


def test_blind_angle_kills_alternate_flips():
    s = BODY.separatrix_slope()
    beta = np.arctan(s)  # 60 degrees for the baseline body
    g = (np.cos(beta), 0.0, np.sin(beta))
    k_plus = kick_direction(BODY, H0, g, 1e-4, 0.3, +1.0)
    k_minus = kick_direction(BODY, H0, g, 1e-4, 0.3, -1.0)
    print(f"\nbeta = {np.degrees(beta):.2f} deg: kick for sigma3=+1: {k_plus:.2e}, sigma3=-1: {k_minus:.2e}")
    assert abs(k_plus) < 1e-15 and k_minus > 1e-6
