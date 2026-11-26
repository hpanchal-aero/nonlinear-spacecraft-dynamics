"""
Precision check of the half-period used by the separatrix map and the Poincare map, against a 40-digit mpmath
reference. poincare.half_period_vec forms dT = S/2 directly; separatrix_map.half_period forms T = T_sep + S/2 and
subtracts T_sep again inside polhode_period, which loses digits when S is tiny (relative error in dT ~ 1e-17/dT).

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_half_period_precision.py
"""
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from model import RigidBody  # noqa: E402
from poincare import half_period_vec  # noqa: E402
from separatrix_map import half_period  # noqa: E402

mp.mp.dps = 40
BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0


def half_period_reference(S):
    I1, I2, I3 = (mp.mpf(x) for x in (BODY.I1, BODY.I2, BODY.I3))
    H = mp.mpf(H0)
    c1a = 1 / I2 - 1 / I3
    c3a = 1 / I1 - 1 / I2
    dT = mp.mpf(S) / 2
    M2 = H**2 + 2 * dT / c1a
    kp2 = 2 * dT * (1 / c1a + 1 / c3a) / M2
    omega = mp.sqrt(M2 * c1a * c3a)
    return 2 * mp.ellipk(1 - kp2) / omega  # half of the period 4 K(k) / Omega


def test_half_period_against_high_precision_reference():
    print(f"\n{'S':>9s} {'vectorised':>12s} {'scalar':>12s}   (relative error against a 40-digit reference)")
    for S in (1e-9, 1e-7, 1e-5, 2e-4, 3e-3, 5e-2, 0.2):
        ref = half_period_reference(S)
        ev = abs(mp.mpf(float(half_period_vec(BODY, H0, S))) - ref) / ref
        es = abs(mp.mpf(half_period(BODY, H0, S)) - ref) / ref
        print(f"{S:9.1e} {float(ev):12.2e} {float(es):12.2e}")
        assert ev < 1e-13, f"vectorised half-period inaccurate at S = {S}"
        if S >= 2e-4:
            assert es < 1e-12, f"scalar half-period inaccurate at S = {S}"
