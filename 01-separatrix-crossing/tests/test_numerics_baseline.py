"""
Stage 3 verification tests for the baseline numerical implementation.

  V2: conservation of H and T along trajectories (tight tolerance).
  V3: initial growth rate near the intermediate-axis saddle equals lambda.
  V4: the integrator tracks the exact heteroclinic solution derived in Section 7
      of theory/governing_equations.md, with error depending on tolerance.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_numerics_baseline.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from integrator import integrate  # noqa: E402
from model import RigidBody  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0


def exact_heteroclinic(t):
    """Exact separatrix arc with signs (+,+,+): from -e2 (t -> -inf) to +e2 (t -> +inf)."""
    t = np.asarray(t, dtype=float)
    lam = BODY.saddle_growth_rate(H0)
    a = (BODY.I3 - BODY.I2) * BODY.I1
    b = (BODY.I2 - BODY.I1) * BODY.I3
    sech = 1.0 / np.cosh(lam * t)
    return np.array([
        H0 * np.sqrt(a / (a + b)) * sech,
        H0 * np.tanh(lam * t),
        H0 * np.sqrt(b / (a + b)) * sech,
    ])


def drifts(h):
    """Largest relative drift of H and of T over a trajectory h of shape (3, N)."""
    H = BODY.momentum_magnitude(h)
    T = BODY.kinetic_energy(h)
    return np.max(np.abs(H - H[0]) / H[0]), np.max(np.abs(T - T[0]) / T[0])


def test_v2_conservation_tight_tolerance():
    starts = {
        "near axis 1": [1.0, 1e-3, 1e-3],
        "near axis 2": [1e-3, 1.0, 1e-3],
        "near axis 3": [1e-3, 1e-3, 1.0],
    }
    print()
    for label, v in starts.items():
        v = np.asarray(v)
        h0 = H0 * v / np.linalg.norm(v)
        _, h = integrate(BODY, h0, 200.0, rtol=1e-12, atol=1e-14, n_samples=4001)
        dH, dT = drifts(h)
        print(f"V2 {label}: drift H = {dH:.2e}, drift T = {dT:.2e}")
        assert dH < 1e-10 and dT < 1e-10, label


def test_v3_growth_rate_near_saddle():
    lam = BODY.saddle_growth_rate(H0)
    s = BODY.separatrix_slope()
    delta = 1e-8
    # Start on the unstable eigenvector of the linearisation at +e2: h3/h1 = -s.
    h0 = np.array([delta, 0.0, -s * delta])
    h0[1] = np.sqrt(H0**2 - h0[0] ** 2 - h0[2] ** 2)
    # atol must be far below delta = 1e-8, otherwise the solver ignores h1 and h3.
    t, h = integrate(BODY, h0, 45.0, rtol=1e-12, atol=1e-20, n_samples=4501)
    absh1 = np.abs(h[0])
    mask = (absh1 > 1e-6) & (absh1 < 1e-3)
    assert mask.sum() > 100, "fit window too small"
    slope = np.polyfit(t[mask], np.log(absh1[mask]), 1)[0]
    ratio = np.mean(h[2][mask] / h[0][mask])
    rel_rate = abs(slope - lam) / lam
    rel_ratio = abs(ratio + s) / s
    print(f"\nV3 fitted growth rate = {slope:.6f}, lambda = {lam:.6f}, relative error = {rel_rate:.2e}")
    print(f"V3 mean h3/h1 in window = {ratio:.6f}, -s = {-s:.6f}, relative error = {rel_ratio:.2e}")
    print(f"V3 fit window: t from {t[mask][0]:.1f} to {t[mask][-1]:.1f} ({mask.sum()} samples)")
    assert rel_rate < 1e-3
    assert rel_ratio < 1e-3


def test_v4_tracks_exact_heteroclinic_solution():
    lam = BODY.saddle_growth_rate(H0)
    t0, t_len, n = -20.0, 40.0, 4001
    h0 = exact_heteroclinic(t0)
    report_at = (10.0, 20.0, 30.0, 40.0)
    print(f"\nV4 exact arc started at t0 = {t0}; lambda = {lam:.6f}")
    print(f"{'rtol':>8s} " + " ".join(f"{'err@t=' + str(int(x)):>10s}" for x in report_at)
          + f" {'max err':>10s} {'drift H':>10s} {'drift T':>10s}")
    max_errs = {}
    for rtol in (1e-6, 1e-9, 1e-13):
        t, h = integrate(BODY, h0, t_len, rtol=rtol, atol=rtol * 1e-3, n_samples=n)
        err = np.max(np.abs(h - exact_heteroclinic(t0 + t)), axis=0)
        dH, dT = drifts(h)
        at = [err[int(round(x / (t_len / (n - 1))))] for x in report_at]
        max_errs[rtol] = err.max()
        print(f"{rtol:8.0e} " + " ".join(f"{e:10.2e}" for e in at)
              + f" {err.max():10.2e} {dH:10.2e} {dT:10.2e}")
    assert max_errs[1e-13] < 1e-5
    assert max_errs[1e-13] < max_errs[1e-6]
