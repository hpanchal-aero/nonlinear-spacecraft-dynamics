"""
Stage 3, check V6: convergence order of a fixed-step RK4 implementation.

Expected: error ~ C dt^4, so halving dt reduces the error by a factor ~16
(observed order ~ 4). A wrong equation or a coding slip would show up here.

Two independent order estimates are used:
  (a) self-convergence: differences between successive RK4 runs, no reference needed;
  (b) error against a high-accuracy adaptive reference, restricted to rows whose error
      is well above the measured accuracy of that reference.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_convergence.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from fixed_step import rk4  # noqa: E402
from integrator import integrate  # noqa: E402
from model import RigidBody  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
T_END = 20.0
V = np.array([0.5, 0.7, 0.4])
H0 = V / np.linalg.norm(V)  # angular momentum magnitude 1
DTS = [0.2, 0.1, 0.05, 0.025, 0.0125]
ORDER_RANGE = (3.8, 4.2)


def final_state(dt):
    _, h = rk4(BODY, H0, T_END, dt)
    return h


def test_v6_rk4_observed_order_is_four():
    # Reference (adaptive 8th-order solver) at two tolerances. Their difference is a
    # conservative estimate of the reference error (the looser run is the less accurate).
    _, ref_a = integrate(BODY, H0, T_END, rtol=1e-12, atol=1e-14, n_samples=2)
    _, ref_b = integrate(BODY, H0, T_END, rtol=1e-13, atol=1e-15, n_samples=2)
    ref_est = np.max(np.abs(ref_a[:, -1] - ref_b[:, -1]))
    href = ref_b[:, -1]
    print(f"\nstart energy T = {BODY.kinetic_energy(H0):.4f} "
          f"(separatrix T_sep = {BODY.separatrix_energy(1.0):.4f})")
    print(f"estimated reference accuracy (conservative): {ref_est:.2e}")

    finals, errs = [], []
    print(f"{'dt':>8s} {'steps':>7s} {'error vs ref':>13s} {'order (ref)':>12s} "
          f"{'diff to finer':>14s} {'order (self)':>13s} {'drift H':>10s}")
    for dt in DTS:
        h = final_state(dt)
        finals.append(h[:, -1])
        errs.append(np.max(np.abs(h[:, -1] - href)))
    diffs = [np.max(np.abs(finals[i] - finals[i + 1])) for i in range(len(DTS) - 1)]
    for i, dt in enumerate(DTS):
        h = final_state(dt)
        dH = np.max(np.abs(BODY.momentum_magnitude(h) - 1.0))
        o_ref = f"{np.log2(errs[i - 1] / errs[i]):12.3f}" if i > 0 else ""
        d = f"{diffs[i]:14.3e}" if i < len(diffs) else ""
        o_self = f"{np.log2(diffs[i - 1] / diffs[i]):13.3f}" if 0 < i < len(diffs) else ""
        print(f"{dt:8.4f} {int(round(T_END / dt)):7d} {errs[i]:13.3e} {o_ref:>12s} "
              f"{d:>14s} {o_self:>13s} {dH:10.2e}")

    # (a) self-convergence orders: all must be close to 4
    self_orders = [np.log2(diffs[i] / diffs[i + 1]) for i in range(len(diffs) - 1)]
    for p in self_orders:
        assert ORDER_RANGE[0] < p < ORDER_RANGE[1], f"self-convergence order {p:.3f}"

    # (b) reference-based orders, only for rows safely above the reference accuracy
    safe = [i for i, e in enumerate(errs) if e > 50 * ref_est]
    ref_orders = [np.log2(errs[i] / errs[i + 1]) for i in safe if i + 1 in safe]
    print(f"rows used for reference-based order: {len(ref_orders) + 1} "
          f"(error > 50 x reference accuracy)")
    assert len(ref_orders) >= 2, "too few rows safely above the reference accuracy"
    for p in ref_orders:
        assert ORDER_RANGE[0] < p < ORDER_RANGE[1], f"reference-based order {p:.3f}"
