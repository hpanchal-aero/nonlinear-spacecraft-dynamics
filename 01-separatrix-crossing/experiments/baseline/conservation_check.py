"""
Stage 3, checks V2 and V6: conservation of H and T, and tolerance sweep.

Run from the repository root:
    .venv/bin/python 01-separatrix-crossing/experiments/baseline/conservation_check.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from integrator import integrate  # noqa: E402
from model import RigidBody  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)  # baseline inertias, normalised units
H0 = 1.0                          # angular momentum magnitude
T_END = 200.0
N_SAMPLES = 4001


def start_state(direction):
    """Unit-normalised direction scaled to angular momentum magnitude H0."""
    v = np.asarray(direction, dtype=float)
    return H0 * v / np.linalg.norm(v)


CASES = {
    "near axis 1 (smallest inertia)": start_state([1.0, 1e-3, 1e-3]),
    "near axis 2 (intermediate)": start_state([1e-3, 1.0, 1e-3]),
    "near axis 3 (largest inertia)": start_state([1e-3, 1e-3, 1.0]),
}


def max_relative_drift(h):
    """Largest relative deviation of H and of T from their initial values."""
    H = BODY.momentum_magnitude(h)
    T = BODY.kinetic_energy(h)
    return np.max(np.abs(H - H[0]) / H[0]), np.max(np.abs(T - T[0]) / T[0])


def main():
    print(f"Body: I = ({BODY.I1}, {BODY.I2}, {BODY.I3}), H = {H0}, t_end = {T_END}")
    print(f"Separatrix energy T_sep = {BODY.separatrix_energy(H0):.6f}, "
          f"lambda = {BODY.saddle_growth_rate(H0):.6f}\n")

    print("Part 1: behaviour of three starting states (DOP853, rtol = 1e-12)")
    print(f"{'case':34s} {'T0 - T_sep':>12s} {'max|h1|':>9s} {'max|h2|':>9s} "
          f"{'max|h3|':>9s} {'drift H':>10s} {'drift T':>10s}")
    for label, h0 in CASES.items():
        _, h = integrate(BODY, h0, T_END, rtol=1e-12, atol=1e-14, n_samples=N_SAMPLES)
        dH, dT = max_relative_drift(h)
        offset = BODY.kinetic_energy(h0) - BODY.separatrix_energy(H0)
        amp = np.max(np.abs(h), axis=1) / H0
        print(f"{label:34s} {offset:12.3e} {amp[0]:9.4f} {amp[1]:9.4f} {amp[2]:9.4f} "
              f"{dH:10.2e} {dT:10.2e}")

    print("\nPart 2: tolerance sweep, starting near axis 2 (the hardest case)")
    print(f"{'method':8s} {'rtol':>8s} {'drift H':>10s} {'drift T':>10s}")
    h0 = CASES["near axis 2 (intermediate)"]
    for method in ("RK45", "DOP853"):
        for rtol in (1e-6, 1e-8, 1e-10, 1e-12):
            _, h = integrate(BODY, h0, T_END, rtol=rtol, atol=rtol * 1e-2,
                             method=method, n_samples=N_SAMPLES)
            dH, dT = max_relative_drift(h)
            print(f"{method:8s} {rtol:8.0e} {dH:10.2e} {dT:10.2e}")


if __name__ == "__main__":
    main()
