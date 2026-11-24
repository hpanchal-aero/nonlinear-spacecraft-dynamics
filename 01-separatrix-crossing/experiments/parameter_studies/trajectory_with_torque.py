"""
Stage 5a: one trajectory of the rigid body with a small body-fixed periodic torque.

The orbit starts at a 'linger midpoint' (closest approach to a saddle). Flips are detected as zeros
of h2; linger midpoints as zeros of dh2/dt. For every flip the observed change in S (kick) is
compared with the first-order prediction (theory/perturbation_theory.md, Section 3).

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/trajectory_with_torque.py \
        --axis 1 --eps 1e-4 --omega 0.3 --dT 1e-4 --phase 0 --tend 1500
Output figure: 01-separatrix-crossing/results/figures/trajectory_*.png
"""
import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from analysis import classify_region, separatrix_function  # noqa: E402
from model import RigidBody  # noqa: E402
from perturbed import PeriodicTorque, _constants, make_rhs  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
DIRECTIONS = {1: (1.0, 0.0, 0.0), 2: (0.0, 1.0, 0.0), 3: (0.0, 0.0, 1.0)}


def start_state(dT):
    """Linger midpoint with S = 2 dT: h3 = 0 (dT > 0) or h1 = 0 (dT < 0)."""
    c3a = 1.0 / BODY.I1 - 1.0 / BODY.I2
    c1a = 1.0 / BODY.I2 - 1.0 / BODY.I3
    if dT > 0:
        h1 = np.sqrt(2.0 * dT / c3a)
        return np.array([h1, np.sqrt(H0**2 - h1**2), 0.0])
    h3 = np.sqrt(-2.0 * dT / c1a)
    return np.array([0.0, np.sqrt(H0**2 - h3**2), h3])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--axis", type=int, choices=(1, 2, 3), default=1)
    p.add_argument("--eps", type=float, default=1e-4)
    p.add_argument("--omega", type=float, default=0.3)
    p.add_argument("--dT", type=float, default=1e-4, help="initial T - T_sep (nonzero)")
    p.add_argument("--phase", type=float, default=0.0)
    p.add_argument("--tend", type=float, default=1500.0)
    p.add_argument("--rows", type=int, default=16, help="number of flips to print")
    a = p.parse_args()
    if a.dT == 0.0:
        raise SystemExit("dT must be nonzero")

    g = DIRECTIONS[a.axis]
    torque = PeriodicTorque(g, a.eps, a.omega, a.phase)
    rhs = make_rhs(BODY, torque)
    h0 = start_state(a.dT)

    c3a, c1a, A, B, lam = _constants(BODY, H0)
    amp0 = 2 * a.eps * abs(c3a * g[0] * A - c1a * g[2] * B) * (np.pi / lam) / np.cosh(np.pi * a.omega / (2 * lam))
    print(f"axis {a.axis}, eps = {a.eps:g}, Omega = {a.omega:g}, phase = {a.phase:g}, "
          f"S0 = 2 dT = {2 * a.dT:.3e}, t_end = {a.tend:g}")
    print(f"first-order kick amplitude per flip (H = 1): {amp0:.3e}  "
          f"(ratio to |S0|: {amp0 / abs(2 * a.dT):.3g})")

    t_eval = np.linspace(0.0, a.tend, int(a.tend * 10) + 1)
    sol = solve_ivp(rhs, (0.0, a.tend), h0, method="DOP853", rtol=1e-12, atol=1e-14, t_eval=t_eval,
                    events=[lambda t, h: rhs(t, h)[1], lambda t, h: h[1]])
    if not sol.success:
        raise SystemExit(f"integration failed: {sol.message}")
    te_ext = np.concatenate([[0.0], sol.t_events[0]])
    ye_ext = np.vstack([h0, np.asarray(sol.y_events[0]).reshape(-1, 3)])
    te_zero = sol.t_events[1]
    ye_zero = np.asarray(sol.y_events[1]).reshape(-1, 3)
    S_ext = separatrix_function(BODY, ye_ext.T)

    rows = []
    for k in range(len(te_ext) - 1):
        zs = [(t, y) for t, y in zip(te_zero, ye_zero) if te_ext[k] < t < te_ext[k + 1]]
        if len(zs) != 1:
            continue
        tc, yc = zs[0]
        Hc = np.linalg.norm(yc)
        c3a, c1a, A, B, lam = _constants(BODY, Hc)
        s1, s3 = np.sign(yc[0]), np.sign(yc[2])
        C = c3a * g[0] * s1 * A - c1a * g[2] * s3 * B
        amp = 2 * a.eps * abs(C) * (np.pi / lam) / np.cosh(np.pi * a.omega / (2 * lam))
        psi = (a.omega * tc + a.phase) % (2 * np.pi)
        pred = 2 * a.eps * C * (np.pi / lam) / np.cosh(np.pi * a.omega / (2 * lam)) * np.cos(a.omega * tc + a.phase)
        obs = S_ext[k + 1] - S_ext[k]
        rows.append((k, tc, psi, S_ext[k], S_ext[k + 1], obs, pred, amp,
                     int(classify_region(BODY, ye_ext[k + 1]))))

    print(f"\nflips recorded: {len(rows)} (of {len(te_ext) - 1} intervals between linger midpoints)")
    print(f"{'flip':>4s} {'t_c':>8s} {'phase':>6s} {'S before':>11s} {'S after':>11s} "
          f"{'kick obs':>11s} {'kick pred':>11s} {'region':>6s}")
    for r in rows[: a.rows]:
        print(f"{r[0]:4d} {r[1]:8.1f} {r[2]:6.2f} {r[3]:11.3e} {r[4]:11.3e} {r[5]:11.3e} {r[6]:11.3e} {r[8]:+6d}")

    # Summary
    labels = classify_region(BODY, sol.y)
    changes = [i for i in range(1, len(labels)) if labels[i] != labels[i - 1] and labels[i] != 0 and labels[i - 1] != 0]
    Hs = BODY.momentum_magnitude(sol.y)
    sign_changes = int(np.sum(np.sign(S_ext[1:]) != np.sign(S_ext[:-1])))
    print("\nSummary")
    print(f"  S at linger midpoints: min {S_ext.min():.3e}, max {S_ext.max():.3e}; sign changes: {sign_changes}")
    print(f"  region-label changes: {len(changes)}"
          + (f"; first at t = {sol.t[changes[0]]:.1f}, {labels[changes[0] - 1]:+d} -> {labels[changes[0]]:+d}" if changes else ""))
    print(f"  |h| ranged over [{Hs.min():.6f}, {Hs.max():.6f}]")
    if a.axis != 2 and rows:
        err = np.array([abs(r[5] - r[6]) / r[7] for r in rows])
        print(f"  |kick obs - kick pred| / amplitude: median {np.median(err):.2e}, max {err.max():.2e}")
    elif rows:
        print(f"  first-order prediction is zero for axis 2; observed |kick|: median "
              f"{np.median([abs(r[5]) for r in rows]):.2e}, max {max(abs(r[5]) for r in rows):.2e}")

    fig, axs = plt.subplots(3, 1, figsize=(12, 9), sharex=True, gridspec_kw={"height_ratios": [1.2, 1.5, 0.7]})
    for k, name in enumerate(("h1", "h2", "h3")):
        axs[0].plot(sol.t, sol.y[k], lw=1, label=name)
    axs[0].legend(loc="upper right", ncol=3)
    axs[0].set_ylabel("angular momentum")
    axs[1].plot(sol.t, separatrix_function(BODY, sol.y), lw=1, color="k")
    axs[1].plot(te_ext, S_ext, "o", ms=3, color="tab:red", label="linger midpoints")
    axs[1].axhline(0, color="crimson", lw=0.8)
    axs[1].set_yscale("symlog", linthresh=1e-6)
    axs[1].set_ylabel("S  (0 = separatrix)")
    axs[1].legend(loc="upper right")
    axs[2].step(sol.t, labels, where="post", color="tab:purple")
    axs[2].set_yticks([-3, -1, 1, 3])
    axs[2].set_ylabel("region")
    axs[2].set_xlabel("time")
    fig.suptitle(f"axis {a.axis} torque, eps = {a.eps:g}, Omega = {a.omega:g}, S0 = {2 * a.dT:.1e}")
    fig.tight_layout()
    out = ROOT / "results" / "figures" / f"trajectory_axis{a.axis}_eps{a.eps:g}_om{a.omega:g}_dT{a.dT:g}.png"
    fig.savefig(out, dpi=140)
    print(f"  saved {out}")


if __name__ == "__main__":
    main()
