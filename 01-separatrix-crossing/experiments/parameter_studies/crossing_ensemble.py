"""
Stage 5b: crossing statistics for the rigid body with a small body-fixed periodic torque.

A 'transition' means: S (distance from the separatrix) has the opposite sign from its starting value
at some linger midpoint (zero of dh2/dt) within the observation window. The torque phase is swept
uniformly over [0, 2 pi); no random numbers are used, so results are exactly reproducible.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/crossing_ensemble.py --axis 1
Outputs: results/data/crossing_axis*_dT*.csv and results/figures/crossing_fraction_axis*_dT*.png
"""
import argparse
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from analysis import separatrix_function  # noqa: E402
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


def run_one(job):
    """One trajectory. Returns (omega, eps, phase, crossed, t_first, min S/S0, ok, n_midpoints)."""
    axis, eps, omega, phase, dT, tobs = job
    rhs = make_rhs(BODY, PeriodicTorque(DIRECTIONS[axis], eps, omega, phase))
    h0 = start_state(dT)
    try:
        sol = solve_ivp(rhs, (0.0, tobs), h0, method="DOP853", rtol=1e-10, atol=1e-13,
                        events=lambda t, h: rhs(t, h)[1])
        if not sol.success:
            raise RuntimeError(sol.message)
    except Exception:  # noqa: BLE001
        return (omega, eps, phase, 0, np.nan, np.nan, 0, 0)
    te = np.concatenate([[0.0], sol.t_events[0]])
    ye = np.vstack([h0, np.asarray(sol.y_events[0]).reshape(-1, 3)])
    ratio = separatrix_function(BODY, ye.T) / separatrix_function(BODY, h0)  # starts at 1
    bad = np.where(ratio <= 0.0)[0]
    t_first = te[bad[0]] if bad.size else np.nan
    return (omega, eps, phase, int(bad.size > 0), t_first, float(ratio.min()), 1, len(te))


def kick_over_S0(axis, eps, omega, dT):
    """First-order kick amplitude (arc with signs +,+; H = 1) divided by |S0|."""
    g = DIRECTIONS[axis]
    c3a, c1a, A, B, lam = _constants(BODY, H0)
    amp = 2 * eps * abs(c3a * g[0] * A - c1a * g[2] * B) * (np.pi / lam) / np.cosh(np.pi * omega / (2 * lam))
    return amp / abs(2 * dT)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--axis", type=int, choices=(1, 2, 3), default=1)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--omegas", type=float, nargs="+", default=[0.3, 0.197])
    p.add_argument("--eps", type=float, nargs="+", default=[1e-6, 3e-6, 1e-5, 2e-5, 4e-5, 1e-4, 3e-4])
    p.add_argument("--nphase", type=int, default=64)
    p.add_argument("--tobs", type=float, default=1300.0)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    phases = np.linspace(0.0, 2 * np.pi, a.nphase, endpoint=False)
    jobs = [(a.axis, e, om, ph, a.dT, a.tobs) for om in a.omegas for e in a.eps for ph in phases]
    print(f"axis {a.axis}, S0 = {2 * a.dT:.2e}, window = {a.tobs:g}, {len(jobs)} runs on {a.workers} workers",
          flush=True)
    results = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for i, r in enumerate(ex.map(run_one, jobs, chunksize=4), 1):
            results.append(r)
            if i % max(1, len(jobs) // 10) == 0:
                print(f"  {i}/{len(jobs)} done", flush=True)
    R = np.array(results, dtype=float)
    failures = int(np.sum(R[:, 6] == 0))
    print(f"integration failures: {failures}")

    out_csv = ROOT / "results" / "data" / f"crossing_axis{a.axis}_dT{a.dT:g}.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["omega", "eps", "phase", "crossed", "t_first", "min_S_over_S0", "ok", "n_midpoints"])
        w.writerows(results)

    print(f"\n{'Omega':>6s} {'eps':>8s} {'kick/S0':>8s} {'crossed':>8s} {'fraction':>9s} "
          f"{'median t_first':>15s} {'median min S/S0':>16s} {'worst min S/S0':>15s}")
    table = {}
    for om in a.omegas:
        for e in a.eps:
            sel = R[(R[:, 0] == om) & (R[:, 1] == e) & (R[:, 6] == 1)]
            n, nc = len(sel), int(sel[:, 3].sum())
            tf = np.nanmedian(sel[sel[:, 3] == 1, 4]) if nc else np.nan
            medmin, worst = float(np.median(sel[:, 5])), float(sel[:, 5].min())
            ks = kick_over_S0(a.axis, e, om, a.dT)
            table[(om, e)] = (ks, nc / n, medmin, worst)
            tf_s = f"{tf:15.1f}" if nc else f"{'-':>15s}"
            print(f"{om:6.3f} {e:8.0e} {ks:8.3f} {nc:4d}/{n:<3d} {nc / n:9.3f} {tf_s} {medmin:16.3f} {worst:15.3f}")

    ncol = 2 if a.axis == 2 else 3
    fig, axs = plt.subplots(1, ncol, figsize=(5.4 * ncol, 4.8))
    colors = ["tab:blue", "tab:orange", "tab:green", "tab:red"]
    for ci, om in enumerate(a.omegas):
        es = np.array(a.eps)
        frac = np.array([table[(om, e)][1] for e in a.eps])
        med = np.array([table[(om, e)][2] for e in a.eps])
        wst = np.array([table[(om, e)][3] for e in a.eps])
        ks = np.array([table[(om, e)][0] for e in a.eps])
        col = colors[ci % 4]
        axs[0].semilogx(es, frac, "o-", color=col, label=f"Omega = {om:g}")
        axs[1].semilogx(es, med, "o-", color=col, label=f"median, Omega = {om:g}")
        axs[1].semilogx(es, wst, "s--", color=col, ms=4, label=f"worst phase, Omega = {om:g}")
        if a.axis != 2:
            axs[2].semilogx(ks, frac, "o-", color=col, label=f"Omega = {om:g}")
    axs[0].set_xlabel("torque amplitude eps"); axs[0].set_ylabel("fraction of phases that cross")
    axs[0].set_title(f"axis {a.axis}: crossing fraction"); axs[0].set_ylim(-0.03, 1.03)
    axs[1].axhline(0, color="crimson", lw=0.8)
    axs[1].set_xlabel("torque amplitude eps"); axs[1].set_ylabel("lowest S/S0 reached (negative = crossed)")
    axs[1].set_title("how close to / past the separatrix"); axs[1].set_yscale("symlog", linthresh=0.1)
    if a.axis != 2:
        axs[2].set_xlabel("first-order kick amplitude / S0"); axs[2].set_ylabel("fraction of phases that cross")
        axs[2].set_title("same data against kick strength"); axs[2].set_ylim(-0.03, 1.03)
    for ax in axs:
        ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=7)
    fig.tight_layout()
    out_fig = ROOT / "results" / "figures" / f"crossing_fraction_axis{a.axis}_dT{a.dT:g}.png"
    fig.savefig(out_fig, dpi=140)
    print(f"\nsaved {out_csv}\nsaved {out_fig}")


if __name__ == "__main__":
    main()
