"""
Stage 6: statistical comparison of orbit classes between the separatrix map and the FULL equations.

A grid of starts (s0 log-spaced, psi0 uniform) is run for N flips in both models.
Map classes: E escaped (crossed the separatrix), C trapped with Lyapunov exponent > thr_map, R trapped otherwise.
Full-equation classes: E escaped (at a linger), C trapped with Benettin exponent > thr_full, R trapped otherwise,
X trapped but fewer than 95% of the N flips completed. Thresholds are conventions (see the printed values).
Individual chaotic orbits are not expected to agree (they decorrelate after ~ln(1/error)/exponent flips); the
cross-table and the band fractions are the statistical comparison.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/chaos_statistics_full_vs_map.py
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from crossing_ensemble import BODY, H0, start_state  # noqa: E402
from perturbed import PeriodicTorque  # noqa: E402
from poincare import iterate_map  # noqa: E402
from separatrix_map import half_period, kick_amplitude  # noqa: E402
from variational import lyapunov_benettin  # noqa: E402

TWO_PI = 2.0 * np.pi


def _job(job):
    idx, s0, psi0, eps, om, S_ref, n = job
    T1 = half_period(BODY, H0, S_ref * s0)
    phase = float(np.mod(psi0 - om * 0.5 * T1, TWO_PI))
    torque = PeriodicTorque((1.0, 0.0, 0.0), eps, om, phase)
    return idx, lyapunov_benettin(BODY, torque, start_state(0.5 * S_ref * s0), n, linger_only=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omega", type=float, default=0.30)
    p.add_argument("--kappa", type=float, default=0.8)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--nflips", type=int, default=1000)
    p.add_argument("--n-s", type=int, default=14)
    p.add_argument("--n-psi", type=int, default=14)
    p.add_argument("--s-lo", type=float, default=0.3)
    p.add_argument("--s-hi", type=float, default=3.0)
    p.add_argument("--thr-map", type=float, default=0.01)
    p.add_argument("--thr-full", type=float, default=0.015)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    S_ref = 2.0 * a.dT
    eps = a.kappa * S_ref / kick_amplitude(BODY, H0, 1, 1.0, a.omega)
    s_vals = np.logspace(np.log10(a.s_lo), np.log10(a.s_hi), a.n_s)
    psi_vals = np.linspace(0.0, TWO_PI, a.n_psi, endpoint=False)
    SS, PP = np.meshgrid(s_vals, psi_vals, indexing="ij")
    s_flat, p_flat = SS.ravel(), PP.ravel()
    n_pts, N = s_flat.size, a.nflips
    print(f"Omega = {a.omega}, kappa = {a.kappa}, eps = {eps:.3e}, S_ref = {S_ref:.1e}; {n_pts} starts, N = {N} flips; "
          f"thresholds: map {a.thr_map}, full {a.thr_full} (floor ln N / N = {np.log(N) / N:.4f})")

    R = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, s_flat, p_flat, N, thin=N, s_max=1e4)
    cm = np.full(n_pts, "R", dtype="<U1")
    cm[R.alive & (R.lyap > a.thr_map)] = "C"
    cm[R.escaped] = "E"

    jobs = [(i, float(s_flat[i]), float(p_flat[i]), eps, a.omega, S_ref, N) for i in range(n_pts)]
    print(f"running the full equations for {n_pts} orbits on {a.workers} workers ...", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = dict(ex.map(_job, jobs, chunksize=1))
    cf = np.full(n_pts, "R", dtype="<U1")
    for i, r in res.items():
        if r["escaped"]:
            cf[i] = "E"
        elif r["flips"] < 0.95 * N:
            cf[i] = "X"
        elif r["lyap_flip"] > a.thr_full:
            cf[i] = "C"

    rows, cols = ["E", "C", "R"], ["E", "C", "R", "X"]
    print("\ncross-table (rows: map class; columns: full-equation class)")
    print(f"{'':>8s}" + "".join(f"{'full ' + c:>9s}" for c in cols) + f"{'total':>8s}")
    for rc in rows:
        sel = cm == rc
        print(f"{'map ' + rc:>8s}" + "".join(f"{int(np.sum(sel & (cf == c))):9d}" for c in cols) + f"{int(sel.sum()):8d}")
    print(f"{'total':>8s}" + "".join(f"{int(np.sum(cf == c)):9d}" for c in cols) + f"{n_pts:8d}")

    nonreg_m, nonreg_f = np.isin(cm, ["E", "C"]), np.isin(cf, ["E", "C"])
    valid = cf != "X"
    print(f"\nnon-regular (E or C): map {nonreg_m.mean():.3f}, full {nonreg_f[valid].mean():.3f} "
          f"(starts with an incomplete full run excluded: {int((~valid).sum())})")
    print(f"{'s0 band':>12s} {'starts':>7s} {'map non-reg':>12s} {'full non-reg':>13s}")
    for lo, hi in ((0.3, 0.6), (0.6, 1.0), (1.0, 2.0), (2.0, 3.01)):
        m = (s_flat >= lo) & (s_flat < hi)
        mv = m & valid
        if m.any():
            print(f"{lo:5.1f}-{hi:5.2f}   {int(m.sum()):7d} {nonreg_m[m].mean():12.3f} {nonreg_f[mv].mean():13.3f}")

    rr = (cm == "R") & (s_flat >= 1.0) & valid
    if rr.any():
        print(f"\nmap R with s0 >= 1: {int(rr.sum())} starts; full R in {int(np.sum(rr & (cf == 'R')))} "
              f"({np.mean(cf[rr] == 'R'):.2f}); full C in {int(np.sum(rr & (cf == 'C')))}; full E in {int(np.sum(rr & (cf == 'E')))}")
    mc = cm == "C"
    if mc.any():
        print(f"map C: {int(mc.sum())} starts; full non-regular (E or C) in {int(np.sum(mc & nonreg_f))} "
              f"({np.mean(nonreg_f[mc]):.2f}); baseline: fraction of non-regular among all map-R starts "
              f"{np.mean(nonreg_f[(cm == 'R') & valid]):.2f}")
    fast = (cm == "E") & (R.esc_flip <= 40) & (cf == "E")
    if fast.any():
        dflip = np.array([abs(res[i]["flips"] - R.esc_flip[i]) for i in np.where(fast)[0]])
        print(f"\nstarts escaping within 40 flips in both models: {int(fast.sum())}; "
              f"escape flip agrees within 1 flip in {np.mean(dflip <= 1):.2f}; median |difference| = {np.median(dflip):.1f}")
    ex_f = (cf == "C")
    if ex_f.any():
        ex_ = np.array([res[i]["lyap_flip"] for i in np.where(ex_f)[0]])
        print(f"full-equation C orbits: exponent between {ex_.min():.4f} and {ex_.max():.4f}, median {np.median(ex_):.4f}")


if __name__ == "__main__":
    main()
