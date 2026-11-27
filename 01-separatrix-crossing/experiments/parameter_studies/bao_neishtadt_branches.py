"""
Stage 7: the remaining branches of the Bao-Neishtadt capture probabilities (their Eqs. 17 and 18 with k = 2 and 3), using
exactly the same ensemble (seed, tau*, l0) as bao_neishtadt_validation.py. Also reports where the unresolved samples sit in tau*.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/bao_neishtadt_branches.py
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from bao_neishtadt import G, capture_probabilities, theta_of  # noqa: E402
from bao_neishtadt_validation import TAU_HI, TAU_LO, _energy_job, _sim_job  # noqa: E402

CASES = [("f2 = +1.2 (k = 2, even)", (0.0, 1.2, 0.0)), ("f2 = +1.8 (k = 3, odd)", (0.0, 1.8, 0.0)),
         ("f2 = -1.2 (mirror of +1.2)", (0.0, -1.2, 0.0))]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--n", type=int, default=1000)
    p.add_argument("--eps", type=float, nargs="+", default=[2e-3, 1e-3])
    p.add_argument("--K", type=float, default=0.75)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()
    eps_list = sorted(a.eps, reverse=True)

    rng = np.random.default_rng(20261125)  # same draws, in the same order, as bao_neishtadt_validation.py
    tau_star = rng.uniform(TAU_LO, TAU_HI, a.n)
    l0 = rng.uniform(0.0, 2.0 * np.pi, a.n)
    theta_s = np.array([theta_of(t) for t in tau_star])
    for name, f in CASES:
        r15, r55 = abs(2 * f[1] * G) / theta_of(0.15), abs(2 * f[1] * G) / theta_of(0.55)
        print(f"{name}: 2|rho|/Theta from {r15:.3f} (tau* = 0.15) to {r55:.3f} (0.55); predicted P_12 "
              f"{capture_probabilities(theta_of(0.15), f[1] * G)[0]:.3f} -> {capture_probabilities(theta_of(0.55), f[1] * G)[0]:.3f}")
    results = {}
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        energies = np.array(list(ex.map(_energy_job, tau_star, chunksize=8)))
        for eps in eps_list:
            jobs = [(ci, i, eps, f, energies[i], l0[i], a.K) for ci, (_, f) in enumerate(CASES) for i in range(a.n)]
            results[eps] = list(ex.map(_sim_job, jobs, chunksize=4))
            print(f"  done eps = {eps:g}", flush=True)

    edges = np.linspace(TAU_LO, TAU_HI, 5)
    summ = {}
    for eps in eps_list:
        print(f"\n=== eps = {eps:g} ===")
        print(f"{'case':>28s} {'resolved':>9s} {'unres':>6s} {'obs D2':>8s} {'pred D2':>8s} {'diff':>7s} {'z':>6s}   unresolved tau* range")
        for ci, (name, f) in enumerate(CASES):
            rows = [r for r in results[eps] if r[0] == ci]
            idx = np.array([r[1] for r in rows]); out = np.array([r[2] for r in rows])
            res = (out == 2) | (out == 3)
            p2 = np.array([capture_probabilities(theta_s[i], f[1] * G)[0] for i in idx])
            n, n2 = int(res.sum()), int((out == 2).sum())
            e2, sd = p2[res].sum(), np.sqrt((p2[res] * (1 - p2[res])).sum())
            un = tau_star[idx][out == 0]
            rng_txt = f"[{un.min():.2f}, {un.max():.2f}], median {np.median(un):.2f}" if un.size else "none"
            print(f"{name:>28s} {n:9d} {int((out == 0).sum()):6d} {n2 / n:8.3f} {e2 / n:8.3f} {(n2 - e2) / n:+7.3f} "
                  f"{(n2 - e2) / sd:6.2f}   {rng_txt}")
            summ[(eps, ci)] = (idx, out, res, p2)

    e0 = eps_list[-1]
    print(f"\nobserved / predicted D2 fraction by tau* bin at eps = {e0:g}")
    print(f"{'case':>28s} " + " ".join(f"[{edges[b]:.2f},{edges[b + 1]:.2f})".rjust(15) for b in range(4)))
    for ci, (name, f) in enumerate(CASES):
        idx, out, res, p2 = summ[(e0, ci)]
        t = tau_star[idx]
        cells = []
        for b in range(4):
            m = res & (t >= edges[b]) & (t < edges[b + 1] + (1e-12 if b == 3 else 0.0))
            cells.append(f"{np.mean(out[m] == 2):.3f}/{np.mean(p2[m]):.3f}".rjust(15) if m.any() else " " * 15)
        print(f"{name:>28s} " + " ".join(cells))
    o = [summ[(e0, ci)][0].size and np.mean(summ[(e0, ci)][1][summ[(e0, ci)][2]] == 2) for ci in range(3)]
    print(f"\nmirror check at eps = {e0:g}: D2 fractions of f2 = +1.2 and -1.2 sum to {o[0] + o[2]:.3f} (expected 1; sampling noise ~ 0.02)")


if __name__ == "__main__":
    main()
