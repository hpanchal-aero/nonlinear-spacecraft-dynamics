"""
Stage 6 test: crossing fraction versus forcing frequency at FIXED torque amplitude eps.
At high Omega the first-order kick is exponentially small, so any crossing there is not explained by the
first-order mechanism (open item O1).

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/frequency_sweep_fixed_eps.py --axis 1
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

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from crossing_ensemble import kick_over_S0, run_one  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--axis", type=int, choices=(1, 3), default=1)
    p.add_argument("--eps", type=float, default=1e-4)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--omega-min", type=float, default=0.1)
    p.add_argument("--omega-max", type=float, default=2.0)
    p.add_argument("--n-omega", type=int, default=96)
    p.add_argument("--nphase", type=int, default=32)
    p.add_argument("--tobs", type=float, default=1300.0)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    omegas = np.linspace(a.omega_min, a.omega_max, a.n_omega)
    phases = np.linspace(0.0, 2 * np.pi, a.nphase, endpoint=False)
    jobs = [(a.axis, a.eps, om, ph, a.dT, a.tobs) for om in omegas for ph in phases]
    print(f"axis {a.axis}, eps = {a.eps:g} (fixed), S0 = {2 * a.dT:.1e}, {len(jobs)} runs on {a.workers} workers",
          flush=True)
    results = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for i, r in enumerate(ex.map(run_one, jobs, chunksize=4), 1):
            results.append(r)
            if i % max(1, len(jobs) // 10) == 0:
                print(f"  {i}/{len(jobs)} done", flush=True)
    R = np.array(results, dtype=float)
    print(f"integration failures: {int(np.sum(R[:, 6] == 0))}")

    tag = f"axis{a.axis}_eps{a.eps:g}_dT{a.dT:g}"
    out_csv = ROOT / "results" / "data" / f"frequency_sweep_fixed_eps_{tag}.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["omega", "eps", "phase", "crossed", "t_first", "min_S_over_S0", "ok", "n_midpoints"])
        w.writerows(results)

    frac = np.zeros(len(omegas)); worst = np.zeros(len(omegas))
    kick = np.array([kick_over_S0(a.axis, a.eps, om, a.dT) for om in omegas])
    for i, om in enumerate(omegas):
        sel = R[(R[:, 0] == om) & (R[:, 6] == 1)]
        frac[i], worst[i] = sel[:, 3].mean(), sel[:, 5].min()

    print(f"\n{'Omega':>6s} {'kick/S0':>9s} {'fraction':>9s} {'worst min S/S0':>15s}")
    for i in range(0, len(omegas), 2):
        print(f"{omegas[i]:6.2f} {kick[i]:9.4f} {frac[i]:9.3f} {worst[i]:15.3f}")
    hi = omegas >= 0.6
    print(f"\nfor Omega >= 0.6: first-order kick/S0 ranges {kick[hi].min():.1e} to {kick[hi].max():.1e}")
    print(f"  frequencies with any crossing: {int(np.sum(frac[hi] > 0))} of {int(hi.sum())}; "
          f"max fraction {frac[hi].max():.3f} at Omega = {omegas[hi][int(np.argmax(frac[hi]))]:.2f}")
    anyc = np.where(frac > 0)[0]
    if anyc.size:
        print(f"  highest Omega with any crossing: {omegas[anyc[-1]]:.2f} (kick/S0 there: {kick[anyc[-1]]:.1e})")

    fig, axs = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    axs[0].plot(omegas, frac, "o-", ms=3)
    axs[0].set_ylabel("fraction of phases that cross"); axs[0].set_ylim(-0.03, 1.03)
    axs[0].set_title(f"axis {a.axis}, eps = {a.eps:g} fixed")
    axs[1].semilogy(omegas, kick, "-", color="tab:green")
    axs[1].set_ylabel("first-order kick amplitude / S0"); axs[1].set_xlabel("torque frequency Omega")
    for ax in axs:
        ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    out_fig = ROOT / "results" / "figures" / f"frequency_sweep_fixed_eps_{tag}.png"
    fig.savefig(out_fig, dpi=140)
    print(f"\nsaved {out_csv}\nsaved {out_fig}")


if __name__ == "__main__":
    main()
