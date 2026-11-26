"""
Stage 6 (Q3): compare the separatrix map with full simulations stored in sweep CSV files.
Every run (omega, eps, phase) in a CSV is re-run through the map; outcomes (crossed or not) are compared
run by run and as crossing fraction versus Omega. A 'frozen-period' map (period fixed at T_half(S0)) is a
diagnostic. No parameter of the map is fitted.

Usage (from the repository root):
  default: the three stored sweeps at dT = 1e-4
      .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/compare_map_vs_simulation.py
  one dataset (a file name in results/data):
      .venv/bin/python ...compare_map_vs_simulation.py --csv frequency_sweep_axis1_kick0.4_dT0.001.csv --axis 1 --dT 1e-3
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from model import RigidBody  # noqa: E402
from separatrix_map import run_map  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
DATA = ROOT / "results" / "data"
DEFAULTS = [
    ("axis 1, first-order kick = 0.6 S0", "frequency_sweep_axis1_kick0.6_dT0.0001.csv", 1, 1e-4),
    ("axis 3, first-order kick = 0.6 S0", "frequency_sweep_axis3_kick0.6_dT0.0001.csv", 3, 1e-4),
    ("axis 1, first-order kick = 0.3 S0", "frequency_sweep_axis1_kick0.3_dT0.0001.csv", 1, 1e-4),
]


def _work(job):
    axis, eps, om, ph, dT, tobs = job
    full = run_map(BODY, H0, axis, eps, om, ph, dT, tobs)[3]
    frozen = run_map(BODY, H0, axis, eps, om, ph, dT, tobs, frozen=True)[3]
    return int(full), int(frozen)


def per_omega(om, flag):
    u = np.unique(om)
    return u, np.array([flag[om == x].mean() for x in u])


def groups(om, frac, thr=0.1):
    out, i = [], 0
    while i < len(om):
        if frac[i] >= thr:
            j = i
            while j + 1 < len(om) and frac[j + 1] >= thr:
                j += 1
            k = i + int(np.argmax(frac[i:j + 1]))
            out.append(f"[{om[i]:.3f},{om[j]:.3f}] peak {frac[k]:.2f} at {om[k]:.3f}")
            i = j + 1
        else:
            i += 1
    return out


def stats(x, s):
    tp = int(np.sum((x == 1) & (s == 1))); fp = int(np.sum((x == 1) & (s == 0)))
    fn = int(np.sum((x == 0) & (s == 1))); tn = int(np.sum((x == 0) & (s == 0)))
    prec = tp / (tp + fp) if tp + fp else float("nan")
    rec = tp / (tp + fn) if tp + fn else float("nan")
    return tp, fp, fn, tn, (tp + tn) / len(s), prec, rec


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--csv", default=None)
    p.add_argument("--axis", type=int, choices=(1, 3), default=1)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--tobs", type=float, default=1300.0)
    a = p.parse_args()
    datasets = [(a.csv, a.csv, a.axis, a.dT)] if a.csv else DEFAULTS
    workers = min(14, os.cpu_count() or 1)
    found = [d for d in datasets if (DATA / d[1]).exists()]
    fig, axs = plt.subplots(len(found), 1, figsize=(11, 3.3 * len(found)))
    axs = np.atleast_1d(axs)
    for ax, (label, fname, axis, dT) in zip(axs, found):
        d = pd.read_csv(DATA / fname)
        d = d[d.ok == 1].reset_index(drop=True)
        jobs = [(axis, float(r.eps), float(r.omega), float(r.phase), dT, a.tobs) for r in d.itertuples()]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            res = np.array(list(ex.map(_work, jobs, chunksize=64)))
        m, fz, s = res[:, 0], res[:, 1], d.crossed.values.astype(int)
        om = np.round(d.omega.values, 6)
        u, f_sim = per_omega(om, s)
        _, f_map = per_omega(om, m)
        _, f_fz = per_omega(om, fz)
        print(f"\n=== {label}: {len(d)} runs, dT = {dT:g}, simulation crosses in {s.mean():.3f} of runs "
              f"(trivial 'never crosses' agreement = {1 - s.mean():.3f}) ===")
        for name, x in (("map", m), ("frozen-period map", fz)):
            tp, fp, fn, tn, agree, prec, rec = stats(x, s)
            print(f"  {name:18s}: agreement {agree:.3f}; found {tp}/{tp + fn} true crossings (recall {rec:.2f}); "
                  f"false alarms {fp} (precision {prec:.2f})")
        print(f"  RMS difference of crossing fraction vs Omega: map {np.sqrt(np.mean((f_map - f_sim) ** 2)):.3f}, "
              f"frozen {np.sqrt(np.mean((f_fz - f_sim) ** 2)):.3f}")
        for name, f in (("simulation", f_sim), ("map", f_map), ("frozen", f_fz)):
            print(f"  peaks, {name:10s}: " + "; ".join(groups(u, f)))
        ax.plot(u, f_sim, "-", color="tab:blue", label="full simulation")
        ax.plot(u, f_map, "--", color="tab:orange", label="separatrix map")
        ax.plot(u, f_fz, ":", color="gray", label="map, period frozen at T_half(S0)")
        ax.set_title(label); ax.set_ylabel("crossing fraction"); ax.set_ylim(-0.03, 1.03)
        ax.grid(alpha=0.3); ax.legend(fontsize=8)
    axs[-1].set_xlabel("torque frequency Omega")
    fig.tight_layout()
    out = ROOT / "results" / "figures" / ("map_vs_simulation.png" if not a.csv
                                          else f"map_vs_simulation_{Path(a.csv).stem}.png")
    fig.savefig(out, dpi=140)
    print(f"\nsaved {out}")


if __name__ == "__main__":
    main()
