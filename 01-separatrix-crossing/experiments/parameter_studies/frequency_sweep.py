"""
Stage 5c: crossing fraction versus forcing frequency at fixed first-order kick strength.

At every frequency the torque amplitude is chosen so that the first-order kick amplitude equals
`--kick` times |S0|. A single kick (kick < 1) cannot cross, so crossings come from accumulation, and
structure in the crossing fraction reflects the timing of successive kicks (resonance).

Predicted resonances use the half-period T_half at S0 (it drifts as S changes):
  constant sign of the relevant flip component (axis 1 for orbits around axis 1): Omega = 2 pi m / T_half
  alternating sign (axis 3 for orbits around axis 1):                              Omega = pi (2m - 1) / T_half

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/frequency_sweep.py --axis 1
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
from analytic import polhode_period  # noqa: E402
from crossing_ensemble import BODY, DIRECTIONS, H0, run_one  # noqa: E402
from perturbed import _constants  # noqa: E402


def eps_for_kick(axis, omega, kick, dT):
    g = DIRECTIONS[axis]
    c3a, c1a, A, B, lam = _constants(BODY, H0)
    C = abs(c3a * g[0] * A - c1a * g[2] * B)
    per_eps = 2.0 * C * (np.pi / lam) / np.cosh(np.pi * omega / (2.0 * lam))
    return kick * abs(2.0 * dT) / per_eps


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--axis", type=int, choices=(1, 3), default=1)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--kick", type=float, default=0.6, help="first-order kick amplitude / |S0|")
    p.add_argument("--omega-min", type=float, default=0.05)
    p.add_argument("--omega-max", type=float, default=0.75)
    p.add_argument("--n-omega", type=int, default=141)
    p.add_argument("--nphase", type=int, default=32)
    p.add_argument("--tobs", type=float, default=1300.0)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    T_half = polhode_period(BODY, BODY.separatrix_energy(H0) + a.dT, H0) / 2.0
    alternating = (a.axis == 3 and a.dT > 0) or (a.axis == 1 and a.dT < 0)
    res, m = [], 1
    while True:
        om_m = (np.pi * (2 * m - 1) if alternating else 2 * np.pi * m) / T_half
        if om_m > a.omega_max:
            break
        res.append(om_m)
        m += 1
    print(f"axis {a.axis}, S0 = {2 * a.dT:.2e}, T_half = {T_half:.3f}, kick/S0 = {a.kick}, "
          f"sign alternates between flips: {alternating}")
    print("predicted resonances: " + ", ".join(f"{x:.4f}" for x in res))

    omegas = np.linspace(a.omega_min, a.omega_max, a.n_omega)
    phases = np.linspace(0.0, 2 * np.pi, a.nphase, endpoint=False)
    eps_of = {om: eps_for_kick(a.axis, om, a.kick, a.dT) for om in omegas}
    print(f"eps ranges from {min(eps_of.values()):.2e} to {max(eps_of.values()):.2e}")
    jobs = [(a.axis, eps_of[om], om, ph, a.dT, a.tobs) for om in omegas for ph in phases]
    print(f"{len(jobs)} runs on {a.workers} workers", flush=True)
    results = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for i, r in enumerate(ex.map(run_one, jobs, chunksize=4), 1):
            results.append(r)
            if i % max(1, len(jobs) // 10) == 0:
                print(f"  {i}/{len(jobs)} done", flush=True)
    R = np.array(results, dtype=float)
    print(f"integration failures: {int(np.sum(R[:, 6] == 0))}")

    tag = f"axis{a.axis}_kick{a.kick:g}_dT{a.dT:g}"
    out_csv = ROOT / "results" / "data" / f"frequency_sweep_{tag}.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["omega", "eps", "phase", "crossed", "t_first", "min_S_over_S0", "ok", "n_midpoints"])
        w.writerows(results)

    frac = np.zeros(len(omegas)); medmin = np.zeros(len(omegas)); worst = np.zeros(len(omegas))
    for i, om in enumerate(omegas):
        sel = R[(R[:, 0] == om) & (R[:, 6] == 1)]
        frac[i] = sel[:, 3].mean()
        medmin[i] = np.median(sel[:, 5])
        worst[i] = sel[:, 5].min()

    print(f"\nfrequencies with crossing fraction >= 0.1 (contiguous groups):")
    mask, i = frac >= 0.1, 0
    while i < len(mask):
        if mask[i]:
            j = i
            while j + 1 < len(mask) and mask[j + 1]:
                j += 1
            k = i + int(np.argmax(frac[i:j + 1]))
            print(f"  Omega in [{omegas[i]:.3f}, {omegas[j]:.3f}], peak {frac[k]:.3f} at Omega = {omegas[k]:.3f}")
            i = j + 1
        else:
            i += 1
    print(f"frequencies with any crossing: {int(np.sum(frac > 0))} of {len(omegas)}; "
          f"highest fraction overall: {frac.max():.3f} at Omega = {omegas[int(np.argmax(frac))]:.3f}")

    fig, axs = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    axs[0].plot(omegas, frac, "o-", ms=3, color="tab:blue")
    axs[1].plot(omegas, medmin, "-", color="tab:green", label="median over phases")
    axs[1].plot(omegas, worst, "--", color="tab:red", label="worst phase")
    axs[1].axhline(0, color="crimson", lw=0.8)
    axs[1].set_yscale("symlog", linthresh=0.1)
    for ax in axs:
        for k, x in enumerate(res):
            ax.axvline(x, color="k", ls=":", lw=1, label="predicted resonance" if (k == 0 and ax is axs[0]) else None)
        ax.grid(alpha=0.3, which="both")
    axs[0].set_ylabel("fraction of phases that cross"); axs[0].set_ylim(-0.03, 1.03)
    axs[0].set_title(f"axis {a.axis}, first-order kick = {a.kick:g} x S0 at every frequency")
    axs[1].set_ylabel("lowest S/S0 (negative = crossed)"); axs[1].set_xlabel("torque frequency Omega")
    axs[0].legend(); axs[1].legend(loc="lower right")
    fig.tight_layout()
    out_fig = ROOT / "results" / "figures" / f"frequency_sweep_{tag}.png"
    fig.savefig(out_fig, dpi=140)
    print(f"\nsaved {out_csv}\nsaved {out_fig}")


if __name__ == "__main__":
    main()
