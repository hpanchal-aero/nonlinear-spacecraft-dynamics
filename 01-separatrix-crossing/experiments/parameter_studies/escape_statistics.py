"""
Stage 6: escape statistics of the separatrix map (axis-1 torque) versus kick strength kappa.

For each (omega, kappa) a grid of starting points (s0 log-spaced, psi0 uniform) is iterated for `nflips` flips.
'Escape' = s <= 0 (crossing of the separatrix, downward) or s >= s_cap (thrown upward).
Chaotic trapped orbit = never escaped and Lyapunov exponent per flip > thr (a convention).
Chirikov-type guide: the map's local stochasticity parameter is K_eff(s) = kappa omega / (lambda s)
(using d tau / d s = -1/(lambda s)); chaos is expected where K_eff >~ 1, i.e. s <~ kappa omega / lambda.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/escape_statistics.py
"""
import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from model import RigidBody  # noqa: E402
from poincare import iterate_map  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
TWO_PI = 2.0 * np.pi
CHECK = (10, 20, 40, 100, 300, 1000, 3000)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omegas", type=float, nargs="+", default=[0.18, 0.30])
    p.add_argument("--kappas", type=float, nargs="+", default=[0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2])
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--nflips", type=int, default=3000)
    p.add_argument("--n-s", type=int, default=96)
    p.add_argument("--n-psi", type=int, default=96)
    p.add_argument("--s-lo", type=float, default=0.02)
    p.add_argument("--s-hi", type=float, default=20.0)
    p.add_argument("--s-cap", type=float, default=1e4)
    p.add_argument("--thr", type=float, default=0.01)
    a = p.parse_args()

    S_ref = 2.0 * a.dT
    lam = BODY.saddle_growth_rate(H0)
    s_vals = np.logspace(np.log10(a.s_lo), np.log10(a.s_hi), a.n_s)
    psi_vals = np.linspace(0.0, TWO_PI, a.n_psi, endpoint=False)
    SS, PP = np.meshgrid(s_vals, psi_vals, indexing="ij")
    s_flat = SS.ravel()
    print(f"S_ref = {S_ref:.1e}; {a.n_s}x{a.n_psi} = {s_flat.size} starting points, s0 from {a.s_lo} to {a.s_hi}, "
          f"{a.nflips} flips; lambda = {lam:.4f}")

    results = {}
    for om in a.omegas:
        print(f"\n=========== Omega = {om} ===========")
        print(f"{'kappa':>6s} {'esc':>6s} {'up':>6s} {'wall':>7s} {'wall10':>7s} {'med t':>6s} {'p90 t':>6s} "
              f"{'>100':>6s} {'rate100-1000':>13s} {'trapped chaotic':>16s} {'chirikov s':>10s}")
        for kap in a.kappas:
            R = iterate_map(BODY, H0, S_ref, kap, om, s_flat, PP.ravel(), a.nflips, thin=a.nflips, s_max=a.s_cap)
            down = R.escaped & ~R.upward
            n = s_flat.size
            wall = s_flat[down].max() if down.any() else np.nan
            row_frac = down.reshape(a.n_s, a.n_psi).mean(axis=1)
            w10 = s_vals[row_frac >= 0.1].max() if np.any(row_frac >= 0.1) else np.nan
            f = R.esc_flip[down]
            if f.size:
                med, p90 = np.median(f), np.percentile(f, 90)
                surv = {k: np.mean(f > k) for k in CHECK}
                if surv[100] > 0 and surv[1000] > 0:
                    rate = np.log(surv[100] / surv[1000]) / 900.0
                else:
                    rate = np.nan
            else:
                med = p90 = np.nan
                surv = {k: np.nan for k in CHECK}
                rate = np.nan
            chaotic = float(np.mean(R.alive & (R.lyap > a.thr)))
            results[(om, kap)] = dict(esc=down.mean(), wall=wall, w10=w10, surv=surv, tail=surv[100], chaotic=chaotic)
            print(f"{kap:6.2f} {down.mean():6.3f} {R.upward.mean():6.3f} {wall:7.3f} {w10:7.3f} {med:6.0f} {p90:6.0f} "
                  f"{surv[100]:6.3f} {rate:13.4f} {chaotic:16.4f} {kap * om / lam:10.3f}")

    fig, axs = plt.subplots(2, 2, figsize=(13, 9.5))
    cols = {0: "tab:blue", 1: "tab:orange", 2: "tab:green"}
    for i, om in enumerate(a.omegas):
        ks = np.array(a.kappas)
        axs[0, 0].loglog(ks, [results[(om, k)]["wall"] for k in a.kappas], "o-", color=cols.get(i, "k"),
                         label=f"Omega = {om}: highest escaping s0")
        axs[0, 0].loglog(ks, [results[(om, k)]["w10"] for k in a.kappas], "s--", color=cols.get(i, "k"), ms=4,
                         label=f"Omega = {om}: highest s0 with >=10% of phases escaping")
        axs[0, 1].semilogx(ks, [results[(om, k)]["tail"] for k in a.kappas], "o-", color=cols.get(i, "k"),
                           label=f"Omega = {om}: share of escapers taking > 100 flips")
        axs[0, 1].semilogx(ks, [results[(om, k)]["chaotic"] for k in a.kappas], "^:", color=cols.get(i, "k"),
                           label=f"Omega = {om}: share of ALL points trapped and chaotic")
    axs[0, 0].set_xlabel("kick strength kappa = K / S_ref"); axs[0, 0].set_ylabel("starting s0")
    axs[0, 0].set_title("height of the escape region (wall)", fontsize=10)
    axs[0, 1].set_xlabel("kick strength kappa"); axs[0, 1].set_title("late escapes and trapped chaos", fontsize=10)
    for j, om in enumerate(a.omegas[:2]):
        ax = axs[1, j]
        for k, kap in enumerate(a.kappas):
            sv = results[(om, kap)]["surv"]
            xs = [c for c in CHECK if np.isfinite(sv[c])]
            if xs:
                ax.loglog(xs, [max(sv[c], 1e-4) for c in xs], "o-", ms=3, label=f"kappa = {kap}")
        ax.set_xlabel("number of flips n"); ax.set_ylabel("share of escapers still trapped after n flips")
        ax.set_title(f"survival of escaping orbits, Omega = {om}", fontsize=10)
        ax.legend(fontsize=7)
    for ax in (axs[0, 0], axs[0, 1]):
        ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=6)
    for ax in axs[1]:
        ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    out = ROOT / "results" / "figures" / f"escape_statistics_dT{a.dT:g}.png"
    fig.savefig(out, dpi=130)
    print(f"\nsaved {out}")


if __name__ == "__main__":
    main()
