"""
Stage 6: Poincare portrait and Lyapunov exponents of the separatrix map (axis-1 torque).

A grid of starting points (s0, psi0) is iterated for `nflips` flips. Each orbit is classified as
  escaped (crossed the separatrix: s <= 0), trapped & chaotic (Lyapunov exponent > thr), trapped & regular.
This is a portrait of the MAP (validated against full simulations in compare_map_vs_simulation.py,
about 85% recall on crossing runs), not of the full equations.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/poincare_portrait.py --omega 0.18 --kappa 0.4
"""
import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from model import RigidBody  # noqa: E402
from poincare import half_period_vec, iterate_map  # noqa: E402
from separatrix_map import kick_amplitude  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
TWO_PI = 2.0 * np.pi


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omega", type=float, default=0.18)
    p.add_argument("--kappa", type=float, default=0.4, help="first-order kick / S0")
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--nflips", type=int, default=3000)
    p.add_argument("--grid", type=int, default=64)
    p.add_argument("--s-lo", type=float, default=0.05)
    p.add_argument("--s-hi", type=float, default=3.0)
    p.add_argument("--thr", type=float, default=0.01, help="Lyapunov threshold between regular and chaotic")
    p.add_argument("--thin", type=int, default=10)
    p.add_argument("--s-cap", type=float, default=200.0)
    a = p.parse_args()

    S_ref = 2.0 * a.dT
    K1 = kick_amplitude(BODY, H0, 1, 1.0, a.omega)
    eps = a.kappa * S_ref / K1
    T0 = float(half_period_vec(BODY, H0, S_ref))
    print(f"S_ref = {S_ref:.2e}, T_half(S_ref) = {T0:.3f}, phase advance per flip = {a.omega * T0 / TWO_PI:.3f} turns")
    print(f"omega = {a.omega}, kappa = {a.kappa}; torque amplitude for the full equations: eps = {eps:.3e}")
    centres = []
    for m in range(1, 8):
        target = TWO_PI * m / a.omega
        f = lambda s: float(half_period_vec(BODY, H0, S_ref * s)) - target  # noqa: E731
        if f(1e-9) > 0 > f(50.0):
            centres.append((m, brentq(f, 1e-9, 50.0)))
    print("resonance centres s* (tau(s*) = 2 pi m / omega): " + ", ".join(f"m={m}: {x:.4g}" for m, x in centres))

    s_vals = np.linspace(a.s_lo, a.s_hi, a.grid)
    psi_vals = np.linspace(0.0, TWO_PI, a.grid, endpoint=False)
    SS, PP = np.meshgrid(s_vals, psi_vals, indexing="ij")
    R = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, SS.ravel(), PP.ravel(), a.nflips, thin=a.thin, s_max=a.s_cap)
    esc_down = R.escaped & ~R.upward
    cls = np.where(R.escaped, 2, np.where(R.lyap > a.thr, 1, 0))
    n = cls.size
    print(f"\n{n} starting points, {a.nflips} flips: regular {np.sum(cls == 0)}, trapped chaotic {np.sum(cls == 1)}, "
          f"escaped {np.sum(cls == 2)} (of which through the upper limit: {int(R.upward.sum())})")

    print("\nclass fractions by starting s0 band:")
    print(f"{'s0 band':>12s} {'regular':>8s} {'chaotic':>8s} {'escaped':>8s}")
    s_flat = SS.ravel()
    for lo, hi in ((0.0, 0.3), (0.3, 0.6), (0.6, 1.0), (1.0, 2.0), (2.0, 3.01)):
        m = (s_flat >= lo) & (s_flat < hi)
        if m.any():
            print(f"{lo:5.1f}-{hi:5.1f}   {np.mean(cls[m] == 0):8.3f} {np.mean(cls[m] == 1):8.3f} {np.mean(cls[m] == 2):8.3f}")

    ly = R.lyap[R.alive]
    if ly.size:
        print(f"\nLyapunov exponent per flip, trapped orbits (N = {a.nflips}; finite-N floor for regular orbits "
              f"about ln N / N = {np.log(a.nflips) / a.nflips:.4f}):")
        print(f"  5th / 50th / 95th percentile: {np.percentile(ly, 5):.4f} / {np.percentile(ly, 50):.4f} / "
              f"{np.percentile(ly, 95):.4f}; maximum {ly.max():.4f}; fraction above {a.thr}: {np.mean(ly > a.thr):.3f}")

    R1 = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, np.ones(64), np.linspace(0, TWO_PI, 64, endpoint=False),
                     a.nflips, thin=a.nflips, s_max=a.s_cap)
    e1 = R1.escaped & ~R1.upward
    print("\ncross-check, s0 = 1 and 64 uniform phases: fraction escaping within "
          + ", ".join(f"{k} flips: {np.mean(e1 & (R1.esc_flip <= k)):.3f}" for k in (20, 40, a.nflips)))

    ymax = min(a.s_hi + 0.5, 3.5)
    fig, axs = plt.subplots(1, 3, figsize=(18, 5.6))
    for c, col, alpha in ((2, "0.55", 0.35), (0, "tab:blue", 0.6), (1, "tab:red", 0.6)):
        m = cls.ravel() == c
        if m.any() and R.hist_s.size:
            x = np.mod(R.hist_psi[:, m], TWO_PI).ravel()
            y = R.hist_s[:, m].ravel()
            ok = np.isfinite(x) & np.isfinite(y) & (y <= ymax)
            axs[0].scatter(x[ok], y[ok], s=0.3, c=col, alpha=alpha, linewidths=0, rasterized=True)
    axs[0].axhline(0.0, color="k", lw=1)
    for m_, x_ in centres:
        if x_ < ymax:
            axs[0].axhline(x_, color="green", ls="--", lw=0.8)
    axs[0].set_ylim(-0.05, ymax); axs[0].set_xlim(0, TWO_PI)
    axs[0].set_xlabel("torque phase at the flip centre, psi mod 2 pi"); axs[0].set_ylabel("s = S / S0")
    axs[0].set_title("Poincare portrait (grey: orbits that later escape; red: chaotic; blue: regular)", fontsize=9)
    cmap = ListedColormap(["tab:blue", "tab:red", "gold"])
    axs[1].imshow(cls.reshape(a.grid, a.grid), origin="lower", aspect="auto", cmap=cmap, vmin=-0.5, vmax=2.5,
                  extent=[0, TWO_PI, a.s_lo, a.s_hi], interpolation="nearest")
    axs[1].set_xlabel("starting phase psi0"); axs[1].set_ylabel("starting s0")
    axs[1].set_title("outcome for each starting point", fontsize=9)
    axs[1].legend(handles=[Patch(color="tab:blue", label="trapped, regular"), Patch(color="tab:red", label="trapped, chaotic"),
                           Patch(color="gold", label="escaped (crossed the separatrix)")], fontsize=7, loc="upper right")
    tr = R.alive
    colr = np.where(cls.ravel()[tr] == 1, "tab:red", "tab:blue")
    axs[2].scatter(s_flat[tr], R.lyap[tr], s=3, c=colr)
    axs[2].axhline(a.thr, color="k", ls="--", lw=0.8)
    axs[2].set_xlabel("starting s0"); axs[2].set_ylabel("Lyapunov exponent per flip (trapped orbits)")
    axs[2].set_title(f"threshold {a.thr}; finite-N floor {np.log(a.nflips) / a.nflips:.4f}", fontsize=9)
    for ax in axs:
        ax.grid(alpha=0.25)
    fig.suptitle(f"axis 1, Omega = {a.omega}, kick = {a.kappa} S0, S0 = {S_ref:.0e}, {a.nflips} flips", fontsize=11)
    fig.tight_layout()
    out = ROOT / "results" / "figures" / f"poincare_portrait_om{a.omega:g}_kappa{a.kappa:g}_dT{a.dT:g}.png"
    fig.savefig(out, dpi=130)
    print(f"\nsaved {out}")


if __name__ == "__main__":
    main()
