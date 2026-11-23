"""
Stage 4 figure: period of the polhode versus distance from the separatrix energy.

Run from the repository root:
    .venv/bin/python 01-separatrix-crossing/experiments/baseline/period_figure.py
Output: 01-separatrix-crossing/results/figures/period_vs_energy.png
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from analytic import polhode_period, start_state_h2_zero  # noqa: E402
from model import RigidBody  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
T_SEP = BODY.separatrix_energy(H0)
LAM = BODY.saddle_growth_rate(H0)
OUT = ROOT / "results" / "figures" / "period_vs_energy.png"


def numeric_period(dT):
    T = T_SEP + dT
    P = polhode_period(BODY, T, H0)
    sol = solve_ivp(BODY.rhs, (0.0, 1.2 * P), start_state_h2_zero(BODY, T, H0), method="DOP853",
                    rtol=1e-13, atol=1e-15, events=lambda t, h: h[1])
    te = sol.t_events[0]
    return te[te > 1e-9][1]  # second zero crossing = one full period


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    x = np.logspace(-9, -1.1, 400)
    xm = np.logspace(-9, np.log10(0.08), 400)
    P_plus = np.array([polhode_period(BODY, T_SEP + d, H0) for d in x])
    P_minus = np.array([polhode_period(BODY, T_SEP - d, H0) for d in xm])
    pts_plus = np.logspace(-9, -1.1, 9)
    pts_minus = np.logspace(-9, np.log10(0.08), 9)
    N_plus = np.array([numeric_period(d) for d in pts_plus])
    N_minus = np.array([numeric_period(-d) for d in pts_minus])
    rel = max(np.max(np.abs(N_plus / [polhode_period(BODY, T_SEP + d, H0) for d in pts_plus] - 1)),
              np.max(np.abs(N_minus / [polhode_period(BODY, T_SEP - d, H0) for d in pts_minus] - 1)))
    print(f"integrator vs formula at {len(pts_plus) + len(pts_minus)} points: "
          f"max relative difference = {rel:.2e}")
    print(f"{'|dT|':>9s} {'P(+dT)':>10s} {'P(-dT)':>10s} {'asymptote':>10s}")
    for d in (1e-9, 1e-7, 1e-5, 1e-3):
        print(f"{d:9.0e} {polhode_period(BODY, T_SEP + d, H0):10.3f} "
              f"{polhode_period(BODY, T_SEP - d, H0):10.3f} {2 / LAM * np.log(1 / d):10.3f}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    ax1.semilogx(x, P_plus, color="tab:blue", label="formula, orbit around axis 1 (T > T_sep)")
    ax1.semilogx(xm, P_minus, color="tab:green", label="formula, orbit around axis 3 (T < T_sep)")
    ax1.semilogx(pts_plus, N_plus, "o", color="navy", ms=5, label="integrator")
    ax1.semilogx(pts_minus, N_minus, "s", color="darkgreen", ms=5, mfc="none", label="integrator")
    xa = np.logspace(-9, -3, 50)
    ax1.semilogx(xa, 2 / LAM * np.log(1 / xa), "k--", lw=1, label="(2/lambda) ln(1/|dT|)")
    ax1.set_xlabel("distance from separatrix energy |T - T_sep|")
    ax1.set_ylabel("period of the motion")
    ax1.set_title("Period diverges logarithmically at the separatrix")
    ax1.grid(alpha=0.3, which="both"); ax1.legend(fontsize=8)
    ax2.semilogx(x, P_plus - 2 / LAM * np.log(1 / x), color="tab:blue", label="T > T_sep")
    ax2.semilogx(xm, P_minus - 2 / LAM * np.log(1 / xm), color="tab:green", label="T < T_sep")
    ax2.axhline(0, color="k", lw=0.8)
    ax2.set_xlabel("|T - T_sep|"); ax2.set_ylabel("period minus asymptote")
    ax2.set_title("Difference from the asymptote (constant is zero here)")
    ax2.grid(alpha=0.3, which="both"); ax2.legend()
    fig.tight_layout(); fig.savefig(OUT, dpi=150)
    print(f"Saved {OUT}")


if __name__ == "__main__":
    main()
