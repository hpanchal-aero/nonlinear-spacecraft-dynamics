"""
Stage 7: validation against an independent published result: the capture probabilities of Bao and Neishtadt
(arXiv:1712.05357, Sect. 4.3, Eqs. 16-18) for separatrix crossing in the rotation of a body with slowly varying inertia.

Ensemble: N samples with target crossing time tau* ~ U(0.15, 0.55) and Andoyer-Deprit angle l0 ~ U(0, 2 pi); the starting
energy is chosen so that the action equals S(tau*) / (2 pi). Each sample is integrated (Eq. 4) to tau = K and classified:
captured in D2 / D3 if E < -5 eps at the end (sign of G1), unresolved otherwise. Expected number of D2 captures:
sum of P_{1,2}(tau*_i) over resolved samples, with binomial variance. The theory is a limit eps -> 0.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/bao_neishtadt_validation.py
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
from scipy.integrate import solve_ivp  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from bao_neishtadt import (G, capture_probabilities, energy_for_area, excess_energy,  # noqa: E402
                           initial_state, make_rhs, sep_area, theta_of)

CASES = [("f = (0, 0, 0)", (0.0, 0.0, 0.0)), ("f2 = +0.1", (0.0, 0.1, 0.0)), ("f2 = +0.2", (0.0, 0.2, 0.0)),
         ("f2 = +0.6 (case II)", (0.0, 0.6, 0.0)), ("f2 = -0.2", (0.0, -0.2, 0.0)),
         ("f = (0.3, 0.2, 0.3)", (0.3, 0.2, 0.3))]
TAU_LO, TAU_HI = 0.15, 0.55


def _energy_job(tau_star):
    return energy_for_area(sep_area(tau_star), 0.0)


def _sim_job(job):
    ci, i, eps, f, energy, l0, K = job
    rhs = make_rhs(eps, f)

    def ev(t, y):
        return excess_energy(t, y, eps)

    ev.direction = -1.0
    try:
        sol = solve_ivp(rhs, (0.0, K / eps), initial_state(energy, l0), method="DOP853", rtol=1e-10, atol=1e-12, events=ev)
        if not sol.success:
            raise RuntimeError(sol.message)
    except Exception:  # noqa: BLE001
        return ci, i, -1, np.nan, np.nan
    yT = sol.y[:, -1]
    outcome = (2 if yT[0] > 0 else 3) if excess_energy(K / eps, yT, eps) < -5.0 * eps else 0
    tau_obs = eps * sol.t_events[0][0] if len(sol.t_events[0]) else np.nan
    return ci, i, outcome, tau_obs, abs(float(np.linalg.norm(yT)) - 1.0)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--n", type=int, default=1000)
    p.add_argument("--eps", type=float, nargs="+", default=[4e-3, 2e-3, 1e-3])
    p.add_argument("--K", type=float, default=0.75)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()
    eps_list = sorted(a.eps, reverse=True)

    rng = np.random.default_rng(20261125)
    tau_star = rng.uniform(TAU_LO, TAU_HI, a.n)
    l0 = rng.uniform(0.0, 2.0 * np.pi, a.n)
    theta_s = np.array([theta_of(t) for t in tau_star])
    print(f"{a.n} samples, tau* in [{TAU_LO}, {TAU_HI}], K = {a.K}; Theta(0.15) = {theta_of(0.15):.4f}, Theta(0.55) = {theta_of(0.55):.4f}")
    print("predicted P_{1,2} at tau* = 0.15 -> 0.55 for each case: " + "; ".join(
        f"{n}: {capture_probabilities(theta_of(0.15), f[1] * G)[0]:.3f} -> {capture_probabilities(theta_of(0.55), f[1] * G)[0]:.3f}"
        for n, f in CASES))
    results = {}
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        energies = np.array(list(ex.map(_energy_job, tau_star, chunksize=8)))
        for eps in eps_list:
            jobs = [(ci, i, eps, f, energies[i], l0[i], a.K) for ci, (_, f) in enumerate(CASES) for i in range(a.n)]
            results[eps] = list(ex.map(_sim_job, jobs, chunksize=4))
            print(f"  done eps = {eps:g}", flush=True)

    summary = {}
    for eps in eps_list:
        print(f"\n=== eps = {eps:g} ===")
        print(f"{'case':>20s} {'resolved':>9s} {'unres':>6s} {'fail':>5s} {'obs D2':>8s} {'pred D2':>8s} {'diff':>7s} {'z':>6s} "
              f"{'med |dtau|':>11s} {'max ||G|-1|':>12s}")
        for ci, (name, f) in enumerate(CASES):
            rows = [r for r in results[eps] if r[0] == ci]
            idx = np.array([r[1] for r in rows]); out = np.array([r[2] for r in rows])
            tobs = np.array([r[3] for r in rows]); nd = np.array([r[4] for r in rows])
            res = (out == 2) | (out == 3)
            p2 = np.array([capture_probabilities(theta_s[i], f[1] * G)[0] for i in idx])
            n, n2 = int(res.sum()), int((out == 2).sum())
            exp_n2, sd = p2[res].sum(), np.sqrt((p2[res] * (1.0 - p2[res])).sum())
            z = (n2 - exp_n2) / sd if sd > 0 else np.nan
            dtau = np.abs(tobs[res] - tau_star[idx][res])
            summary[(eps, ci)] = dict(obs=n2 / n, pred=exp_n2 / n, n=n, idx=idx, out=out, p2=p2, res=res)
            print(f"{name:>20s} {n:9d} {int((out == 0).sum()):6d} {int((out < 0).sum()):5d} {n2 / n:8.3f} {exp_n2 / n:8.3f} "
                  f"{(n2 - exp_n2) / n:+7.3f} {z:6.2f} {np.nanmedian(dtau):11.4f} {np.nanmax(nd[res]):12.1e}")

    e0 = eps_list[-1]
    print(f"\ncombination checks at eps = {e0:g} (sampling sigma of a difference of two fractions ~ 0.02):")
    o = {ci: summary[(e0, ci)]["obs"] for ci in range(len(CASES))}
    print(f"  D2 fractions of case f2 = +0.2 and f2 = -0.2 sum to {o[2] + o[4]:.3f} (expected 1)")
    print(f"  D2 fraction, case f = (0.3, 0.2, 0.3): {o[5]:.3f}, case f2 = +0.2: {o[2]:.3f}; difference {o[5] - o[2]:+.3f}")
    edges = np.linspace(TAU_LO, TAU_HI, 5)
    print(f"\nobserved / predicted D2 fraction by tau* bin at eps = {e0:g}")
    print(f"{'case':>20s} " + " ".join(f"[{edges[b]:.2f},{edges[b + 1]:.2f})".rjust(15) for b in range(4)))
    for ci, (name, f) in enumerate(CASES):
        s = summary[(e0, ci)]
        t = tau_star[s["idx"]]
        cells = []
        for b in range(4):
            m = s["res"] & (t >= edges[b]) & (t < edges[b + 1] + (1e-12 if b == 3 else 0.0))
            cells.append(f"{np.mean(s['out'][m] == 2):.3f}/{np.mean(s['p2'][m]):.3f}".rjust(15) if m.any() else " " * 15)
        print(f"{name:>20s} " + " ".join(cells))

    fig, ax = plt.subplots(figsize=(9, 5.5))
    tt = np.linspace(TAU_LO, TAU_HI, 100)
    nb = 8
    eb = np.linspace(TAU_LO, TAU_HI, nb + 1)
    for ci, (name, f) in enumerate(CASES):
        col = f"C{ci}"
        ax.plot(tt, [capture_probabilities(theta_of(t), f[1] * G)[0] for t in tt], "-", color=col, label=f"{name}: formula")
        s = summary[(e0, ci)]
        t = tau_star[s["idx"]]
        xs, ys, es = [], [], []
        for b in range(nb):
            m = s["res"] & (t >= eb[b]) & (t < eb[b + 1] + (1e-12 if b == nb - 1 else 0.0))
            if m.sum() > 5:
                pbar = np.mean(s["out"][m] == 2)
                xs.append(0.5 * (eb[b] + eb[b + 1])); ys.append(pbar); es.append(np.sqrt(pbar * (1 - pbar) / m.sum()))
        ax.errorbar(xs, ys, yerr=es, fmt="o", ms=4, color=col, capsize=2)
    ax.set_xlabel("predicted crossing time tau*"); ax.set_ylabel(f"fraction captured into D2 (dots: simulation, eps = {e0:g})")
    ax.set_title("Capture into D2: Bao-Neishtadt formula (lines) against simulation (dots, binomial error bars)")
    ax.grid(alpha=0.3); ax.legend(fontsize=7, ncol=2); ax.set_ylim(-0.02, 1.02)
    fig.tight_layout()
    out_fig = ROOT / "results" / "figures" / "bao_neishtadt_validation.png"
    fig.savefig(out_fig, dpi=140)
    print(f"\nsaved {out_fig}")


if __name__ == "__main__":
    main()
