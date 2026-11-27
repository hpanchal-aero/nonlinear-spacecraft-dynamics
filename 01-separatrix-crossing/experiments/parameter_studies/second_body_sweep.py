"""
Stage 7: frequency sweep for a SECOND body, I = (1, 1.5, 4), axes 1 and 3: full simulation versus the separatrix map.
At every frequency, eps is set so that the first-order kick equals --kick times S0 (S0 = 2 dT). Same conventions as
frequency_sweep.py and compare_map_vs_simulation.py (transition = sign change of S at a linger midpoint).

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/second_body_sweep.py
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
from analytic import polhode_period  # noqa: E402
from bodies import BODY2, start_state  # noqa: E402
from model import RigidBody  # noqa: E402
from perturbed import PeriodicTorque, _constants, make_rhs  # noqa: E402
from separatrix_map import run_map  # noqa: E402

H0 = 1.0
DIRS = {1: (1.0, 0.0, 0.0), 3: (0.0, 0.0, 1.0)}


def eps_for_kick(body, axis, omega, kick, dT):
    c3a, c1a, A, B, lam = _constants(body, H0)
    C = c3a * A if axis == 1 else c1a * B
    return kick * abs(2.0 * dT) / (2.0 * C * (np.pi / lam) / np.cosh(np.pi * omega / (2.0 * lam)))


def _sim_job(job):
    inertia, axis, eps, om, ph, dT, tobs = job
    body = RigidBody(*inertia)
    rhs = make_rhs(body, PeriodicTorque(DIRS[axis], eps, om, ph))
    h0 = start_state(body, H0, dT)
    try:
        sol = solve_ivp(rhs, (0.0, tobs), h0, method="DOP853", rtol=1e-10, atol=1e-13, events=lambda t, h: rhs(t, h)[1])
        if not sol.success:
            raise RuntimeError(sol.message)
    except Exception:  # noqa: BLE001
        return -1
    keep = sol.t_events[0] > 1e-9
    ye = np.vstack([h0, np.asarray(sol.y_events[0]).reshape(-1, 3)[keep]])
    return int(np.any(separatrix_function(body, ye.T) / separatrix_function(body, h0) <= 0.0))


def _map_job(job):
    inertia, axis, eps, om, ph, dT, tobs = job
    return int(run_map(RigidBody(*inertia), H0, axis, eps, om, ph, dT, tobs)[3])


def peaks(om, f, thr=0.2):
    out, i = [], 0
    while i < len(om):
        if f[i] >= thr:
            j = i
            while j + 1 < len(om) and f[j + 1] >= thr:
                j += 1
            k = i + int(np.argmax(f[i:j + 1]))
            out.append((om[k], f[k]))
            i = j + 1
        else:
            i += 1
    return out


def describe(pk, fam):
    parts = []
    for om, fr in pk:
        d, name, x = min((abs(om - x), n, x) for n, x in fam)
        parts.append(f"{om:.3f}({fr:.2f},{name} x{om / x:.2f})")
    return "  ".join(parts) if parts else "none above threshold"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--kick", type=float, default=0.4)
    p.add_argument("--omega-min", type=float, default=0.05)
    p.add_argument("--omega-max", type=float, default=0.85)
    p.add_argument("--n-omega", type=int, default=161)
    p.add_argument("--nphase", type=int, default=32)
    p.add_argument("--tobs", type=float, default=1300.0)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    body = BODY2
    inertia = (body.I1, body.I2, body.I3)
    T_half = polhode_period(body, body.separatrix_energy(H0) + a.dT, H0) / 2.0
    c3a, c1a, A, B, lam = _constants(body, H0)
    print(f"body 2: I = {inertia}, s = {body.separatrix_slope():.4f}, lambda = {lam:.4f}; kick coefficients: "
          f"axis 1 {c3a * A:.4f}, axis 3 {c1a * B:.4f} (ratio {c3a * A / (c1a * B):.4f}); S0 = {2 * a.dT:.1e}, "
          f"T_half = {T_half:.3f}, kick = {a.kick} S0")
    fams = {1: [(f"c{m}", 2 * np.pi * m / T_half) for m in range(1, 8)],
            3: [(f"a{m}", np.pi * (2 * m - 1) / T_half) for m in range(1, 8)]}
    for ax in (1, 3):
        print(f"naive resonances, axis {ax}: " + ", ".join(f"{n}={x:.3f}" for n, x in fams[ax] if x < a.omega_max + 0.1))

    omegas = np.linspace(a.omega_min, a.omega_max, a.n_omega)
    phases = np.linspace(0.0, 2 * np.pi, a.nphase, endpoint=False)
    res_all, curves = {}, {}
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for ax in (1, 3):
            jobs = [(inertia, ax, eps_for_kick(body, ax, om, a.kick, a.dT), om, ph, a.dT, a.tobs)
                    for om in omegas for ph in phases]
            print(f"\naxis {ax}: {len(jobs)} full simulations + map runs", flush=True)
            sim = np.array(list(ex.map(_sim_job, jobs, chunksize=4)))
            mp = np.array(list(ex.map(_map_job, jobs, chunksize=64)))
            ok = sim >= 0
            s, m_ = sim[ok], mp[ok]
            tp = int(np.sum((m_ == 1) & (s == 1))); fp = int(np.sum((m_ == 1) & (s == 0)))
            fn = int(np.sum((m_ == 0) & (s == 1))); tn = int(np.sum((m_ == 0) & (s == 0)))
            f_sim = np.array([np.mean(sim[i * a.nphase:(i + 1) * a.nphase][ok[i * a.nphase:(i + 1) * a.nphase]]) for i in range(len(omegas))])
            f_map = np.array([np.mean(mp[i * a.nphase:(i + 1) * a.nphase]) for i in range(len(omegas))])
            print(f"  failures {int((~ok).sum())}; simulation crosses in {s.mean():.3f} of runs (trivial agreement {1 - s.mean():.3f})")
            print(f"  map: agreement {(tp + tn) / s.size:.3f}; recall {tp / max(tp + fn, 1):.2f} ({tp}/{tp + fn}); "
                  f"precision {tp / max(tp + fp, 1):.2f}; RMS difference of crossing fraction vs Omega {np.sqrt(np.mean((f_map - f_sim) ** 2)):.3f}")
            print(f"  peaks, simulation: {describe(peaks(omegas, f_sim), fams[ax])}")
            print(f"  peaks, map       : {describe(peaks(omegas, f_map), fams[ax])}")
            curves[ax] = (f_sim, f_map)
            out = ROOT / "results" / "data" / f"second_body_sweep_axis{ax}_dT{a.dT:g}.csv"
            with open(out, "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["omega", "eps", "phase", "crossed_sim", "crossed_map"])
                for j, jb in enumerate(jobs):
                    w.writerow([jb[3], jb[2], jb[4], sim[j], mp[j]])
    both = sorted([(x, n, ax) for ax in (1, 3) for n, x in fams[ax]], key=lambda t: t[0])
    print("\nnaive resonance order: " + " < ".join(f"{n}({x:.3f})" for x, n, _ in both if x < a.omega_max))

    fig, axs = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    for k, ax in enumerate((1, 3)):
        f_sim, f_map = curves[ax]
        axs[k].plot(omegas, f_sim, "-", color="tab:blue", label="full simulation")
        axs[k].plot(omegas, f_map, "--", color="tab:orange", label="separatrix map")
        for n, x in fams[ax]:
            if x < a.omega_max:
                axs[k].axvline(x, color="k", ls=":", lw=1)
        axs[k].set_title(f"body 2, I = {inertia}, axis {ax}, kick = {a.kick} S0 (dotted: naive resonances)")
        axs[k].set_ylabel("crossing fraction"); axs[k].set_ylim(-0.03, 1.03); axs[k].grid(alpha=0.3); axs[k].legend(fontsize=8)
    axs[1].set_xlabel("torque frequency Omega")
    fig.tight_layout()
    out = ROOT / "results" / "figures" / f"second_body_sweep_dT{a.dT:g}.png"
    fig.savefig(out, dpi=140)
    print(f"saved {out}")


if __name__ == "__main__":
    main()
