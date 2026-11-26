"""
Stage 6: mixed torque directions in the 1-3 plane, g = (cos beta, 0, sin beta); beta = 0 is axis 1,
beta = 90 degrees is axis 3. The separatrix map (fast) scans all angles; full simulations check selected angles.

At every frequency and angle, eps is set so that the LARGEST first-order kick (over the two alternating flip
types) equals `--kick` times S0. Kick on flip n: K_n = P (c3a A cos(beta) - c1a B sin(beta) sigma3_n).
Constant part -> resonances at Omega = 2 pi m / T_half ('c' family);
alternating part -> resonances at Omega = pi (2m - 1) / T_half ('a' family).

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/mixed_direction_study.py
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
from crossing_ensemble import BODY, H0, start_state  # noqa: E402
from perturbed import PeriodicTorque, _constants, make_rhs  # noqa: E402
from separatrix_map_general import run_map_dir  # noqa: E402


def eps_for_peak_kick(beta_deg, omega, kick, dT):
    b = np.radians(beta_deg)
    c3a, c1a, A, B, lam = _constants(BODY, H0)
    weight = c3a * A * np.cos(b) + c1a * B * np.sin(b)  # largest |c3a g1 A - c1a g3 sigma3 B|, beta in [0, 90]
    per_eps = 2.0 * weight * (np.pi / lam) / np.cosh(np.pi * omega / (2.0 * lam))
    return kick * abs(2.0 * dT) / per_eps


def _map_job(job):
    beta, eps, om, ph, dT, tobs = job
    b = np.radians(beta)
    return int(run_map_dir(BODY, H0, (np.cos(b), 0.0, np.sin(b)), eps, om, ph, dT, tobs)[3])


def _sim_job(job):
    beta, eps, om, ph, dT, tobs = job
    b = np.radians(beta)
    rhs = make_rhs(BODY, PeriodicTorque((np.cos(b), 0.0, np.sin(b)), eps, om, ph))
    h0 = start_state(dT)
    try:
        sol = solve_ivp(rhs, (0.0, tobs), h0, method="DOP853", rtol=1e-10, atol=1e-13,
                        events=lambda t, h: rhs(t, h)[1])
        if not sol.success:
            raise RuntimeError(sol.message)
    except Exception:  # noqa: BLE001
        return -1
    ye = np.vstack([h0, np.asarray(sol.y_events[0]).reshape(-1, 3)])
    ratio = separatrix_function(BODY, ye.T) / separatrix_function(BODY, h0)
    return int(np.any(ratio <= 0.0))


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


def stats(x, s):
    tp = int(np.sum((x == 1) & (s == 1))); fp = int(np.sum((x == 1) & (s == 0)))
    fn = int(np.sum((x == 0) & (s == 1))); tn = int(np.sum((x == 0) & (s == 0)))
    prec = tp / (tp + fp) if tp + fp else float("nan")
    rec = tp / (tp + fn) if tp + fn else float("nan")
    return tp, fp, fn, tn, (tp + tn) / len(s), prec, rec


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--kick", type=float, default=0.4)
    p.add_argument("--beta-step", type=float, default=5.0)
    p.add_argument("--omega-min", type=float, default=0.05)
    p.add_argument("--omega-max", type=float, default=0.75)
    p.add_argument("--n-omega", type=int, default=141)
    p.add_argument("--nphase", type=int, default=32)
    p.add_argument("--tobs", type=float, default=1300.0)
    p.add_argument("--simulate-betas", type=float, nargs="*", default=[30.0, 60.0])
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    betas = np.arange(0.0, 90.0 + 1e-9, a.beta_step)
    omegas = np.linspace(a.omega_min, a.omega_max, a.n_omega)
    phases = np.linspace(0.0, 2 * np.pi, a.nphase, endpoint=False)
    T_half = polhode_period(BODY, BODY.separatrix_energy(H0) + a.dT, H0) / 2.0
    fam = []
    for m in range(1, 12):
        for name, x in ((f"c{m}", 2 * np.pi * m / T_half), (f"a{m}", np.pi * (2 * m - 1) / T_half)):
            if x <= a.omega_max + 0.15:
                fam.append((name, x))
    print(f"S0 = {2 * a.dT:.1e}, T_half = {T_half:.3f}, peak kick = {a.kick} S0, window {a.tobs:g}")
    print("naive resonances: " + ", ".join(f"{n}={x:.3f}" for n, x in sorted(fam, key=lambda t: t[1])))

    jobs = [(b, eps_for_peak_kick(b, om, a.kick, a.dT), om, ph, a.dT, a.tobs)
            for b in betas for om in omegas for ph in phases]
    print(f"map scan: {len(jobs)} runs", flush=True)
    c3a, c1a, A, B, lam = _constants(BODY, H0)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = np.array(list(ex.map(_map_job, jobs, chunksize=256)))
        F = res.reshape(len(betas), len(omegas), len(phases)).mean(axis=2)

        out_map = ROOT / "results" / "data" / f"mixed_direction_map_kick{a.kick:g}_dT{a.dT:g}.csv"
        with open(out_map, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["beta_deg", "omega", "crossing_fraction_map"])
            for i, b in enumerate(betas):
                for j, om in enumerate(omegas):
                    w.writerow([b, om, F[i, j]])

        print(f"\n{'beta':>5s} {'a':>7s} {'b':>7s}   peaks of the map (Omega, fraction, nearest naive resonance, ratio)")
        for b in (0, 15, 30, 45, 60, 75, 90):
            i = np.where(np.isclose(betas, b))[0]
            if i.size:
                aw, bw = c3a * A * np.cos(np.radians(b)), c1a * B * np.sin(np.radians(b))
                print(f"{b:5d} {aw:7.4f} {bw:7.4f}   {describe(peaks(omegas, F[i[0]]), fam)}")

        sims = {}
        for sb in a.simulate_betas:
            sj = [(sb, eps_for_peak_kick(sb, om, a.kick, a.dT), om, ph, a.dT, a.tobs)
                  for om in omegas for ph in phases]
            print(f"\nfull simulation at beta = {sb:g} deg: {len(sj)} runs", flush=True)
            sim = np.array(list(ex.map(_sim_job, sj, chunksize=4)))
            mp = np.array(list(ex.map(_map_job, sj, chunksize=64)))
            sims[sb] = (sim, mp)
            fails = int(np.sum(sim < 0))
            ok = sim >= 0
            s, m_ = sim[ok], mp[ok]
            print(f"  integration failures: {fails}; simulation crosses in {s.mean():.3f} of runs "
                  f"(trivial 'never crosses' agreement {1 - s.mean():.3f})")
            tp, fp, fn, tn, agree, prec, rec = stats(m_, s)
            print(f"  map: agreement {agree:.3f}; found {tp}/{tp + fn} true crossings (recall {rec:.2f}); "
                  f"false alarms {fp} (precision {prec:.2f})")
            fs = np.where(sim.reshape(len(omegas), len(phases)) < 0, np.nan,
                          sim.reshape(len(omegas), len(phases))).astype(float)
            f_sim = np.nanmean(fs, axis=1)
            f_map = mp.reshape(len(omegas), len(phases)).mean(axis=1)
            print(f"  RMS difference of crossing fraction vs Omega: {np.sqrt(np.nanmean((f_map - f_sim) ** 2)):.3f}")
            print(f"  peaks, simulation: {describe(peaks(omegas, f_sim), fam)}")
            print(f"  peaks, map       : {describe(peaks(omegas, f_map), fam)}")
            sims[sb] = (f_sim, f_map)
            out_sim = ROOT / "results" / "data" / f"mixed_direction_sim_beta{sb:g}_kick{a.kick:g}_dT{a.dT:g}.csv"
            with open(out_sim, "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["beta_deg", "omega", "eps", "phase", "crossed_sim", "crossed_map"])
                k = 0
                for om in omegas:
                    for ph in phases:
                        w.writerow([sb, om, sj[k][1], ph, sim[k], mp[k]])
                        k += 1

    nsim = len(a.simulate_betas)
    fig = plt.figure(figsize=(12, 4.6 + 2.5 * nsim))
    gs = fig.add_gridspec(1 + nsim, 1, height_ratios=[1.7] + [1] * nsim)
    ax0 = fig.add_subplot(gs[0])
    im = ax0.imshow(F, origin="lower", aspect="auto", vmin=0, vmax=1, cmap="viridis",
                    extent=[omegas[0], omegas[-1], betas[0] - a.beta_step / 2, betas[-1] + a.beta_step / 2])
    for k, (n, x) in enumerate(sorted(fam, key=lambda t: t[1])):
        if omegas[0] <= x <= omegas[-1]:
            ax0.axvline(x, color="white" if n[0] == "c" else "magenta", ls="--" if n[0] == "c" else ":", lw=1.1)
    ax0.plot([], [], color="white", ls="--", label="c family: 2 pi m / T_half (constant kick part)")
    ax0.plot([], [], color="magenta", ls=":", label="a family: pi (2m-1) / T_half (alternating part)")
    ax0.axhline(np.degrees(np.arctan(BODY.separatrix_slope())), color="red", lw=0.8)
    ax0.set_ylabel("torque direction angle beta (deg)\n0 = axis 1, 90 = axis 3")
    ax0.set_title(f"Separatrix map: crossing fraction, peak kick = {a.kick} S0, S0 = {2 * a.dT:.0e}")
    ax0.legend(fontsize=7, loc="upper right")
    fig.colorbar(im, ax=ax0, label="crossing fraction")
    for k, sb in enumerate(a.simulate_betas):
        ax = fig.add_subplot(gs[1 + k])
        f_sim, f_map = sims[sb]
        ax.plot(omegas, f_sim, "-", color="tab:blue", label="full simulation")
        ax.plot(omegas, f_map, "--", color="tab:orange", label="separatrix map")
        ax.set_title(f"beta = {sb:g} deg"); ax.set_ylabel("crossing fraction"); ax.set_ylim(-0.03, 1.03)
        ax.grid(alpha=0.3); ax.legend(fontsize=8)
    fig.axes[-1].set_xlabel("torque frequency Omega")
    ax0.set_xlabel("torque frequency Omega")
    fig.tight_layout()
    out = ROOT / "results" / "figures" / f"mixed_direction_kick{a.kick:g}_dT{a.dT:g}.png"
    fig.savefig(out, dpi=140)
    print(f"\nsaved {out_map}\nsaved {out}")


if __name__ == "__main__":
    main()
