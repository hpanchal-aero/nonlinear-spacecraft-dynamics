"""
Stage 6: is the chaos found in the separatrix map also present in the FULL equations of motion?

The map is run on a grid of starting points (s0 log-spaced, psi0 uniform) for N flips. Three chaotic starts
(trapped, map exponent above `thr`, at the 20th/50th/80th percentile of the map exponents) and two regular starts
(trapped, exponent below 0.008, s0 >= 1, nearest to (1.5, 1.0) and (4.0, 4.0)) are chosen deterministically. For each,
the largest Lyapunov exponent of the full equations (Benettin, variational equations) is computed over N flips and
compared with the map's exponent for the same start. Exponents are per flip. Finite-time floor ~ ln N / N.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/full_lyapunov_check.py
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from crossing_ensemble import BODY, H0, start_state  # noqa: E402
from perturbed import PeriodicTorque  # noqa: E402
from poincare import iterate_map  # noqa: E402
from separatrix_map import half_period, kick_amplitude  # noqa: E402
from variational import lyapunov_benettin  # noqa: E402

TWO_PI = 2.0 * np.pi


def _job(job):
    kind, s0, psi0, eps, om, S_ref, n_flips = job
    T1 = half_period(BODY, H0, S_ref * s0)
    phase = float(np.mod(psi0 - om * 0.5 * T1, TWO_PI))  # torque phase at t = 0 so the first flip centre has phase psi0
    torque = PeriodicTorque((1.0, 0.0, 0.0), eps, om, phase)
    return kind, s0, psi0, lyapunov_benettin(BODY, torque, start_state(0.5 * S_ref * s0), n_flips)


def nearest(cands, s_flat, p_flat, s_t, p_t):
    d = (np.log(s_flat[cands] / s_t)) ** 2 + (np.angle(np.exp(1j * (p_flat[cands] - p_t)))) ** 2
    return cands[int(np.argmin(d))]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omega", type=float, default=0.30)
    p.add_argument("--kappa", type=float, default=0.8)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--nflips", type=int, default=1000)
    p.add_argument("--n-s", type=int, default=96)
    p.add_argument("--n-psi", type=int, default=96)
    p.add_argument("--s-lo", type=float, default=0.02)
    p.add_argument("--s-hi", type=float, default=20.0)
    p.add_argument("--thr", type=float, default=0.01)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    S_ref = 2.0 * a.dT
    eps = a.kappa * S_ref / kick_amplitude(BODY, H0, 1, 1.0, a.omega)
    s_vals = np.logspace(np.log10(a.s_lo), np.log10(a.s_hi), a.n_s)
    psi_vals = np.linspace(0.0, TWO_PI, a.n_psi, endpoint=False)
    SS, PP = np.meshgrid(s_vals, psi_vals, indexing="ij")
    s_flat, p_flat = SS.ravel(), PP.ravel()
    R = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, s_flat, p_flat, a.nflips, thin=a.nflips, s_max=1e4)
    chaotic = np.where(R.alive & (R.lyap > a.thr))[0]
    regular = np.where(R.alive & (R.lyap < 0.008) & (s_flat >= 1.0))[0]
    print(f"Omega = {a.omega}, kappa = {a.kappa}, eps = {eps:.3e}, S_ref = {S_ref:.1e}, N = {a.nflips} flips, "
          f"finite-time floor ln N / N = {np.log(a.nflips) / a.nflips:.4f}")
    print(f"map: {int(R.alive.sum())} trapped of {s_flat.size}; trapped chaotic (> {a.thr}): {chaotic.size}; "
          f"regular candidates: {regular.size}")
    if chaotic.size < 3 or regular.size < 2:
        raise SystemExit("not enough chaotic or regular candidates for this parameter set")
    order = chaotic[np.argsort(R.lyap[chaotic])]
    picks = [("chaotic", int(order[int(q * (len(order) - 1))])) for q in (0.2, 0.5, 0.8)]
    picks += [("regular", int(nearest(regular, s_flat, p_flat, 1.5, 1.0))),
              ("regular", int(nearest(regular, s_flat, p_flat, 4.0, 4.0)))]
    jobs = [(k, float(s_flat[i]), float(p_flat[i]), eps, a.omega, S_ref, a.nflips) for k, i in picks]
    print("running the full equations for 5 orbits ...", flush=True)
    with ProcessPoolExecutor(max_workers=min(a.workers, len(jobs))) as ex:
        out = list(ex.map(_job, jobs))

    print(f"\n{'map class':>9s} {'s0':>7s} {'psi0':>6s} {'map lyap':>9s} {'full lyap':>10s} {'per time':>9s} "
          f"{'flips done':>11s} {'time':>8s} {'left trapped region?':>21s}")
    for (kind, i), (_, s0, psi0, r) in zip(picks, out):
        left = f"yes, t = {r['t_escape']:.0f}" if r["escaped"] else "no"
        print(f"{kind:>9s} {s0:7.3f} {psi0:6.2f} {R.lyap[i]:9.4f} {r['lyap_flip']:10.4f} {r['lyap_time']:9.5f} "
              f"{r['flips']:11d} {r['t']:8.0f} {left:>21s}")
    ch = [r for (k, _), (_, _, _, r) in zip(picks, out) if k == "chaotic" and not r["escaped"]]
    rg = [r for (k, _), (_, _, _, r) in zip(picks, out) if k == "regular"]
    print(f"\nregular orbits with full exponent < {a.thr}: {sum(r['lyap_flip'] < a.thr for r in rg)} of {len(rg)}")
    print(f"chaotic orbits that stayed trapped: {len(ch)} of 3; of these, full exponent > {a.thr}: "
          f"{sum(r['lyap_flip'] > a.thr for r in ch)}")


if __name__ == "__main__":
    main()
