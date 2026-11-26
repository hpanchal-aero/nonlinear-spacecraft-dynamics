"""
Stage 6: how reproducible are individual chaotic orbits of the full equations?

The same three chaotic starts as recheck_escape_orbits.py (same selection rule) are integrated directly (events at
zeros of dh2/dt, accepted definition of a transition) at several integrator tolerances. For each run the script
reports the first linger midpoint with S <= 0 and the 'decorrelation flip': the first midpoint at which S differs from
the reference run (rtol 1e-10, atol 1e-13) by more than `--thr` times S0. Roughly, N_decorr ~ ln(thr S0 / delta0) / L
for an initial difference delta0 and Lyapunov exponent L per flip.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/tolerance_sensitivity.py
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from analysis import separatrix_function  # noqa: E402
from crossing_ensemble import BODY, H0, start_state  # noqa: E402
from perturbed import PeriodicTorque, make_rhs  # noqa: E402
from poincare import iterate_map  # noqa: E402
from separatrix_map import half_period, kick_amplitude  # noqa: E402

TWO_PI = 2.0 * np.pi
TOLS = [(1e-9, 1e-12), (1e-10, 1e-13), (1e-12, 1e-15), (1e-13, 1e-16)]
REF = 1  # index of the reference tolerance (the one used in recheck_escape_orbits.py, case C)


def _job(job):
    key, s0, psi0, eps, om, S_ref, rtol, atol, tmax = job
    T1 = half_period(BODY, H0, S_ref * s0)
    phase = float(np.mod(psi0 - om * 0.5 * T1, TWO_PI))
    rhs = make_rhs(BODY, PeriodicTorque((1.0, 0.0, 0.0), eps, om, phase))
    h0 = start_state(0.5 * S_ref * s0)
    sol = solve_ivp(rhs, (0.0, tmax), h0, method="DOP853", rtol=rtol, atol=atol, events=lambda t, h: rhs(t, h)[1])
    if not sol.success:
        raise RuntimeError(sol.message)
    keep = sol.t_events[0] > 1e-9
    te = np.concatenate([[0.0], sol.t_events[0][keep]])
    ye = np.vstack([h0, np.asarray(sol.y_events[0]).reshape(-1, 3)[keep]])
    ratio = separatrix_function(BODY, ye.T) / separatrix_function(BODY, h0)
    return key, te, ratio


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omega", type=float, default=0.30)
    p.add_argument("--kappa", type=float, default=0.8)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--nflips", type=int, default=1000)
    p.add_argument("--tmax", type=float, default=40000.0)
    p.add_argument("--thr", type=float, default=0.01)
    p.add_argument("--map-thr", type=float, default=0.01)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    S_ref = 2.0 * a.dT
    eps = a.kappa * S_ref / kick_amplitude(BODY, H0, 1, 1.0, a.omega)
    s_vals = np.logspace(np.log10(0.02), np.log10(20.0), 96)
    psi_vals = np.linspace(0.0, TWO_PI, 96, endpoint=False)
    SS, PP = np.meshgrid(s_vals, psi_vals, indexing="ij")
    s_flat, p_flat = SS.ravel(), PP.ravel()
    R = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, s_flat, p_flat, a.nflips, thin=a.nflips, s_max=1e4)
    chaotic = np.where(R.alive & (R.lyap > a.map_thr))[0]
    order = chaotic[np.argsort(R.lyap[chaotic])]
    picks = [int(order[int(q * (len(order) - 1))]) for q in (0.2, 0.5, 0.8)]
    print(f"Omega = {a.omega}, kappa = {a.kappa}, eps = {eps:.3e}; the same three chaotic starts; tolerances (rtol, atol): {TOLS}")
    print(f"reference tolerance: {TOLS[REF]}; decorrelation threshold {a.thr} S0")

    jobs = [((oi, ti), float(s_flat[i]), float(p_flat[i]), eps, a.omega, S_ref, rt, at, a.tmax)
            for oi, i in enumerate(picks) for ti, (rt, at) in enumerate(TOLS)]
    print(f"running {len(jobs)} direct integrations on {a.workers} workers ...", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = {k: (te, ra) for k, te, ra in ex.map(_job, jobs, chunksize=1)}

    for oi, i in enumerate(picks):
        print(f"\n--- orbit {oi + 1}: map exponent {R.lyap[i]:.4f}, s0 = {s_flat[i]:.3f}, psi0 = {p_flat[i]:.2f} ---")
        print(f"{'rtol':>7s} {'atol':>7s} {'midpoints':>10s} {'first S<=0':>11s} {'at t':>8s} "
              f"{'lowest S/S0':>12s} {'decorrelation flip':>19s}")
        te_ref, ra_ref = res[(oi, REF)]
        for ti, (rt, at) in enumerate(TOLS):
            te, ra = res[(oi, ti)]
            bad = np.where(ra <= 0.0)[0]
            first = f"{bad[0]}" if bad.size else "none"
            tfirst = f"{te[bad[0]]:.0f}" if bad.size else "-"
            if ti == REF:
                dec = "(reference)"
            else:
                m = min(len(ra), len(ra_ref))
                d = np.abs(ra[:m] - ra_ref[:m]) > a.thr
                dec = f"{int(np.argmax(d))}" if d.any() else f"> {m - 1} (not reached)"
            print(f"{rt:7.0e} {at:7.0e} {len(te):10d} {first:>11s} {tfirst:>8s} {ra.min():12.3f} {dec:>19s}")


if __name__ == "__main__":
    main()
