"""
Stage 6: sensitivity of the crossing basin of the FULL equations to the integrator tolerance, and comparison
with the separatrix map. Same grid and conventions as basin_map_vs_simulation.py. For each tolerance the grid of
starts (s0, psi0) is integrated directly (events at zeros of dh2/dt, accepted definition of a transition).

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/basin_tolerance_check.py --omega 0.18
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
from basin_map_vs_simulation import _map_job, boundary, dilate  # noqa: E402
from crossing_ensemble import BODY, H0, start_state  # noqa: E402
from perturbed import PeriodicTorque, make_rhs  # noqa: E402
from separatrix_map import half_period, kick_amplitude  # noqa: E402

TWO_PI = 2.0 * np.pi
TOLS = [(1e-10, 1e-13), (1e-12, 1e-15), (1e-13, 1e-16)]


def _sim_tol(job):
    eps, om, ph, dT, tobs, rtol, atol = job
    rhs = make_rhs(BODY, PeriodicTorque((1.0, 0.0, 0.0), eps, om, ph))
    h0 = start_state(dT)
    try:
        sol = solve_ivp(rhs, (0.0, tobs), h0, method="DOP853", rtol=rtol, atol=atol,
                        events=lambda t, h: rhs(t, h)[1])
        if not sol.success:
            raise RuntimeError(sol.message)
    except Exception:  # noqa: BLE001
        return -1
    keep = sol.t_events[0] > 1e-9
    ye = np.vstack([h0, np.asarray(sol.y_events[0]).reshape(-1, 3)[keep]])
    ratio = separatrix_function(BODY, ye.T) / separatrix_function(BODY, h0)
    return int(np.any(ratio <= 0.0))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omega", type=float, default=0.18)
    p.add_argument("--kappa", type=float, default=0.4)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--grid", type=int, default=48)
    p.add_argument("--s-lo", type=float, default=0.05)
    p.add_argument("--s-hi", type=float, default=3.0)
    p.add_argument("--tobs", type=float, default=1300.0)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    S_ref = 2.0 * a.dT
    eps = a.kappa * S_ref / kick_amplitude(BODY, H0, 1, 1.0, a.omega)
    g = a.grid
    s_vals = np.linspace(a.s_lo, a.s_hi, g)
    psi_vals = np.linspace(0.0, TWO_PI, g, endpoint=False)
    base = []
    for s0 in s_vals:
        T1 = half_period(BODY, H0, S_ref * s0)
        for psi0 in psi_vals:
            base.append((eps, a.omega, float(np.mod(psi0 - a.omega * 0.5 * T1, TWO_PI)), 0.5 * S_ref * s0, a.tobs))
    print(f"Omega = {a.omega}, kappa = {a.kappa}, eps = {eps:.3e}, S_ref = {S_ref:.1e}, window = {a.tobs:g}, "
          f"{g}x{g} = {len(base)} starts; tolerances (rtol, atol): {TOLS}", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        M = np.array(list(ex.map(_map_job, base, chunksize=32))).reshape(g, g)
        sims = []
        for rt, at in TOLS:
            sims.append(np.array(list(ex.map(_sim_tol, [j + (rt, at) for j in base], chunksize=4))).reshape(g, g))
            print(f"  done rtol = {rt:g}", flush=True)
    fails = [int(np.sum(s < 0)) for s in sims]
    sims = [np.where(s >= 0, s, 0) for s in sims]
    print(f"integration failures per tolerance: {fails}")

    print(f"\n{'rtol':>7s} {'crossing pts':>13s} {'agree w/ map':>13s} {'recall':>7s} {'precision':>10s} "
          f"{'map only':>9s} {'sim only':>9s} {'disagree':>9s}")
    for (rt, at), s in zip(TOLS, sims):
        tp = int(np.sum((M == 1) & (s == 1))); fp = int(np.sum((M == 1) & (s == 0)))
        fn = int(np.sum((M == 0) & (s == 1))); tn = int(np.sum((M == 0) & (s == 0)))
        print(f"{rt:7.0e} {int(s.sum()):13d} {(tp + tn) / s.size:13.4f} {tp / max(tp + fn, 1):7.3f} "
              f"{tp / max(tp + fp, 1):10.3f} {fp:9d} {fn:9d} {fp + fn:9d}")

    print(f"\nchanges of the full-equation outcome between tolerances (of {g * g} points):")
    union = np.zeros((g, g), dtype=bool)
    for i, j in ((0, 1), (1, 2), (0, 2)):
        ch = sims[i] != sims[j]
        union |= ch
        near = dilate(boundary(sims[i])) | dilate(boundary(sims[j]))
        print(f"  rtol {TOLS[i][0]:g} vs {TOLS[j][0]:g}: {int(ch.sum())} changed; within one cell of a basin boundary: "
              f"{int(np.sum(ch & near))}; (all grid points within one cell of a boundary: {near.mean():.2f})")
    print(f"  points whose outcome differs between at least two tolerances: {int(union.sum())}")
    dis_all = [(M != s) for s in sims]
    both = dis_all[0] & dis_all[1] & dis_all[2]
    print(f"map-simulation disagreements: {[int(d.sum()) for d in dis_all]} (per tolerance); "
          f"points that disagree at all three tolerances: {int(both.sum())}; "
          f"of the disagreements at rtol 1e-10, those that are also tolerance-sensitive: {int(np.sum(dis_all[0] & union))}")


if __name__ == "__main__":
    main()
