"""
Stage 6: re-check of the chaotic orbits that 'left the trapped region' in full_lyapunov_check.py.

That run declared escape when S <= 0 at the end of ANY 10-time-unit chunk, which can catch a transient dip of S in
the middle of a flip. The same three chaotic starts (same selection rule) are examined three ways:
  A. Benettin run with the original criterion (S <= 0 at any chunk end)
  B. Benettin run with the linger criterion (S <= 0 only while |h2| >= 0.9)
  C. direct integration (no variational equations) with the accepted definition of a transition:
     the sign of S at linger midpoints (zeros of dh2/dt), compared with the start.
Column A must reproduce the earlier numbers exactly (orbit 1: 1000 flips, t = 31400; orbit 2: 40, 1350; orbit 3: 164, 5460).

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/recheck_escape_orbits.py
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
from variational import lyapunov_benettin  # noqa: E402

TWO_PI = 2.0 * np.pi


def _job(job):
    key, kind, s0, psi0, eps, om, S_ref, N, tmax = job
    T1 = half_period(BODY, H0, S_ref * s0)
    phase = float(np.mod(psi0 - om * 0.5 * T1, TWO_PI))
    torque = PeriodicTorque((1.0, 0.0, 0.0), eps, om, phase)
    h0 = start_state(0.5 * S_ref * s0)
    if kind in ("A", "B"):
        return key, kind, lyapunov_benettin(BODY, torque, h0, N, linger_only=(kind == "B"))
    rhs = make_rhs(BODY, torque)
    sol = solve_ivp(rhs, (0.0, tmax), h0, method="DOP853", rtol=1e-10, atol=1e-13,
                    events=lambda t, h: rhs(t, h)[1])
    if not sol.success:
        raise RuntimeError(sol.message)
    keep = sol.t_events[0] > 1e-9
    te = np.concatenate([[0.0], sol.t_events[0][keep]])
    ye = np.vstack([h0, np.asarray(sol.y_events[0]).reshape(-1, 3)[keep]])
    ratio = separatrix_function(BODY, ye.T) / separatrix_function(BODY, h0)
    bad = np.where(ratio <= 0.0)[0]
    return key, kind, dict(n_mid=len(te), t_last=float(te[-1]), first=(int(bad[0]) if bad.size else None),
                           t_first=(float(te[bad[0]]) if bad.size else np.nan), min_ratio=float(ratio.min()))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omega", type=float, default=0.30)
    p.add_argument("--kappa", type=float, default=0.8)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--nflips", type=int, default=1000)
    p.add_argument("--tmax", type=float, default=40000.0)
    p.add_argument("--thr", type=float, default=0.01)
    p.add_argument("--workers", type=int, default=min(14, os.cpu_count() or 1))
    a = p.parse_args()

    S_ref = 2.0 * a.dT
    eps = a.kappa * S_ref / kick_amplitude(BODY, H0, 1, 1.0, a.omega)
    s_vals = np.logspace(np.log10(0.02), np.log10(20.0), 96)
    psi_vals = np.linspace(0.0, TWO_PI, 96, endpoint=False)
    SS, PP = np.meshgrid(s_vals, psi_vals, indexing="ij")
    s_flat, p_flat = SS.ravel(), PP.ravel()
    R = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, s_flat, p_flat, a.nflips, thin=a.nflips, s_max=1e4)
    chaotic = np.where(R.alive & (R.lyap > a.thr))[0]
    order = chaotic[np.argsort(R.lyap[chaotic])]
    picks = [int(order[int(q * (len(order) - 1))]) for q in (0.2, 0.5, 0.8)]
    print(f"Omega = {a.omega}, kappa = {a.kappa}, eps = {eps:.3e}; the same three chaotic starts as before (map exponent > {a.thr})")

    jobs = []
    for oi, i in enumerate(picks):
        for kind in ("A", "B", "C"):
            jobs.append(((oi, kind), kind, float(s_flat[i]), float(p_flat[i]), eps, a.omega, S_ref, a.nflips, a.tmax))
    print(f"running {len(jobs)} computations on {a.workers} workers ...", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = {(k[0], k[1]): r for k, _, r in ex.map(_job, jobs, chunksize=1)}

    for oi, i in enumerate(picks):
        A, B, C = res[(oi, "A")], res[(oi, "B")], res[(oi, "C")]
        print(f"\n--- orbit {oi + 1}: map exponent {R.lyap[i]:.4f}, s0 = {s_flat[i]:.3f}, psi0 = {p_flat[i]:.2f} ---")
        print(f"  A original criterion (S <= 0 at any chunk end): flips {A['flips']}, "
              f"escaped: {'yes, t = %.0f' % A['t_escape'] if A['escaped'] else 'no'}, t reached {A['t']:.0f}")
        print(f"  B linger criterion (|h2| >= 0.9):               flips {B['flips']}, "
              f"escaped: {'yes, t = %.0f' % B['t_escape'] if B['escaped'] else 'no'}, t reached {B['t']:.0f}, "
              f"exponent {B['lyap_flip']:.4f}")
        first = (f"first midpoint with S <= 0: number {C['first']} at t = {C['t_first']:.0f}" if C["first"] is not None
                 else "no midpoint with S <= 0")
        print(f"  C direct, accepted definition: {C['n_mid']} linger midpoints up to t = {C['t_last']:.0f}; {first}; "
              f"lowest S/S0 at a midpoint: {C['min_ratio']:.3f}")


if __name__ == "__main__":
    main()
