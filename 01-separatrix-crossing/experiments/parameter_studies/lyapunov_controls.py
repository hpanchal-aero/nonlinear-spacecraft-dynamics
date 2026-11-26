"""
Stage 6: controls for the Lyapunov comparison between the separatrix map and the FULL equations.

For the same five starting points as full_lyapunov_check.py (three chaotic and two regular according to the map),
the full-equation Lyapunov exponent (Benettin) is computed for several run lengths N, with the torque and with the
torque switched off (eps = 0: integrable system, so any exponent is pure shear). The map's exponents (with
and without the kick) are printed alongside. For pure shear the exponent behaves as ln(a N) / N, so a value fitted
at N = 1000 predicts the value at N = 3000; chaos keeps the exponent roughly constant.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/lyapunov_controls.py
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
from full_lyapunov_check import nearest  # noqa: E402
from perturbed import PeriodicTorque  # noqa: E402
from poincare import iterate_map  # noqa: E402
from separatrix_map import half_period, kick_amplitude  # noqa: E402
from variational import lyapunov_benettin  # noqa: E402

TWO_PI = 2.0 * np.pi


def _job(job):
    key, s0, psi0, eps, om, S_ref, n = job
    T1 = half_period(BODY, H0, S_ref * s0)
    phase = float(np.mod(psi0 - om * 0.5 * T1, TWO_PI))
    torque = PeriodicTorque((1.0, 0.0, 0.0), eps, om, phase)
    return key, lyapunov_benettin(BODY, torque, start_state(0.5 * S_ref * s0), n)


def shear_prediction(f1, n1, n2):
    """Exponent at n2 if ln|delta| = ln(a n) (linear growth), with a fitted from f1 at n1."""
    a = np.exp(f1 * n1) / n1
    return np.log(a * n2) / n2


def fmt_map(R, kind=""):
    return f"{R.lyap[0]:8.4f}" if R.alive[0] else f"esc@{int(R.esc_flip[0]):<4d}".rjust(8)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omega", type=float, default=0.30)
    p.add_argument("--kappa", type=float, default=0.8)
    p.add_argument("--dT", type=float, default=1e-4)
    p.add_argument("--select-flips", type=int, default=1000, help="run length used to select the five starts")
    p.add_argument("--ns", type=int, nargs="+", default=[300, 1000, 3000])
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
    R = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, s_flat, p_flat, a.select_flips, thin=a.select_flips, s_max=1e4)
    chaotic = np.where(R.alive & (R.lyap > a.thr))[0]
    regular = np.where(R.alive & (R.lyap < 0.008) & (s_flat >= 1.0))[0]
    order = chaotic[np.argsort(R.lyap[chaotic])]
    picks = [("chaotic", int(order[int(q * (len(order) - 1))])) for q in (0.2, 0.5, 0.8)]
    picks += [("regular", int(nearest(regular, s_flat, p_flat, 1.5, 1.0))),
              ("regular", int(nearest(regular, s_flat, p_flat, 4.0, 4.0)))]
    print(f"Omega = {a.omega}, kappa = {a.kappa}, eps = {eps:.3e}; N values {a.ns}; same selection rule as "
          f"full_lyapunov_check.py ({a.select_flips} flips)")

    jobs = []
    for oi, (kind, i) in enumerate(picks):
        for n in a.ns:
            jobs.append(((oi, "torque", n), float(s_flat[i]), float(p_flat[i]), eps, a.omega, S_ref, n))
            jobs.append(((oi, "none", n), float(s_flat[i]), float(p_flat[i]), 0.0, a.omega, S_ref, n))
    print(f"running {len(jobs)} full-equation computations on {a.workers} workers ...", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = dict(ex.map(_job, jobs, chunksize=1))

    for oi, (kind, i) in enumerate(picks):
        s0, psi0 = s_flat[i], p_flat[i]
        print(f"\n--- orbit {oi + 1}: map class {kind}, s0 = {s0:.3f}, psi0 = {psi0:.2f} ---")
        print(f"{'N':>5s} {'lnN/N':>7s} | {'map':>8s} {'map k=0':>8s} | {'full':>8s} {'flips':>6s} {'esc':>4s} | "
              f"{'no torque':>9s} {'flips':>6s}")
        for n in a.ns:
            m = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, [s0], [psi0], n, thin=n, s_max=1e4)
            m0 = iterate_map(BODY, H0, S_ref, 0.0, a.omega, [s0], [psi0], n, thin=n, s_max=1e4)
            r, r0 = res[(oi, "torque", n)], res[(oi, "none", n)]
            print(f"{n:5d} {np.log(n) / n:7.4f} | {fmt_map(m)} {fmt_map(m0)} | {r['lyap_flip']:8.4f} {r['flips']:6d} "
                  f"{'yes' if r['escaped'] else 'no':>4s} | {r0['lyap_flip']:9.4f} {r0['flips']:6d}")
        n1, n2 = 1000, max(a.ns)
        if n1 in a.ns and n2 > n1:
            for tag, key in (("with torque", "torque"), ("no torque  ", "none")):
                r1, r2 = res[(oi, key, n1)], res[(oi, key, n2)]
                if r1["flips"] >= 0.95 * n1 and r2["flips"] >= 0.95 * n2:
                    pred = shear_prediction(r1["lyap_flip"], r1["flips"], r2["flips"])
                    print(f"   {tag}: N = {n1} gives {r1['lyap_flip']:.4f}; pure-shear prediction for N = {n2}: "
                          f"{pred:.4f}; observed {r2['lyap_flip']:.4f}; observed / predicted = {r2['lyap_flip'] / pred:.2f}")
                else:
                    print(f"   {tag}: orbit did not complete both runs (flips {r1['flips']} and {r2['flips']}); "
                          f"no shear comparison")


if __name__ == "__main__":
    main()
