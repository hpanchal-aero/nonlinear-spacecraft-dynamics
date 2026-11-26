"""
Stage 6: crossing basin of the separatrix map versus FULL simulations on a grid of starting conditions
(s0, psi0): s0 = S/S_ref at the first linger midpoint, psi0 = torque phase at the first flip centre
(torque phase at t = 0 is psi0 - Omega T_half(S_ref s0) / 2). A run 'crosses' if S has the opposite sign at some
linger midpoint within the observation window. Also reports, for the map, how quickly escapes happen.

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/basin_map_vs_simulation.py --omega 0.18 --kappa 0.4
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
from matplotlib.colors import ListedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from crossing_ensemble import BODY, H0, run_one  # noqa: E402
from poincare import iterate_map  # noqa: E402
from separatrix_map import half_period, kick_amplitude, run_map  # noqa: E402

TWO_PI = 2.0 * np.pi


def _map_job(job):
    eps, om, ph, dT, tobs = job
    return int(run_map(BODY, H0, 1, eps, om, ph, dT, tobs)[3])


def _sim_job(job):
    eps, om, ph, dT, tobs = job
    r = run_one((1, eps, om, ph, dT, tobs))
    return -1 if r[6] == 0 else int(r[3])


def boundary(M):
    """Grid points having a 4-neighbour (psi periodic) with a different outcome."""
    b = (M != np.roll(M, 1, axis=1)) | (M != np.roll(M, -1, axis=1))
    b[1:, :] |= M[1:, :] != M[:-1, :]
    b[:-1, :] |= M[:-1, :] != M[1:, :]
    return b


def dilate(b):
    d = b | np.roll(b, 1, axis=1) | np.roll(b, -1, axis=1)
    d[1:, :] |= b[:-1, :]
    d[:-1, :] |= b[1:, :]
    return d


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--omega", type=float, default=0.18)
    p.add_argument("--kappa", type=float, default=0.4)
    p.add_argument("--dT", type=float, default=1e-4, help="sets S_ref = 2 dT")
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
    jobs = []
    for s0 in s_vals:
        T1 = half_period(BODY, H0, S_ref * s0)
        for psi0 in psi_vals:
            jobs.append((eps, a.omega, float(np.mod(psi0 - a.omega * 0.5 * T1, TWO_PI)), 0.5 * S_ref * s0, a.tobs))
    print(f"Omega = {a.omega}, kappa = {a.kappa}, eps = {eps:.3e}, S_ref = {S_ref:.1e}, window = {a.tobs:g}, "
          f"{g}x{g} = {len(jobs)} starting points", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        M = np.array(list(ex.map(_map_job, jobs, chunksize=32))).reshape(g, g)
        Sm = np.array(list(ex.map(_sim_job, jobs, chunksize=4))).reshape(g, g)
    fails = int(np.sum(Sm < 0))
    ok = Sm >= 0
    print(f"integration failures: {fails}")
    sim = np.where(ok, Sm, 0)

    tp = int(np.sum(ok & (M == 1) & (sim == 1))); fp = int(np.sum(ok & (M == 1) & (sim == 0)))
    fn = int(np.sum(ok & (M == 0) & (sim == 1))); tn = int(np.sum(ok & (M == 0) & (sim == 0)))
    n_ok = int(ok.sum())
    print(f"\nsimulation crosses at {np.sum(ok & (sim == 1))}/{n_ok} points ({np.sum(ok & (sim == 1)) / n_ok:.3f}); "
          f"map crosses at {int(M.sum())}/{M.size} ({M.mean():.3f}); trivial 'never crosses' agreement "
          f"{1 - np.sum(ok & (sim == 1)) / n_ok:.3f}")
    print(f"agreement {(tp + tn) / n_ok:.3f}; recall {tp / max(tp + fn, 1):.3f} ({tp}/{tp + fn}); "
          f"precision {tp / max(tp + fp, 1):.3f}; map only {fp}, simulation only {fn}")
    dis = ok & (M != sim)
    near = dilate(boundary(M)) | dilate(boundary(np.where(ok, sim, M)))
    print(f"disagreeing points within one cell of a basin boundary (map or simulation): "
          f"{int(np.sum(dis & near))}/{int(dis.sum())}"
          + (f" = {np.sum(dis & near) / dis.sum():.2f}" if dis.sum() else ""))
    print(f"fraction of ALL grid points within one cell of a boundary: {near.mean():.2f} (chance level for comparison)")
    print(f"{'s0 band':>12s} {'map':>6s} {'sim':>6s} {'disagree':>9s}")
    for lo, hi in ((0.0, 0.3), (0.3, 0.6), (0.6, 1.0), (1.0, 2.0), (2.0, 3.01)):
        rows = (s_vals >= lo) & (s_vals < hi)
        if rows.any():
            print(f"{lo:5.1f}-{hi:5.1f}   {M[rows].mean():6.3f} {sim[rows].mean():6.3f} {dis[rows].mean():9.3f}")

    SS, PP = np.meshgrid(s_vals, psi_vals, indexing="ij")
    R = iterate_map(BODY, H0, S_ref, a.kappa, a.omega, SS.ravel(), PP.ravel(), 3000, thin=3000)
    esc = R.escaped & ~R.upward
    if esc.any():
        f = R.esc_flip[esc]
        print(f"\nmap, up to 3000 flips: {int(esc.sum())} escapes; within 20 flips {np.mean(f <= 20):.3f}, "
              f"40 flips {np.mean(f <= 40):.3f}, 100 flips {np.mean(f <= 100):.3f}, 1000 flips {np.mean(f <= 1000):.3f}")

    cmap = ListedColormap(["tab:blue", "gold"])
    fig, axs = plt.subplots(1, 3, figsize=(17, 5.2))
    ext = [0, TWO_PI, a.s_lo, a.s_hi]
    for ax, arr, title in ((axs[0], M, "separatrix map"), (axs[1], np.where(ok, sim, M), "full equations of motion")):
        ax.imshow(arr, origin="lower", aspect="auto", cmap=cmap, vmin=0, vmax=1, extent=ext, interpolation="nearest")
        ax.set_title(f"{title}: gold = crosses the separatrix", fontsize=9)
    D = np.zeros((g, g), dtype=int)
    D[dis & (M == 1)] = 1
    D[dis & (M == 0)] = 2
    axs[2].imshow(D, origin="lower", aspect="auto", cmap=ListedColormap(["white", "tab:red", "tab:blue"]),
                  vmin=0, vmax=2, extent=ext, interpolation="nearest")
    axs[2].set_title("disagreement: red = map only crosses, blue = simulation only crosses", fontsize=9)
    for ax in axs:
        ax.set_xlabel("torque phase at the first flip centre, psi0"); ax.set_ylabel("starting s0 = S / S_ref")
    fig.suptitle(f"axis 1, Omega = {a.omega}, kick = {a.kappa} S_ref, S_ref = {S_ref:.0e}", fontsize=11)
    fig.tight_layout()
    out = ROOT / "results" / "figures" / f"basin_map_vs_simulation_om{a.omega:g}_kappa{a.kappa:g}_dT{a.dT:g}.png"
    fig.savefig(out, dpi=130)
    print(f"\nsaved {out}")


if __name__ == "__main__":
    main()
