"""
Checks of the vectorised Poincare map and its tangent map (src/poincare.py).

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_poincare.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from model import RigidBody  # noqa: E402
from poincare import half_period_vec, iterate_map, jacobian_step, step_map  # noqa: E402
from separatrix_map import half_period, kick_amplitude, run_map  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0



def test_iteration_reproduces_run_map():
    dT = 1e-4
    S0 = 2 * dT
    worst, compared = 0.0, 0
    for om, kap in ((0.18, 0.4), (0.30, 0.4), (0.197, 0.1)):
        eps = kap * S0 / kick_amplitude(BODY, H0, 1, 1.0, om)
        for ph in (0.0, 1.0, 2.5, 4.0):
            Ss, tcs, _, _, _ = run_map(BODY, H0, 1, eps, om, ph, dT, tobs=np.inf, n_flips=25)
            R = iterate_map(BODY, H0, S0, kap, om, [1.0], [om * tcs[0] + ph], nflips=25, thin=1)
            for k in range(1, len(Ss)):
                v = R.hist_s[k - 1, 0] if k - 1 < R.hist_s.shape[0] else np.nan
                if np.isfinite(v):
                    worst = max(worst, abs(v * S0 - Ss[k]) / S0)
                    compared += 1
    print(f"\n{compared} flips compared; largest |S_vectorised - S_run_map| / S0 = {worst:.2e}")
    assert compared > 200 and worst < 1e-9


def test_jacobian_has_unit_determinant_and_matches_numerical_derivative():
    om, kap, S0, h = 0.18, 0.4, 2e-4, 1e-6
    worst_det, worst_num = 0.0, 0.0
    for s in (0.3, 1.0, 2.0):
        for psi in (0.5, 2.0, 4.0):
            sa, pa = np.array([s]), np.array([psi])
            J11, J12, J21, J22 = (float(x[0]) for x in jacobian_step(BODY, H0, S0, kap, om, sa, pa))
            worst_det = max(worst_det, abs(J11 * J22 - J12 * J21 - 1.0))
            sp_, pp_ = step_map(BODY, H0, S0, kap, om, sa + h, pa)
            sm_, pm_ = step_map(BODY, H0, S0, kap, om, sa - h, pa)
            tp_, qp_ = step_map(BODY, H0, S0, kap, om, sa, pa + h)
            tm_, qm_ = step_map(BODY, H0, S0, kap, om, sa, pa - h)
            num = [(sp_ - sm_) / (2 * h), (tp_ - tm_) / (2 * h), (pp_ - pm_) / (2 * h), (qp_ - qm_) / (2 * h)]
            ana = [J11, J12, J21, J22]
            for n_, a_ in zip(num, ana):
                worst_num = max(worst_num, abs(float(n_[0]) - a_) / (1.0 + abs(a_)))
    print(f"\nlargest |det J - 1| = {worst_det:.2e}; largest scaled error vs numerical Jacobian = {worst_num:.2e}")
    assert worst_det < 1e-12 and worst_num < 1e-5


def test_tangent_map_matches_separation_of_nearby_orbits():
    om, kap, S0, d0 = 0.18, 0.05, 2e-4, 1e-9
    s, psi = np.array([1.0]), np.array([1.3])
    sB, pB = s + d0, psi.copy()
    v = np.array([1.0, 0.0])
    for _ in range(12):
        J11, J12, J21, J22 = (float(x[0]) for x in jacobian_step(BODY, H0, S0, kap, om, s, psi))
        v = np.array([J11 * v[0] + J12 * v[1], J21 * v[0] + J22 * v[1]])
        s, psi = step_map(BODY, H0, S0, kap, om, s, psi)
        sB, pB = step_map(BODY, H0, S0, kap, om, sB, pB)
        assert s[0] > 0 and sB[0] > 0
    sep = float(np.hypot(sB - s, pB - psi)[0]) / d0
    rel = abs(sep / np.hypot(*v) - 1.0)
    print(f"\nseparation growth {sep:.6f}, tangent growth {np.hypot(*v):.6f}, relative difference {rel:.2e}")
    assert rel < 1e-4


def test_no_kick_gives_small_lyapunov_exponent_and_big_kick_escapes():
    SS, PP = np.meshgrid(np.linspace(0.2, 3.0, 8), np.linspace(0.0, 2 * np.pi, 8, endpoint=False))
    R = iterate_map(BODY, H0, 2e-4, 0.0, 0.18, SS.ravel(), PP.ravel(), nflips=2000, thin=100)
    print(f"\nkappa = 0, N = 2000: Lyapunov estimates between {np.nanmin(R.lyap):.4f} and {np.nanmax(R.lyap):.4f} "
          f"(finite-N floor ln N / N = {np.log(2000) / 2000:.4f}); all alive: {bool(R.alive.all())}")
    assert R.alive.all() and np.nanmax(R.lyap) < 0.01
    E = iterate_map(BODY, H0, 2e-4, 5.0, 0.18, [1.0], [np.pi], nflips=10, thin=1)
    assert bool(E.escaped[0]) and int(E.esc_flip[0]) == 1
