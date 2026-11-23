"""
Stage 4: region classification (four rotational states) and Monte Carlo area check (V5).

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_regions.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from analysis import classify_region  # noqa: E402
from analytic import start_state_h2_zero  # noqa: E402
from integrator import integrate  # noqa: E402
from model import RigidBody  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
T_SEP = BODY.separatrix_energy(H0)
S_SLOPE = BODY.separatrix_slope()


def test_v5_monte_carlo_region_fractions():
    rng = np.random.default_rng(20261123)  # fixed seed: reproducible
    n = 2_000_000
    h = rng.standard_normal((3, n))
    h = H0 * h / np.linalg.norm(h, axis=0)
    labels = classify_region(BODY, h)
    f1 = 4 * np.arctan(S_SLOPE) / (4 * np.pi)       # each +/-e1 lune
    f3 = 4 * np.arctan(1 / S_SLOPE) / (4 * np.pi)   # each +/-e3 lune
    expected = {+1: f1, -1: f1, +3: f3, -3: f3}
    print(f"\nN = {n}, seed 20261123, points on the separatrix: {int(np.sum(labels == 0))}")
    print(f"{'region':>7s} {'expected':>10s} {'observed':>10s} {'sigma':>9s} {'deviation/sigma':>16s}")
    for lab, p in expected.items():
        obs = np.mean(labels == lab)
        sigma = np.sqrt(p * (1 - p) / n)
        z = (obs - p) / sigma
        print(f"{lab:+7d} {p:10.5f} {obs:10.5f} {sigma:9.2e} {z:16.2f}")
        assert abs(z) < 5.0, f"region {lab}: {z:.2f} sigma from expectation"
    assert abs(2 * f1 + 2 * f3 - 1.0) < 1e-12


def test_label_constant_along_unperturbed_orbits():
    print(f"\n{'dT':>9s} {'start signs (h1,h3)':>20s} {'label':>6s} {'samples':>8s}")
    for dT in (0.2, 1e-2, 1e-4, -0.06, -1e-2, -1e-4):
        for s1 in (+1, -1):
            for s3 in (+1, -1):
                h0 = start_state_h2_zero(BODY, T_SEP + dT, H0) * np.array([s1, 1.0, s3])
                _, h = integrate(BODY, h0, 300.0, rtol=1e-12, atol=1e-14, n_samples=6001)
                labels = classify_region(BODY, h)
                uniq = np.unique(labels)
                print(f"{dT:9.1e} {('%+d,%+d' % (s1, s3)):>20s} {uniq[0]:+6d} {len(labels):8d}")
                assert len(uniq) == 1 and uniq[0] != 0, f"label changed: {uniq}"
                assert uniq[0] == (s1 if dT > 0 else 3 * s3)
