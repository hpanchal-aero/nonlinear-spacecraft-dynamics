"""
The variational equations of the perturbed rigid body must reproduce the separation of two nearby orbits.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_full_variational.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from model import RigidBody  # noqa: E402
from perturbed import PeriodicTorque, make_rhs  # noqa: E402
from variational import make_variational_rhs  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)


def test_variational_equations_match_separation_of_nearby_orbits():
    torque = PeriodicTorque((1.0, 0.0, 0.0), 2e-2, 0.3, 0.7)
    h0 = np.array([0.5, 0.5, np.sqrt(0.5)])
    v = np.array([1.0, -2.0, 0.5])
    v /= np.linalg.norm(v)
    d0, T = 1e-7, 30.0
    opts = dict(method="DOP853", rtol=1e-13, atol=1e-16)
    A = solve_ivp(make_variational_rhs(BODY, torque), (0.0, T), np.concatenate([h0, v]), **opts)
    B = solve_ivp(make_rhs(BODY, torque), (0.0, T), h0 + d0 * v, **opts)
    tangent = A.y[3:, -1]
    separation = (B.y[:, -1] - A.y[:3, -1]) / d0
    rel = np.linalg.norm(separation - tangent) / np.linalg.norm(tangent)
    print(f"\ntangent growth {np.linalg.norm(tangent):.6f}, separation growth {np.linalg.norm(separation):.6f}, "
          f"relative difference {rel:.2e}")
    assert np.linalg.norm(tangent) > 1.05, "test would be vacuous: nothing grew"
    assert rel < 1e-4
