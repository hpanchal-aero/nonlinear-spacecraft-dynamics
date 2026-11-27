"""Bodies used in the Project 01 studies, and a start state for any body."""
import numpy as np

from model import RigidBody

BODY1 = RigidBody(1.0, 2.0, 3.0)  # baseline body of Stages 2-7
BODY2 = RigidBody(1.0, 1.5, 4.0)  # second body (Stage 7 robustness check)


def start_state(body, H, dT):
    """Linger midpoint with S = 2 dT: h3 = 0 (dT > 0) or h1 = 0 (dT < 0)."""
    c3a = 1.0 / body.I1 - 1.0 / body.I2
    c1a = 1.0 / body.I2 - 1.0 / body.I3
    if dT > 0:
        h1 = np.sqrt(2.0 * dT / c3a)
        return np.array([h1, np.sqrt(H**2 - h1**2), 0.0])
    h3 = np.sqrt(-2.0 * dT / c1a)
    return np.array([0.0, np.sqrt(H**2 - h3**2), h3])
