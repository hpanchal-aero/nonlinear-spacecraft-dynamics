"""
Region classification for the torque-free asymmetric body.

Labels: +1 / -1: orbit around +e1 / -e1 (energy above the separatrix, sign of h1),
        +3 / -3: orbit around +e3 / -e3 (energy below the separatrix, sign of h3),
         0     : on the separatrix (|S| <= rel_tol * |h|^2), where the label is undefined.
Derivation: S(h) = 2 (T - T_sep) = c3a h1^2 - c1a h3^2 with c3a = 1/I1 - 1/I2, c1a = 1/I2 - 1/I3
(the h2 terms cancel exactly, using T_sep = |h|^2 / (2 I2)).
"""
import numpy as np


def separatrix_function(body, h):
    """S(h) = 2 (T - T_sep). Positive: around axis 1; negative: around axis 3. Shape-preserving."""
    h = np.asarray(h, dtype=float)
    c3a = 1.0 / body.I1 - 1.0 / body.I2
    c1a = 1.0 / body.I2 - 1.0 / body.I3
    return c3a * h[0] ** 2 - c1a * h[2] ** 2


def classify_region(body, h, rel_tol=1e-12):
    """Integer region label(s) for h of shape (3,) or (3, N)."""
    h = np.asarray(h, dtype=float)
    S = separatrix_function(body, h)
    scale = np.sum(h**2, axis=0)
    label = np.where(S > 0, np.sign(h[0]) * 1, np.sign(h[2]) * 3).astype(int)
    return np.where(np.abs(S) <= rel_tol * scale, 0, label)
