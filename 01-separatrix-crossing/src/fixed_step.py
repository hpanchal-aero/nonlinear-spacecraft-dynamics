"""Fixed-step classical Runge-Kutta (RK4), used for convergence-order verification."""
import numpy as np


def rk4(body, h0, t_end, dt):
    """
    Integrate dh/dt = body.rhs(t, h) with the classical 4th-order Runge-Kutta
    method using a constant step dt. t_end must be an integer multiple of dt.

    Returns (t, h) with t of shape (n+1,) and h of shape (3, n+1).
    """
    n = int(round(t_end / dt))
    if abs(n * dt - t_end) > 1e-9:
        raise ValueError("t_end must be an integer multiple of dt")
    h = np.empty((3, n + 1))
    h[:, 0] = h0
    f = body.rhs
    for i in range(n):
        t = i * dt
        y = h[:, i]
        k1 = f(t, y)
        k2 = f(t + 0.5 * dt, y + 0.5 * dt * k1)
        k3 = f(t + 0.5 * dt, y + 0.5 * dt * k2)
        k4 = f(t + dt, y + dt * k3)
        h[:, i + 1] = y + dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
    return np.linspace(0.0, t_end, n + 1), h
