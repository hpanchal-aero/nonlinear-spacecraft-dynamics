"""Numerical integration: a thin wrapper around scipy.integrate.solve_ivp."""
import numpy as np
from scipy.integrate import solve_ivp


def integrate(body, h0, t_end, rtol=1e-10, atol=1e-12, method="DOP853", n_samples=2001):
    """
    Integrate dh/dt = body.rhs(t, h) from t = 0 to t_end.

    Returns (t, h) with t of shape (n_samples,) and h of shape (3, n_samples).
    rtol and atol are the relative and absolute error tolerances of the adaptive
    step-size control. Raises RuntimeError if the solver reports failure.
    """
    h0 = np.asarray(h0, dtype=float)
    t_eval = np.linspace(0.0, t_end, n_samples)
    sol = solve_ivp(
        body.rhs, (0.0, t_end), h0, method=method, t_eval=t_eval, rtol=rtol, atol=atol
    )
    if not sol.success:
        raise RuntimeError(f"Integration failed: {sol.message}")
    return sol.t, sol.y
