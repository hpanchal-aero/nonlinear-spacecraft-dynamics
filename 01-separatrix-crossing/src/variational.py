"""
Tangent (variational) equations of the perturbed rigid body and a Benettin estimate of the largest Lyapunov
exponent of the FULL equations of motion.

State y = (h, delta): h obeys dh/dt = h x omega + tau(t); delta obeys d delta/dt = J(h) delta with
J = d(rhs)/dh = [[0, c1 h3, c1 h2], [c2 h3, 0, c2 h1], [c3 h2, c3 h1, 0]]  (the torque does not depend on h).
Benettin: integrate in chunks, accumulate log|delta| at the end of each chunk and renormalise delta to unit length.
Flips are counted as zero crossings of h2, so the exponent per flip is comparable with the separatrix map.
Escape: S = 2T - |h|^2/I2 <= 0 at a chunk end. With linger_only=True the check is only made when |h2| >= linger_h2
(near a saddle, i.e. at a linger), which matches the accepted definition of a transition (sign of S at linger midpoints)
and ignores transient dips of S in the middle of a flip. The default (False) is the original behaviour.
"""
import numpy as np
from scipy.integrate import solve_ivp

from analysis import separatrix_function
from perturbed import make_rhs


def jacobian_h(body, h):
    c1, c2, c3 = body.c1, body.c2, body.c3
    return np.array([[0.0, c1 * h[2], c1 * h[1]],
                     [c2 * h[2], 0.0, c2 * h[0]],
                     [c3 * h[1], c3 * h[0], 0.0]])


def make_variational_rhs(body, torque):
    base = make_rhs(body, torque)

    def rhs(t, y):
        h = y[:3]
        return np.concatenate([base(t, h), jacobian_h(body, h) @ y[3:]])

    return rhs


def lyapunov_benettin(body, torque, h0, n_flips, chunk=10.0, t_cap=None, rtol=1e-10, atol=1e-13,
                      seed_vector=(1.0, 1.0, 1.0), linger_only=False, linger_h2=0.9):
    """Largest Lyapunov exponent per flip and per unit time; stops early if S reaches 0 (escape)."""
    rhs = make_variational_rhs(body, torque)
    d0 = np.asarray(seed_vector, dtype=float)
    d0 /= np.linalg.norm(d0)
    y = np.concatenate([np.asarray(h0, dtype=float), d0])
    t, logsum, flips = 0.0, 0.0, 0
    t_cap = 80.0 * n_flips if t_cap is None else t_cap
    escaped, t_escape = False, np.nan
    while flips < n_flips and t < t_cap:
        sol = solve_ivp(rhs, (t, t + chunk), y, method="DOP853", rtol=rtol, atol=atol,
                        events=lambda tt, yy: yy[1])
        if not sol.success:
            raise RuntimeError(sol.message)
        flips += len(sol.t_events[0])
        y = sol.y[:, -1].copy()
        nrm = np.linalg.norm(y[3:])
        logsum += np.log(nrm)
        y[3:] /= nrm
        t += chunk
        if separatrix_function(body, y[:3]) <= 0.0 and (not linger_only or abs(y[1]) >= linger_h2):
            escaped, t_escape = True, t
            break
    return dict(lyap_flip=logsum / max(flips, 1), lyap_time=logsum / t, flips=flips, t=t,
                escaped=escaped, t_escape=t_escape)
