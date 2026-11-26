"""
Poincare map of the separatrix map for an axis-1 torque (constant-sign kick), in dimensionless form.

State just before flip n: (s, psi), s = S / S_ref (S_ref = S0 of the experiment), psi = torque phase at the
flip centre.
    s'   = s + kappa cos(psi)                 kappa = K / S_ref, K = first-order kick amplitude
    psi' = psi + omega tau(s'),               tau(s) = T_half(S_ref s) (exact elliptic half-period)
The map is area-preserving: its Jacobian [[1, -kappa sin psi], [omega tau', 1 - omega tau' kappa sin psi]] has
determinant 1 (tau' = d tau / d s evaluated at s'). Escape: s' <= 0 (crossing of the separatrix) or
s' >= s_max (upper end of the region where the first-order theory is used).
Largest Lyapunov exponent per flip from the tangent map, for orbits that stay for all flips.
"""
import types

import numpy as np
from scipy.special import ellipkm1


def half_period_vec(body, H, S):
    """Exact half-period T_half(S) for S > 0 (orbit around axis 1); S may be an array."""
    c1a = 1.0 / body.I2 - 1.0 / body.I3
    c3a = 1.0 / body.I1 - 1.0 / body.I2
    dT = 0.5 * np.asarray(S, dtype=float)
    M2 = H**2 + 2.0 * dT / c1a
    kp2 = 2.0 * dT * (1.0 / c1a + 1.0 / c3a) / M2
    return 2.0 * ellipkm1(kp2) / np.sqrt(M2 * c1a * c3a)


def tau_and_slope(body, H, S_ref, s, delta=1e-5):
    """tau(s) = T_half(S_ref s) and d tau / d s (central difference in ln s)."""
    tau = half_period_vec(body, H, S_ref * s)
    up = half_period_vec(body, H, S_ref * s * (1.0 + delta))
    dn = half_period_vec(body, H, S_ref * s * (1.0 - delta))
    return tau, (up - dn) / (2.0 * delta * s)


def step_map(body, H, S_ref, kappa, omega, s, psi):
    s_new = s + kappa * np.cos(psi)
    return s_new, psi + omega * half_period_vec(body, H, S_ref * s_new)


def jacobian_step(body, H, S_ref, kappa, omega, s, psi):
    """Entries (J11, J12, J21, J22) of the Jacobian of step_map with respect to (s, psi)."""
    s_new = s + kappa * np.cos(psi)
    _, tp = tau_and_slope(body, H, S_ref, s_new)
    a = omega * tp
    ks = kappa * np.sin(psi)
    return np.ones_like(s_new), -ks, a, 1.0 - a * ks


def iterate_map(body, H, S_ref, kappa, omega, s0, psi0, nflips, thin=10, s_max=200.0):
    """
    Iterate many orbits at once for up to nflips flips. Returns a namespace with:
      alive, escaped, upward (escaped through s_max), esc_flip (flip number of escape, 0 if none),
      lyap (largest Lyapunov exponent per flip, valid for orbits that stayed alive),
      hist_s, hist_psi (shape (n_records, n_orbits), NaN once an orbit has escaped; recorded every `thin` flips).
    """
    s = np.array(s0, dtype=float).ravel()
    psi = np.array(psi0, dtype=float).ravel()
    n = s.size
    alive = np.ones(n, dtype=bool)
    esc_flip = np.zeros(n, dtype=int)
    upward = np.zeros(n, dtype=bool)
    vs = np.full(n, 1.0 / np.sqrt(2.0))
    vp = np.full(n, 1.0 / np.sqrt(2.0))
    logsum = np.zeros(n)
    steps = np.zeros(n, dtype=int)
    hs, hp = [], []
    for k in range(1, nflips + 1):
        idx = np.where(alive)[0]
        if idx.size:
            sn = s[idx] + kappa * np.cos(psi[idx])
            low, high = sn <= 0.0, sn >= s_max
            out = low | high
            if out.any():
                gone = idx[out]
                alive[gone] = False
                esc_flip[gone] = k
                upward[idx[high]] = True
                idx, sn = idx[~out], sn[~out]
            if idx.size:
                tau, tp = tau_and_slope(body, H, S_ref, sn)
                a = omega * tp
                ks = kappa * np.sin(psi[idx])
                vs_new = vs[idx] - ks * vp[idx]
                vp_new = a * vs_new + vp[idx]
                nrm = np.hypot(vs_new, vp_new)
                logsum[idx] += np.log(nrm)
                steps[idx] += 1
                vs[idx], vp[idx] = vs_new / nrm, vp_new / nrm
                psi[idx] = psi[idx] + omega * tau
                s[idx] = sn
        if k % thin == 0:
            a_s, a_p = np.full(n, np.nan), np.full(n, np.nan)
            a_s[alive], a_p[alive] = s[alive], psi[alive]
            hs.append(a_s)
            hp.append(a_p)
    lyap = np.where(steps > 0, logsum / np.maximum(steps, 1), np.nan)
    return types.SimpleNamespace(s=s, psi=psi, alive=alive, escaped=~alive, upward=upward,
                                 esc_flip=esc_flip, lyap=lyap, steps=steps,
                                 hist_s=np.array(hs), hist_psi=np.array(hp))
