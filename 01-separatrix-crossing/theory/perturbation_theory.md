# Project 01: Perturbation Theory (first order), body-fixed periodic torque

Status: DRAFT 2026-11-05. Derived by hand; checked by tests/test_first_order_kick.py (V8).
The Melnikov-type first-order calculation is established methodology (Holmes and Marsden;
see literature_review.md items 2, 3, 6); no novelty is claimed here.

## 1. Model
    dh/dt = h x omega + eps g cos(Omega t + phi),   omega = I^-1 h,   g fixed in the body frame.
H and T are no longer conserved, but
    S(h) = 2T - |h|^2/I2 = c3a h1^2 - c1a h3^2,
c3a = 1/I1 - 1/I2, c1a = 1/I2 - 1/I3, defines the separatrix as S = 0 independently of |h|.
The sign of S (with the sign of h1 or h3) labels the four rotational states.

## 2. Rate of change of S
Since d(2T)/dt = 2 sum h_i hdot_i / I_i and d(H^2)/dt = 2 sum h_i hdot_i,
    dS/dt = 2 sum_i h_i hdot_i (1/I_i - 1/I2).
The unperturbed part vanishes (S is conserved). The torque part gives
    dS/dt = 2 eps cos(Omega t + phi) [c3a g1 h1 - c1a g3 h3].
The axis-2 component of the torque does not appear at all: this rate is exact, so S is conserved exactly for a torque along axis 2.

## 3. Kick during one separatrix flip
On the arc with signs (h1, h3) = (+, +): h1 = A sech(lam t), h3 = B sech(lam t),
A = H sqrt(a/(a+b)), B = H sqrt(b/(a+b)). Let psi = Omega t_c + phi, the torque phase at
mid-flip. Using the integral of sech(x) cos(kx) over the real line, equal to pi sech(pi k / 2):
    Delta S = 2 eps C (pi/lam) sech(pi Omega / (2 lam)) cos(psi),   C = c3a g1 A - c1a g3 B.
- Changes sign with psi: this is the source of separatrix crossings.
- Exponentially small for Omega >> lam.
- Zero for a pure axis-2 torque (S is then conserved exactly, Section 2).
For I = (1,2,3), H = 1: c3a A = 1/4, c1a B = sqrt(3)/12, pi/lam = 10.883.

## 4. Limits of this result
First order in eps only, along the unperturbed arc. It is not a proof that the stable and
unstable manifolds intersect transversally: H is not conserved and the flow is three-dimensional,
so the rigorous Melnikov argument needs additional care (to be done in the next sub-step).
