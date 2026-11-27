# Project 01: Governing Equations (Torque-Free Asymmetric Rigid Body)

Status: 2026-11-27 (updated after Stages 2-7). All results below were derived by hand and are tagged
"derived by hand; since verified (V1-V7)". All checks listed in Section 9 have since been carried out (see validation/validation_report.md).

## 1. Physical system and assumptions

- A single rigid body, no external torques, no internal moving parts, no dissipation.
- Body-fixed frame B along the principal axes of inertia at the centre of mass.
- Strictly asymmetric: I1 < I2 < I3. Axis 2 is the intermediate axis.
- Established theory: Euler-Poinsot problem (Landau and Lifshitz, Mechanics, section 37;
  Poinsot 1834). Nothing in Sections 3 to 7 is claimed as new.

## 2. Notation and conventions

- omega = (w1, w2, w3): angular velocity of B relative to the inertial frame, in B.
- h = (h1, h2, h3), with h_i = I_i w_i: angular momentum about the centre of mass, in B.
- H = |h|: magnitude of angular momentum, constant. T: rotational kinetic energy.
- Units: SI in principle; computations use normalised units (see Section 8).
- The dynamics of h closes on itself. Inertial attitude is a separate kinematic problem
  and is not needed until visualisation.

## 3. Equations of motion (derived by hand; since verified (V1-V7))

Euler equations in terms of omega:

    I1 dw1/dt = (I2 - I3) w2 w3
    I2 dw2/dt = (I3 - I1) w3 w1
    I3 dw3/dt = (I1 - I2) w1 w2

Equivalent form in terms of h (obtained from dh/dt = h x omega, omega = I^-1 h):

    dh1/dt = (1/I3 - 1/I2) h2 h3
    dh2/dt = (1/I1 - 1/I3) h3 h1
    dh3/dt = (1/I2 - 1/I1) h1 h2

This h-form is the system we integrate numerically.

## 4. Invariants and polhode geometry (derived by hand; since verified (V1-V7))

    H^2 = h1^2 + h2^2 + h3^2                (momentum sphere)
    2T  = h1^2/I1 + h2^2/I2 + h3^2/I3       (energy ellipsoid)

Allowed energy range for a given H: H^2/(2 I3) <= T <= H^2/(2 I1).
Trajectories lie on the intersection of the sphere and the ellipsoid (the polhode).
The system has three state variables and two invariants, so orbits are curves on the
sphere and the unperturbed problem is integrable.

## 5. Equilibria and stability (derived by hand; since verified (V1-V7))

Equilibria: h = +/- H e_i, i = 1, 2, 3.

Linearising about rotation at rate Omega = H / I_k about axis k:

- Axis 1 (smallest inertia): d2(w2)/dt2 = (I3-I1)(I1-I2)/(I2 I3) Omega^2 w2, coefficient
  negative, so oscillatory. Axis 3 (largest inertia): coefficient
  (I2-I3)(I3-I1)/(I1 I2) Omega^2, negative, so oscillatory.
  Both are also Lyapunov stable because they are the maximum (axis 1) and minimum
  (axis 3) of T on the sphere.
- Axis 2 (intermediate): d2(w1)/dt2 = lambda^2 w1 with
      lambda = Omega * sqrt( (I3 - I2)(I2 - I1) / (I1 I3) ),   Omega = H / I2.
  Positive real exponent: saddle, unstable.

## 6. Separatrix (derived by hand; since verified (V1-V7))

The polhodes through the saddle points +/- H e2 have energy

    T_sep = H^2 / (2 I2).

Substituting into the invariants gives

    h1^2 (I2 - I1)/(I1 I2) = h3^2 (I3 - I2)/(I2 I3),

so the separatrix is two planes through the h2 axis:

    h3 = +/- s h1,    s^2 = (I2 - I1) I3 / ( (I3 - I2) I1 ).

On the momentum sphere these are two great circles meeting at +/- H e2. They cut the sphere
into four lunes: two containing +/- e1 (energy above T_sep) and two containing +/- e3
(energy below T_sep).

Solid angles on the unit sphere (a lune with dihedral angle theta has solid angle 2 theta):

    lune around +/- e1 : 4 arctan(s)      (each)
    lune around +/- e3 : 4 arctan(1/s)    (each)
    check: 2 * (4 arctan s + 4 arctan(1/s)) = 4 pi.

Relation to the literature (Bao and Neishtadt, arXiv:1712.05357, Eq. 9, labels A > B > C):
under A = I3, B = I2, C = I1 their k^2 = (1/B - 1/A)/(1/C - 1/A) = I1 (I3 - I2)/(I2 (I3 - I1)),
which equals sin^2 of arctan(1/s), so their S = 4 G arcsin k = 4 G arctan(1/s) = G times the
solid angle of one lune around e3. Their area in (l, L) coordinates is G times solid angle.
This agrees with the derivation above (a consistency check only, not an independent proof).

## 7. Heteroclinic solution on the separatrix (derived by hand; since verified (V1-V7))

Define a = (I3 - I2) I1, b = (I2 - I1) I3, a + b = I2 (I3 - I1), and

    lambda = H * sqrt( (I3 - I2)(I2 - I1) / (I1 I3) ) / I2.

On the separatrix, h1^2 = a/(a+b) (H^2 - h2^2), h3^2 = b/(a+b) (H^2 - h2^2), and
dh2/dt = (lambda / H) (H^2 - h2^2), giving

    h2(t) = H tanh(lambda t)
    h1(t) = +/- H sqrt(a/(a+b)) sech(lambda t)
    h3(t) = +/- H sqrt(b/(a+b)) sech(lambda t)

with h1 h3 > 0 for the arcs running from -H e2 to +H e2 and h1 h3 < 0 for the reverse
arcs: four heteroclinic arcs in total. The rate lambda equals the linear growth rate of
Section 5. Each arc takes infinite time: the unperturbed separatrix is never reached in
finite time.

## 8. Baseline parameter set (illustrative, normalised units; subject to change)

    I = (1, 2, 3), H = 1.

Derived expected values:

    a = 1, b = 3, a + b = 4 = I2 (I3 - I1)
    s = sqrt(3)  (separatrix planes h3 = +/- sqrt(3) h1)
    lambda = 1 / (2 sqrt 3) = 0.288675...
    lune solid angles: 4 pi/3 around +/- e1, 2 pi/3 around +/- e3
    Bao-Neishtadt notation: k = 1/2, S = 2 pi G / 3, S_tilde = 4 pi G / 3

## 9. Verification plan (all items carried out; results in validation/validation_report.md)

V1. SymPy: verify Section 3 forms are equivalent; verify the heteroclinic solution of
    Section 7 satisfies the equations exactly; verify the separatrix planes and lune areas.
V2. Numerics: conservation of H and T along orbits (tolerance sweep).
V3. Numerics: initial exponential growth near +/- H e2 agrees with lambda.
V4. Numerics: orbit started very close to the separatrix follows the Section 7 profile
    for finite time (the exact separatrix is numerically unstable).
V5. Numerics: lune areas from Monte Carlo sampling on the sphere match Section 8.
V6. Convergence: error versus integrator tolerance, and independence from the method.
V7. (done, see analytical_results.md and tests/test_period.py): the general solution in Jacobi elliptic functions and the exact
    polhode period as a function of (T, H); then compare with the integrator.

## 10. Open items

- Elliptic-function solution (V7): done, see analytical_results.md.
- Attitude kinematics (quaternion) not yet included.
- Choice of physically justified weak perturbation is deferred to Stage 5 and is a
  decision for the researcher.
