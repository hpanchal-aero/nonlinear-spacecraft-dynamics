# Project 01: Analytical Results (polhode period)

Status: DRAFT 2026-11-05. Derived by hand; checked against numerics by
tests/test_period.py (check V7). Established theory (Euler-Poinsot problem,
Jacobi elliptic functions); not a new result.

## 1. Reduction to one equation for h2

With c1 = 1/I3 - 1/I2 < 0, c2 = 1/I1 - 1/I3 > 0, c3 = 1/I2 - 1/I1 < 0 the equations are
    dh1/dt = c1 h2 h3,   dh2/dt = c2 h3 h1,   dh3/dt = c3 h1 h2.
Write c1a = |c1| = 1/I2 - 1/I3 and c3a = |c3| = 1/I1 - 1/I2 (both positive; c2 = c1a + c3a).
The invariants  h1^2 + h2^2 + h3^2 = H^2  and  h1^2/I1 + h2^2/I2 + h3^2/I3 = 2T  are two linear
equations for h1^2 and h3^2 in terms of h2^2. Solving them:
    c2 h1^2 = (2T - H^2/I3) - c1a h2^2
    c2 h3^2 = (H^2/I1 - 2T) - c3a h2^2
Hence  (dh2/dt)^2 = c2^2 h1^2 h3^2 = c1a c3a (A^2 - h2^2)(B^2 - h2^2),  where
    A^2 = (2T - H^2/I3)/c1a,   B^2 = (H^2/I1 - 2T)/c3a.
Using T = T_sep + dT with T_sep = H^2/(2 I2), these become numerically stable forms
    A^2 = H^2 + 2 dT / c1a,    B^2 = H^2 - 2 dT / c3a.
At dT = 0 both equal H^2 (the separatrix). For dT > 0: B < H < A (orbit around axis 1);
for dT < 0: A < H < B (orbit around axis 3).

## 2. Solution with a Jacobi elliptic function

Let m^2 = min(A^2, B^2) and M^2 = max(A^2, B^2). Substituting h2 = m x gives
    (dx/dt)^2 = c1a c3a M^2 (1 - x^2)(1 - k^2 x^2),   k^2 = m^2 / M^2,
whose solution with x(0) = 0 is x = sn(Omega t, k), with
    Omega^2 = M^2 c1a c3a.
So h2(t) = m sn(Omega t, k); h1 and h3 are proportional to dn and cn.
The function sn has period 4K(k), where K is the complete elliptic integral of the first kind.
All components return together after
    P = 4 K(k) / Omega.
The complementary parameter, written to avoid cancellation near the separatrix, is
    k'^2 = 1 - k^2 = (M^2 - m^2)/M^2 = 2 |dT| (1/c1a + 1/c3a) / M^2.

## 3. Limits (derived, to be confirmed numerically)

- Stable-axis limit (k -> 0, K -> pi/2): P -> 2 pi / Omega.
  Around axis 1 this gives frequency H sqrt(c2 c3a); around axis 3, H sqrt(c1a c2).
  These equal the linearised frequencies of Section 5 of governing_equations.md.
- Separatrix limit (k -> 1): K ~ ln(4/k'), Omega -> lambda (the saddle growth rate), so
      P ~ (2/lambda) ln(1/|dT|) + C,
  C = (4/lambda) [ ln 4 + (1/2) ln( H^2 / (2 (1/c1a + 1/c3a)) ) ].
  For I = (1, 2, 3), H = 1: 1/c1a = 6, 1/c3a = 2, so H^2/(2*8) = 1/16 and C = 0.
  The period diverges logarithmically; k = 1 gives sn -> tanh, the heteroclinic solution.

## 4. Check against an observed orbit (informal, by hand)

I = (1, 2, 3), H = 1, dT = 1.667e-7: k'^2 ~ 2.67e-6, K ~ 7.80, Omega ~ lambda = 0.288675,
P ~ 108.1, half-period ~ 54.07. The integrator gave sign changes of h2 spaced by ~54.1.
