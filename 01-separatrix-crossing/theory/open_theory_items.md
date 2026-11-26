# Project 01: open theory items (Stage 6)

Status: notes, 2026-11. Nothing here is a result. Items marked (derived by hand) have not been verified numerically.

## 1. What has been established
- First-order change of S during one separatrix flip, Delta S = eps * M * cos(psi), with M known in closed form
  (theory/perturbation_theory.md; verified against integration in tests V8 and V9).
- As a function of the torque phase psi the first-order kick has simple zeros. In classical Melnikov theory
  (Guckenheimer and Holmes; Holmes and Marsden; see literature_review.md items 2-4) simple zeros of the Melnikov
  function indicate transversal intersection of stable and unstable manifolds. Here that argument is only suggestive:
  the classical results are for time-periodic perturbations of planar Hamiltonian systems.

## 2. Structural facts of this problem (derived by hand)
- The unperturbed flow dh/dt = h x omega has a LINE of equilibria: h1 = h3 = 0 with h2 arbitrary.
- At (0, h2, 0) the linearisation has eigenvalues 0 and +/- lambda |h2| / H: the line is normally hyperbolic except at
  the origin, where all eigenvalues vanish.
- The planes S = 0 contain the heteroclinic connections between (0, -H, 0) and (0, +H, 0) (verified in test_theory_sympy).
  Unperturbed, H is conserved so each connection joins points of equal |h2|.
- A body-fixed torque changes |h|, so the perturbed flow is three-dimensional and non-conservative. S has the exact rate
  dS/dt = 2 (c3a h1 tau1 - c1a h3 tau3) (verified; an axis-2 torque leaves S exactly constant).

## 3. What a rigorous treatment would need (not done)
1. A statement of persistence of the normally hyperbolic line of equilibria under the perturbation (Fenichel-type theory),
   with its stable and unstable manifolds, away from h2 = 0.
2. A Melnikov-type function measuring the splitting of those manifolds in the direction of S, accounting for the slow
   drift of |h| (order eps/Omega).
3. A statement about the region near h2 = 0, where normal hyperbolicity fails; the orbits in this study stay at
   |h2| ~ H during the lingers but the flips pass through h2 = 0.
No claim of transversal splitting for the full flow is made here. The numerical evidence (separatrix map vs simulation,
Lyapunov exponents, tolerance checks) supports the picture; it is not a proof.
