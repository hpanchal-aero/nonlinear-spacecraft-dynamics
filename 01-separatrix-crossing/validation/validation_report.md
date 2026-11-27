# Project 01: Verification and validation report

Status: 2026-11-27 (Stage 7, draft). Every number below is copied from output produced by the scripts and tests in this repository.
Reproduce the whole test suite with `.venv/bin/python -m pytest -q 01-separatrix-crossing/tests` (expect 42 passed). Experiment scripts and
their commands are listed in `experiments/parameter_studies/README.md`.

Labels: VERIFIED = a test or comparison passes; OBSERVED = numerical observation without a test; HYPOTHESIS = untested explanation;
REFUTED; OPEN. "Verification" asks whether the code solves the stated equations correctly; "validation" asks whether the model (map, theory)
reproduces an independent or higher-fidelity reference. The two are reported separately.

## 1. Verification (code and algebra)

| ID | What is checked | Result |
|---|---|---|
| V1 | Symbolic (SymPy): Euler form = h-form; H^2 and T conserved; linearisation at the six equilibria; separatrix planes; four heteroclinic arcs; lune areas sum to 4 pi; Bao-Neishtadt k^2 consistency; baseline values | 7 tests pass; heteroclinic residual < 1e-20 at 4 inertia sets x 4 times; exact symbolic zero at the baseline |
| V2 | Conservation of H and T along orbits (DOP853, 200 time units) | drift 1e-15 near stable axes; 1.5e-12 (H) and 2.9e-12 (T) near the saddle at rtol 1e-12 |
| V3 | Initial growth near the intermediate-axis saddle equals lambda | relative error 5.4e-8 |
| V4 | Integrator tracks the exact heteroclinic solution | max error 2.1e-13 (rtol 1e-13); 3.9e-6 (rtol 1e-6) |
| V5 | Monte Carlo lune areas (2e6 points) | all four fractions within 1.96 sigma of 1/3, 1/3, 1/6, 1/6 |
| V6 | RK4 convergence order | observed order 3.987, 3.994, 3.997, 4.000; self-convergence orders agree |
| V7 | Exact polhode period (Jacobi elliptic) vs integrator | relative error <= 5.4e-14; small-oscillation limits agree to every printed digit; log slope 6.92820 = 2/lambda |
| V8 | First-order kick vs direct integration (window 24) | error / amplitude 1.7e-7 to 6.2e-5 over 24 cases; kick linear in eps; axis-2 torque gives kick 1e-16 |
| V9 | Closed-form kick (pi/lambda) sech(pi Omega / 2 lambda) vs finite-window integral | converges to 5e-13 - 4e-11 at L = 96; quadrature independent of eps |
| V10 | S conserved exactly under an axis-2 torque (eps up to 3e-2) | max |S - S0| <= 3.7e-14 while |h| varies from 0.29 to 1.72 |
| V11 | Separatrix map vs simulation flip by flip (12 flips) | axis 1: 1.4e-3 S0; axis 3: 2.4e-3 S0; without sign alternation 0.219 S0 |
| V12 | General-direction map reproduces the axis maps | 192 parameter sets; 5.4e-15 S0 (first 13 entries), 6.1e-12 S0 (whole run), no flag differences |
| V13 | Poincare map: area preservation, tangent map | |det J - 1| = 1.1e-16; tangent map vs nearby orbits 7.2e-9; Lyapunov estimate without kick at the finite-N floor |
| V14 | Half-period precision vs 40-digit reference | vectorised version 1e-16 at all S; scalar version loses accuracy for small S (1.3e-9 at S = 1e-9) |
| V15 | Variational equations of the full flow | tangent vs separation of nearby orbits 2.5e-7 |
| V16 | Bao-Neishtadt implementation | quadrature action = separatrix area to 2e-9; paper's equation = our body model under the proper rotation to 2e-16; |G| conserved to 1.3e-11; probability formulas sum to 1, are antisymmetric in rho and continuous at r = 1, 3, 5 |
| V17 | Second body I = (1, 1.5, 4) | period 3e-14; kick error / amplitude <= 6.5e-6; kick ratio -0.89443 = -s; map vs simulation 2.8e-3 and 1.3e-3 S0 |

## 2. Validation

| ID | Comparison | Result |
|---|---|---|
| C1 | Map vs full simulation, outcome of 4512 runs per sweep (body 1, S0 = 2e-4) | agreement 0.919 / 0.925 / 0.982 (axis 1 kick 0.6, axis 3 kick 0.6, axis 1 kick 0.3) against 0.730 / 0.736 / 0.879 for the map with frozen period |
| C2 | Map at starting energies not used to build it | S0 = 2e-5: agreement 0.971, recall 0.87; S0 = 2e-3: agreement 0.946, recall 0.78 |
| C3 | Mixed torque directions (beta = 30 and 60 deg) | agreement 0.931 and 0.900; recall 0.73 and 0.70 |
| C4 | Basin of crossing on 48 x 48 starts (kick 0.4 S0) | agreement 0.994 (Omega 0.18) and 0.993 (0.30); all 14 and 16 disagreements within one cell of a basin boundary; outcome maps identical at rtol 1e-10, 1e-12, 1e-13 (so the disagreements are map errors) |
| C5 | Class cross-table (E, C, R), 196 starts, Omega 0.30, kappa 0.8 | 94.9% on the diagonal; 86 of 87 map-regular starts with s0 >= 1 are regular in the full equations; 15 of 16 map-chaotic starts are non-regular (chance 0.04). Caveat: the full-equation escape class used a chunk-end proxy |
| C6 | Lyapunov exponents of the full equations | regular orbits equal their no-torque shear values (ratios 0.91-1.14 at N = 3000); chaotic orbit 1: 0.0173 at N = 3000 against 0.0038 without torque (log-growth 52 against 11) |
| C7 | Independent published result: Bao and Neishtadt capture probabilities | nine internal-momentum cases (branches k = 1, 2, 3; mirror cases; f1, f3 irrelevant) agree at eps = 1e-3 with all |z| < 1.7; 9 of 1000 samples unresolved only in one case. Not demonstrated: convergence in eps (eps >= 1e-3 only); arXiv text only |
| C8 | Second body, frequency sweeps (kick 0.4 S0) | agreement 0.974 and 0.973; recall 0.88 and 0.92; peaks within 0.005 of the map |

## 3. Regimes where the evidence is weak or absent

- Chaotic individual orbits: predictability horizon 44-54 flips (orbit 2), 144-152 (orbit 3), 728-820 (orbit 1) at kappa 0.8; the first crossing of orbit 3 is flip 152 / 395 / 164 / 164 at rtol 1e-9 / 1e-10 / 1e-12 / 1e-13. Only statistics are reproducible. (OBSERVED)
- Chaos statistics (Lyapunov classes) were checked at one parameter point (Omega 0.30, kappa 0.8) and one body.
- Larger kicks and amplitudes (resonance overlap): map agreement degrades (S0 = 2e-3, eps up to 4e-3: recall 0.78).
- Nearly axisymmetric bodies, other starting energies for the Poincare portraits, torque directions outside the 1-3 plane, torques with other time dependence: untested.
- Dissipation, flexibility, propellant motion are absent from the model (Projects 02 and 07-10).
- Rigorous Melnikov argument for the non-conservative three-dimensional flow: not done (theory/open_theory_items.md).
- Bao-Neishtadt formulas were taken from the arXiv text; the SIAM version has not been compared.
