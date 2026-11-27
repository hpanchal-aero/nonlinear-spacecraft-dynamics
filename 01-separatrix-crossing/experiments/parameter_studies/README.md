# Project 01: Stage 5 log (periodic body-fixed torque on the torque-free asymmetric body)

Setup: I = (1, 2, 3), H = 1 (normalised units), S0 = 2 dT = 2e-4 unless stated, observation window 1300,
32 or 64 uniformly spaced torque phases, DOP853 integration. A transition = sign change of
S = 2T - |h|^2/I2 at a linger midpoint (zero of dh2/dt). Torque: eps * g * cos(Omega t + phase), g fixed in body.

Labels: [VERIFIED] a test passes; [OBSERVED] numerical observation, not explained by a test;
[HYPOTHESIS] untested explanation; [OPEN] not yet investigated.

## Reproduce
    .venv/bin/python -m pytest -q 01-separatrix-crossing/tests
    S=01-separatrix-crossing/experiments/parameter_studies
    .venv/bin/python $S/trajectory_with_torque.py --axis 1 --eps 1e-4 --omega 0.3 --dT 1e-4
    .venv/bin/python $S/crossing_ensemble.py --axis 1          # also --axis 3; --axis 2 --eps 3e-4 1e-3 3e-3 1e-2 3e-2
    .venv/bin/python $S/frequency_sweep.py --axis 1            # also --axis 3
Raw data: results/data/*.csv; figures: results/figures/*.png.

## Results
R1 [VERIFIED] dS/dt = 2 (c3a h1 tau1 - c1a h3 tau3). The change of S over one separatrix flip equals
   2 eps C (pi/lam) sech(pi Omega/(2 lam)) cos(psi) to first order (tests V8, V9).
R2 [VERIFIED] A torque along axis 2 conserves S exactly (to ~1e-14) at any amplitude (test_axis2_invariance).
   It changes |h| but cannot move the body between rotational states.
R3 [OBSERVED] Axis 1, S0 = 2e-4: no crossing for kick/S0 < ~0.2 (Omega = 0.197, on resonance) or < ~0.4
   (Omega = 0.3, anti-resonant); fraction ~0.97 at kick/S0 ~ 3 for both. Curves vs kick/S0 do not collapse.
   Axis 3 ordering of the two frequencies is reversed relative to axis 1.
R4 [OBSERVED] Frequency sweep at fixed kick = 0.6 S0: crossing fraction peaks near Omega = pi k / T_half
   (T_half = 31.90 at S0), axis 1 at even k, axis 3 at odd k (interleaved). Peaks lie ~5-10% below the
   predicted frequencies. Zero-crossing windows exist between peaks (axis 1: Omega ~ 0.25-0.32).
H1 [HYPOTHESIS] The kick of axis 3 alternates in sign between flips because h3 alternates sign for orbits
   around axis 1; this places its resonances at half-integer positions. Supported by R4.
H2 [HYPOTHESIS] The downward shift of the peaks is caused by the period lengthening as S decreases on
   crossing trajectories (T_half ~ ln(1/S)). Untested.
H3 [HYPOTHESIS] Pendulum-like resonance island: best-phase drop in S scales ~ sqrt(eps) (observed for axis 1,
   Omega = 0.197); threshold kick/S0 ~ Omega/(4 lam). Hand estimate only; not verified.
O1 [OPEN] Crossing remains substantial between peaks at Omega > ~0.3 (axis 1) with eps growing 28x across the
   sweep. Not explained (possible role of higher-order terms in eps).
O2 [OPEN] Isolated crossing at Omega = 0.280 (axis 1, 4/32 phases). Needs a finer scan.
O3 [OPEN] Dependence on S0 and on the observation window; phase resolution (32/64 phases).
O4 [OPEN] Validation against an independent published result (Bao and Neishtadt capture probabilities).
O5 [OPEN] Literature check for resonant separatrix crossing / chaotic layers in forced rigid-body motion.

## Corrections made during Stage 5 (for the record)
- An axis-2 torque was first expected to give an O(eps^2) effect; in fact S is conserved exactly.
- Predicted peak widths (a few hundredths) were too narrow; observed ~0.08 for the first peaks.
- Predicted vanishing of higher resonances was wrong; crossing persists and the dips fill in.

# Project 01: Stage 6 log (separatrix map, Poincare portraits, Lyapunov exponents)

Labels as above, plus [REFUTED]. Same setup unless stated: I = (1, 2, 3), H = 1, S0 = 2 dT = 2e-4, window 1300 (~40 flips).
Transition = sign change of S at a linger midpoint. The separatrix map uses only verified ingredients
(closed-form first-order kick, exact elliptic half-period, sign alternation of the h3 kick); nothing is fitted.

## Reproduce (additional commands)
    S=01-separatrix-crossing/experiments/parameter_studies
    .venv/bin/python -m pytest -q 01-separatrix-crossing/tests                      # expect 42 passed (34 at the end of Stage 6)
    .venv/bin/python $S/compare_map_vs_simulation.py                                # stored sweeps
    .venv/bin/python $S/mixed_direction_study.py                                    # beta scan (~4 min)
    .venv/bin/python $S/poincare_portrait.py --omega 0.18 --kappa 0.4               # also --omega 0.30
    .venv/bin/python $S/basin_map_vs_simulation.py --omega 0.18 --kappa 0.4         # also --omega 0.30
    .venv/bin/python $S/escape_statistics.py
    .venv/bin/python $S/full_lyapunov_check.py; .venv/bin/python $S/lyapunov_controls.py
    .venv/bin/python $S/chaos_statistics_full_vs_map.py; .venv/bin/python $S/recheck_escape_orbits.py
    .venv/bin/python $S/tolerance_sensitivity.py; .venv/bin/python $S/basin_tolerance_check.py --omega 0.18

## Results
R5 [VERIFIED] The map reproduces the full simulations run by run: agreement 0.919 / 0.925 / 0.982 (axis 1 kick 0.6,
   axis 3 kick 0.6, axis 1 kick 0.3), against 0.730 / 0.736 / 0.879 for the map with the period frozen at T_half(S0).
   New starting energies (not used to build the map): agreement 0.971 (S0 = 2e-5) and 0.946 (S0 = 2e-3), recall 0.87
   and 0.78. Mixed directions: agreement 0.931 (beta = 30 deg) and 0.900 (60 deg), recall 0.73 and 0.70.
R6 [VERIFIED] Sign alternation of the axis-3 kick: map error 0.0024 S0 with alternation, 0.219 S0 without
   (test_separatrix_map). Axis-1 map reproduces the simulation to 1.4e-3 S0 over 12 flips.
R7 [VERIFIED] Basin comparison on 48 x 48 starts (kick 0.4 S0): agreement 0.994 (Omega 0.18) and 0.993 (0.30);
   every one of the 14 and 16 disagreeing points is within one cell of a basin boundary; none is tolerance-sensitive
   (outcome maps identical at rtol 1e-10, 1e-12, 1e-13). The disagreements are therefore map errors.
R8 [VERIFIED] Poincare map: area-preserving (|det J - 1| ~ 1e-16), tangent map matches the separation of nearby
   orbits (7e-9), no-kick Lyapunov exponent at the finite-N floor.
R9 [OBSERVED] Poincare portraits, kick 0.4 S0: Omega 0.18 has a resonance island at s* = 0.42 and an invariant-curve
   wall (no trapped chaos); Omega 0.30 has a thin chaotic layer (about 1% of starts). Escapes are prompt
   (median 2-6 flips) with a slow tail (rate 0.001-0.005 per flip between 100 and 1000 flips).
R10 [OBSERVED] Escape wall height grows ~ sqrt(kappa) at Omega 0.18 (ratios 1.24-1.55 per doubling), faster at 0.30.
R11 [VERIFIED] Variational equations of the full flow match the separation of nearby orbits (2.5e-7).
R12 [VERIFIED] Regular orbits: full-equation exponent equals the no-torque shear value (ratio 0.91-1.14 at N = 3000).
   Chaotic orbit 1 (kappa 0.8, Omega 0.3): exponent 0.0173 at N = 3000 against 0.0038 without torque; the log-growth
   difference is 40 (growth factor ~1e17), which linear shear cannot produce.
R13 [VERIFIED] Class cross-table, 196 starts: 94.9% on the diagonal (Cohen kappa 0.91); 86/87 of map-regular starts
   with s0 >= 1 are regular in the full equations; 15/16 map-chaotic starts are non-regular (chance baseline 0.04).
   Caveat: the full-equation escape class used a chunk-end proxy, not the exact midpoint definition.
R14 [OBSERVED] Predictability horizons (kappa 0.8): 728-820 flips (orbit 1), 44-54 (orbit 2), 144-152 (orbit 3).
   Orbit 3's first crossing is flip 152 / 395 / 164 / 164 at rtol 1e-9 / 1e-10 / 1e-12 / 1e-13: the first crossing
   of an individual chaotic orbit depends on the integrator tolerance; orbit 2's (flip 40) does not.
H1 [SUPPORTED by R6] The h3 kick alternates in sign from flip to flip.
H2 [REFUTED] Peak shift scaling with kick strength (experiment A: first peak at 0.175 for kick 0.3 and 0.6).
H4 [SUPPORTED by R5] The peaks lie below 2 pi m / T_half(S0) because the resonance centre is at s* < 1 (S-dependence of
   the period); the frozen-period map puts the peaks at the naive positions.
H5 [HYPOTHESIS] Escape region at Omega 0.30 is set by overlapping small resonances, at 0.18 by one large island.
H6 [HYPOTHESIS] Low-frequency resonances need smaller kicks to cross (a1 peak appears at kick 0.054 S0, c1 at 0.127 S0).

## Open items
O3 [OPEN] Dependence of chaos statistics on S0 and on the body (only I = (1,2,3) and S0 = 2e-4 for the portraits).
O4 [OPEN] Independent validation against a published result (Bao and Neishtadt capture probabilities).
O5 [OPEN] Targeted literature search for rigid-body-specific work on resonant separatrix crossing (not yet done).
O6 [OPEN] Exact-definition recomputation of the R13 cross-table; chaos statistics at other (Omega, kappa).
O7 [OPEN] Rigorous Melnikov-type argument for the non-conservative 3-D flow (theory/open_theory_items.md).
O8 [OPEN] The map's remaining error near basin boundaries (14 and 16 points); whether higher-order kick corrections
   remove it.
O9 [OPEN] Orbit 2's predictability horizon (44-54 flips) is shorter than a simple estimate (85-230); cause unknown.
O10 [OPEN] Nature of "chaotic transitions": most crossings are prompt (R9); only about 10% of starts at kappa 0.8 are
   trapped and chaotic. Whether crossing orbits spend time wandering chaotically before crossing is untested.
Decision: parameter continuation (BifurcationKit) not used: island centres follow from tau(s*) = 2 pi m / Omega.

## Corrections made during Stage 6 (for the record)
- Crossing threshold in kick/S0 was first quoted from off-resonance data (0.2-0.3); at the true resonance peak it is lower.
- Earlier "unexplained" high-frequency crossing (O1) was fixed kick = 0.6 S0 at every frequency, not a small kick.
- "Blind angle" is blind on half of the flips only (alternating-kick picture), not on all flips.
- A 'transient dips' explanation for orbits 2-3 was proposed, then withdrawn (R14: orbit 2 crossing is real).
- The scalar half-period (separatrix_map.half_period) loses ~1e-9 relative accuracy at S = 1e-9; the vectorised one is accurate.
- Ensemble tables report 'n_midpoints' including a duplicate initial entry (no effect on crossing flags).

# Project 01: Stage 7 log (independent validation, robustness)

Labels as above. Reproduce: .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/bao_neishtadt_validation.py
(about 10 min) and bao_neishtadt_branches.py (about 4 min).

R15 [VERIFIED] Independent validation of the separatrix-crossing machinery against Bao and Neishtadt (arXiv:1712.05357,
   Eqs. 8, 16-18; arXiv text only, SIAM version not checked). Model: dG/dt = G x (I^-1(tau) G - eps f), A = 3, C = 1,
   B = 2 - 0.6 tau. Quadrature action equals the paper's separatrix area to 2e-9; the paper's equation equals our body model
   under the proper rotation G = (h3, -h2, h1) to 2e-16; S(0) = 2 pi / 3 reproduces the Stage 2 lune area.
R16 [VERIFIED at eps = 1e-3, N = 1000] Capture fractions into D2 for nine internal-momentum cases (f2 = 0, +0.1, +0.2, +0.6,
   -0.2, +1.2, +1.8, -1.2 and f = (0.3, 0.2, 0.3)) agree with the formula averaged over the ensemble, all |z| < 1.7. Branches
   k = 1, 2, 3 (odd and even) and the mirror symmetry (sums 0.979 and 0.996) are reproduced; the binned trends with tau*
   have the predicted signs. Adding f1 and f3 changes nothing (difference -0.002): only the intermediate-axis component
   matters, as in the paper.
R17 [OBSERVED] Finite-eps behaviour: at eps = 4e-3 only 30% of samples were classified by the end of the run and the six
   original cases deviate by up to 0.061 (|z| up to 2.2); at 2e-3, 86% were classified and deviations are below 0.03.
   Convergence in eps is NOT demonstrated (three values, sampling noise about 0.015).
H7 [SUPPORTED] Unclassified samples are those with late tau* (median 0.51-0.52 at eps = 2e-3): the orbit has not had time to
   reach E < -5 eps by the end of the run.
Closes O4 (validation against an independent published result), with the limits above: one inertia program, eps >= 1e-3.

## Corrections made during Stage 7 (for the record)
- Predicted run times for the validation experiments were too short (9.6 and 4.0 minutes against 3-6 and 2-4).
- Predicted at most 2% unresolved samples; this held only at eps = 1e-3 (0% and 0.9%), not at 2e-3 (14%) or 4e-3 (70%).
- A statement that the deviation from the formula shrinks as eps decreases was not supported (not monotone).

R18 [VERIFIED] Second body I = (1, 1.5, 4) (s = 0.894, lambda = 0.373; here the axis-3 kick is the stronger one, ratio axis 1 / axis 3 =
   0.894). Exact period formula vs integrator: 3e-14 relative. First-order kick vs integration: error / amplitude <= 6.5e-6;
   numerical axis-1 / axis-3 kick ratio -0.89443 = -s. Map vs simulation flip by flip over 12 flips: 2.8e-3 S0 (axis 1, Omega = 2 pi / T_half)
   and 1.3e-3 S0 (axis 3, Omega = pi / T_half); without the sign alternation the axis-3 error is 0.90 S0. Frequency sweeps (kick 0.4 S0,
   S0 = 2e-4, 161 frequencies x 32 phases = 5152 runs per axis): per-run agreement 0.974 (axis 1) and 0.973 (axis 3), recall 0.88 and 0.92,
   peaks of simulation and map agree within 0.005 in Omega, first three peaks at 0.90-0.94 of the naive positions, axis-3 peaks interleave
   with axis-1 peaks (a1 < c1 < a2 < c2 < a3 < c3 < a4).
   Limits: two bodies; I2 / I1 = 2 and 1.5, I3 / I2 = 1.5 and 2.67: no nearly axisymmetric body tested; one S0 and one kick strength.
O11 [OPEN] Behaviour of the map and the formulas for nearly axisymmetric bodies (lambda -> 0).
O12 [OPEN] Torque ROTATING in a body plane (quadrature components, e.g. an unbalanced rotor) is not covered (only fixed-direction
   torques with in-phase components). By hand (untested): kick = 2 eps (pi/lam) sech(pi Omega/(2 lam)) [c3a sigma1 A cos(psi) - c1a sigma3 B sin(psi)],
   which for alternating sigma3 should give the same two resonance families with the same coherent strengths a and b.
