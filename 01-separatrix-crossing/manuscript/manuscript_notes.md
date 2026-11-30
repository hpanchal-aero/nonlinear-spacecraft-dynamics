# Project 01 report: working notes (2026-11-27)

Positioning (option C, recommended in literature/research_gap.md Section 7): a technical-report-style document on verification, validation and limits of a
separatrix-map description of resonant rotational transitions of an asymmetric rigid body under a weak body-fixed periodic torque. NOVELTY IS NOT CLAIMED.
Venue: IAC 2027 (Poznan), symposium C1 (IAF Astrodynamics); abstract submitted (selection March 2027, paper due 20 Sep 2027). Do not submit this work elsewhere meanwhile. Repository state cited: tag p01-v1.0, commit 4032076.

## Claims and their evidence (each sentence in the paper must trace to a row)
| ID | Claim | Evidence (files; labels in validation/validation_report.md) | Status |
|---|---|---|---|
| C1 | Exact torque-free benchmarks (invariants, equilibria, separatrix, heteroclinic arcs, elliptic polhode period) are reproduced by the code | tests/test_theory_sympy.py, test_numerics_baseline.py, test_convergence.py, test_period.py; V1-V7 | VERIFIED |
| C2 | The first-order change of S per flip has a closed form, checked against integration for two bodies | tests/test_first_order_kick.py, test_kick_closed_form.py, test_second_body.py; V8, V9, V17 | VERIFIED |
| C3 | A torque along the intermediate axis conserves S exactly (cannot change the rotational state) | tests/test_axis2_invariance.py; V10 | VERIFIED |
| C4 | Crossing probability has resonance families: constant-sign kick (axis 1) at Omega T_half = 2 pi m, alternating kick (axis 3) at pi (2m - 1); peaks about 4-11% below naive (baseline body); mixed directions show both | experiments/parameter_studies README R3-R5, R18; results/data frequency sweeps | OBSERVED, reproduced by the map |
| C5 | A separatrix map built from C1-C2 reproduces full-equation outcomes (agreement 0.90-0.98 in the sweeps) and basins (0.99) | compare_map_vs_simulation.py, basin_map_vs_simulation.py, basin_tolerance_check.py; C1-C4, C8 | VERIFIED (limited to the tested cases) |
| C6 | Chaos classes of the map agree with the full equations statistically (94.9%); individual chaotic orbits are not reproducible | chaos_statistics_full_vs_map.py, lyapunov_controls.py, tolerance_sensitivity.py; C5, C6 | OBSERVED, one parameter point |
| C7 | The crossing machinery reproduces the Bao-Neishtadt capture probabilities (nine cases, branches k = 1, 2, 3) | tests/test_bao_neishtadt.py, bao_neishtadt_validation.py, bao_neishtadt_branches.py; C7 | VERIFIED at eps = 1e-3 only; convergence in eps not shown |
| C8 | A pointing error of an axis-1 torque adds an alternating-kick resonance family at about half the frequency | mixed_direction_study.py; C3; results/data/physical_examples.md | OBSERVED (map; simulation checked at 30 and 60 deg only) |

## What is NOT claimed
Novelty of Melnikov-type chaos or separatrix splitting under periodic torques (published: items 6-13, 41-46 of the literature review); a rigorous manifold-splitting proof;
dissipation, flexibility, slosh or gravity-gradient effects; behaviour for nearly axisymmetric bodies; any effect on a real spacecraft; any comparison with flight data;
convergence of the Bao-Neishtadt probabilities as eps -> 0.

## Figure inventory (files in results/figures; check each visually before use)
polhodes_baseline.png (seen), period_vs_energy.png (seen), trajectory_axis1_eps1e-05_om0.197_dT0.0001.png (seen), crossing_fraction_axis1_dT0.0001.png (seen),
frequency_sweep_axis1_kick0.6_dT0.0001.png and frequency_sweep_axis3_kick0.6_dT0.0001.png (seen), map_vs_simulation.png (seen), mixed_direction_kick0.4_dT0.0001.png (seen),
poincare_portrait_om0.18_kappa0.4_dT0.0001.png and ..._om0.3_... (seen), basin_map_vs_simulation_om0.18_kappa0.4_dT0.0001.png and ..._om0.3_... (seen),
second_body_sweep_dT0.0001.png (seen), bao_neishtadt_validation.png (seen; used as Fig. 1).
Tables: validation tables from validation/validation_report.md; physical-unit table from results/data/physical_examples.md.

## Writing rules
1. Every number comes from a file in the repository; no new analysis while writing. 2. Use "consistent with" and "reproduces within", not "proves". 3. State the regime of every
result (body, S0, kick, window). 4. Report the corrections made during the project (experiments/parameter_studies/README.md) where they affect a claim. 5. No sentence claims novelty.
6. Do not cite a source whose bibliographic fields are marked UNVERIFIED.

## Before submission anywhere
- Read items 6, 9, 41-46 of the literature review in full (institutional access needed for several); update research_gap.md.
- DONE: all nine cited entries in references.bib were checked against publisher or repository records and DOIs added; the uncited, unverified entries stay out.
- Compare the Bao-Neishtadt formulas with the published SIAM version (only the arXiv text was used).
- Decide venue and authorship; check the venue's rules on preprints and on code availability. Archive the repository at the cited commit if the venue asks for it.
