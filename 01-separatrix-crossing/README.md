# Separatrix crossing of an asymmetric rigid body under a weak periodic torque

Status: the investigation, verification and validation are complete, and a manuscript draft is in `manuscript/`.
No novelty is claimed; the work is a verification, validation and limits study (see `literature/research_gap.md`).

## Question
Can a weak, body-fixed, periodic torque make a torque-free asymmetric rigid body cross the separatrix of the intermediate axis and change rotational state?
Torque directions studied: axes 1, 2, 3 and mixed directions in the 1-3 plane. An independent check against a published slow-inertia-change result is included.

## Main results (labels as in `validation/validation_report.md`)
- Exact torque-free benchmarks: invariants, equilibria, separatrix, heteroclinic arcs, elliptic polhode period (verified symbolically and numerically).
- Closed-form first-order change of the distance S to the separatrix per flip; a torque along the intermediate axis conserves S exactly.
- Resonant crossing: two families (constant and sign-alternating kick) with an axis-dependent rule for the resonance frequencies.
- A separatrix map built from verified ingredients, with no fitted parameter, reproduces the full equations: outcome agreement 0.90-0.98 in the sweeps (recall 0.70-0.92; the margin over a "never crosses" prediction is modest in several cases), 0.99 on a basin grid, 94.9% on chaos classes.
- Independent check: Bao-Neishtadt capture probabilities, nine cases at eps = 1e-3 (all |z| < 1.7). Convergence in eps was not shown.
- Limits: two bodies, one main starting energy, no dissipation, flexibility or internal motion, no rigorous manifold-splitting proof, no flight or laboratory data.

## Layout
- `literature/`: literature_review.md, research_gap.md
- `theory/`: governing_equations.md, analytical_results.md, perturbation_theory.md, open_theory_items.md, interpretation_aerospace.md
- `src/`: model, integrator, analytic (period), analysis (region labels), perturbed (torque and first-order kick), separatrix_map(_general), poincare, variational, bao_neishtadt, bodies
- `tests/`: 42 tests (symbolic, numerical, convergence, map, Lyapunov, Bao-Neishtadt, second body)
- `experiments/baseline/`, `experiments/parameter_studies/` (its README.md is the log of all results and corrections)
- `results/figures/`, `results/data/` (sweep outputs and physical-unit examples)
- `validation/validation_report.md`
- `manuscript/`: LaTeX source of the report (`main.tex`, `sections/`, `references.bib`); figures are taken from `results/figures/`

## Reproduce (from the repository root, Linux, Python 3.12)
    /usr/bin/python3 -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
    .venv/bin/python -m pytest -q 01-separatrix-crossing/tests    # expect 42 passed (about 12-24 s)
Experiment commands and approximate run times (1-10 minutes each on a 16-core machine) are in `experiments/parameter_studies/README.md`.
Random numbers: only the Monte Carlo area test (seed 20261123) and the Bao-Neishtadt ensembles (seed 20261125) use them. The phase ensembles are deterministic grids.
