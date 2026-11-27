# Project 01: separatrix crossing and chaotic rotational transitions in an asymmetric spacecraft

Status (2026-11-27): Stages 1-6 committed locally, Stage 7 (interpretation, documentation) in progress. Not yet pushed. Manuscript not started.
Nothing in this project claims novelty: see `literature/research_gap.md`.

## Question
Can a weak perturbation make an asymmetric spacecraft cross a rotational separatrix and change rotational state? Perturbation studied: a small body-fixed
periodic torque on the torque-free rigid body (axes 1, 2, 3 and mixed directions in the 1-3 plane), plus an independent check against a published
slow-inertia-change result.

## Main results (labels as in `validation/validation_report.md`)
- Exact torque-free benchmarks: invariants, equilibria, separatrix, heteroclinic arcs, elliptic polhode period (verified symbolically and numerically).
- First-order kick of the distance S to the separatrix per flip, in closed form; a torque along the intermediate axis conserves S exactly.
- Resonant crossing: two families (constant and sign-alternating kick) with an axis-dependent rule for the resonance frequencies.
- A separatrix map built from verified ingredients reproduces the full equations: outcome agreement 0.90-0.99, basins 0.99, chaos classes 94.9%; second body consistent.
- Independent validation: Bao-Neishtadt capture probabilities (nine cases, all |z| < 1.7 at eps = 1e-3).
- Limits: two bodies, one main starting energy, no dissipation, no rigorous manifold-splitting proof.

## Layout
- `literature/`: literature_review.md, research_gap.md
- `theory/`: governing_equations.md, analytical_results.md, perturbation_theory.md, open_theory_items.md, interpretation_aerospace.md
- `src/`: model, integrator, analytic (period), analysis (region labels), perturbed (torque and first-order kick), separatrix_map(_general), poincare, variational, bao_neishtadt, bodies
- `tests/`: 42 tests (symbolic, numerical, convergence, map, Lyapunov, Bao-Neishtadt, second body)
- `experiments/baseline/`, `experiments/parameter_studies/` (with README.md: the log of all results and corrections)
- `results/figures/`, `results/data/` (CSV outputs of the sweeps and the physical-unit examples)
- `validation/validation_report.md`

## Reproduce (from the repository root, Linux, Python 3.12)
    /usr/bin/python3 -m venv .venv && source .venv/bin/activate && python -m pip install -r requirements.txt
    .venv/bin/python -m pytest -q 01-separatrix-crossing/tests          # expect 42 passed (about 12 s)
Experiment commands and approximate run times (1-10 minutes each on a 16-core machine) are in `experiments/parameter_studies/README.md`.
Random numbers: only the Monte Carlo area check and the Bao-Neishtadt ensembles use them, with fixed seeds.
