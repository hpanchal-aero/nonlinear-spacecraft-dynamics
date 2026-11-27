# Project 01: research gap (status 2026-11-27; not a claim of novelty); see Section 7 for the assessment after the extended search

References are numbered as in `literature_review.md`.

## 1. What is already known
- The torque-free asymmetric rigid body, its separatrix and the intermediate-axis flip are classical (items 20, 21).
- Melnikov-type analysis of the Euler body under periodic and other perturbations (gravity, damping with internal parts, elliptic orbit, liquid fill,
  gyrostat) is published (items 2-4, 6-13).
- Separatrix crossing with probabilistic capture under slow parameter variation is solved analytically for slowly moving masses (item 14).
- The separatrix map, chaotic layers, resonance involvement and the frequency structure of layer width are general theory (items 15, 22-27, 32-36).
- Qualitative flipovers from separatrix crossing in perturbed rigid bodies are noted in the astrophysical literature (item 30).

## 2. What Project 01 has investigated
- A small body-fixed periodic torque on the torque-free asymmetric body, along axis 1, axis 3, axis 2 and mixed directions in the 1-3 plane;
  two bodies, mostly one starting energy; map, full equations, Lyapunov exponents, independent check against item 14.
- Results: closed-form first-order kick; exact S-conservation under an intermediate-axis torque; resonance families c (constant kick part,
  Omega T_half = 2 pi m) and a (alternating kick part, pi (2m - 1)) shifted below the naive positions by the S-dependence of the period;
  separatrix map built from verified ingredients reproduces outcomes (agreement 0.90-0.99) and phase-space structure (basins 0.99).

## 3. What remains uncertain
- Whether a rigid-body-specific quantitative treatment of this kind exists in the literature: NOT found in three English-language searches;
  absence NOT established. Russian-language and celestial-mechanics work on satellite attitude chaos has not been searched.
- Relation between the constant-plus-alternating kick and the separatrix algorithmic map for asymmetric perturbations (items 33, 39).
- Behaviour for nearly axisymmetric bodies, other energies, other disturbance shapes, and in the presence of dissipation.
- A rigorous manifold-splitting statement for the non-conservative three-dimensional flow.

## 4. The question this project addresses
Original: can weak perturbations make an asymmetric spacecraft cross rotational separatrices and change rotational state?
Answer found (for this model): yes, for a periodic body-fixed torque with a component along the largest or smallest principal axis; never for
a torque along the intermediate axis; the outcome is governed by the phase relation between successive flips and the torque, hence by the
frequency, with resonance families whose positions depend on which axis the torque acts along.

## 5. Evidence that would establish a contribution (not yet in hand)
1. A literature search (including non-English and celestial-mechanics literature) that finds no equivalent quantitative treatment, or that
   shows precisely what is new relative to it (items 6, 14, 30 and 33 are the nearest neighbours).
2. At least one result that the general separatrix-map theory does not give directly: candidates are the axis-dependent resonance rule, the
   exact S-invariance, and the pointing-error picture (a misaligned axis-1 torque adds an alternating family at roughly half the frequency).
3. Evidence beyond two bodies (including a nearly axisymmetric one) and beyond one starting energy.
4. A statement of what is NOT claimed: no rigorous proof, no dissipation, no flexibility, no experimental data.

## 6. Candidate contribution statements (to be decided by the researcher; none is claimed)
A. Application and validation: a separatrix-map description of resonant separatrix crossing for an asymmetric rigid body under a body-fixed periodic torque.
B. Engineering rule: axis-dependent resonance structure and the effect of a pointing error.
C. Foundation for later projects (dissipation, gravity-gradient forcing); publish after the portfolio has more to say.

## 7. Update 2026-11-27 (after the extended search; supersedes the optimism of Sections 5-6)
Items 40-48 of the literature review. What the nearest published work covers (excerpt level, five of six papers not read in full):
- Melnikov-type chaos for rigid bodies, gyrostats and dual-spin spacecraft under small periodic torques, with analytic Melnikov functions and Poincare sections
  (Aslanov and others; items 6-13, 41-46).
- Separatrix crossing with capture probabilities and basin boundaries, validated against simulation, for rigid-body spacecraft under SLOW torques (item 40) and
  slow inertia change (item 14).
- The exponentially small high-frequency Melnikov function (item 48), of which our sech(pi Omega / (2 lambda)) is an instance.
Consequence: a novelty claim for "Melnikov-type chaos or separatrix splitting under a periodic body-fixed torque" is NOT defensible. What is not seen in the excerpts,
and would need full-text checking before any claim: (i) crossing probability as a function of torque frequency with the two resonance families and the axis-dependent
rule; (ii) exact S-invariance under an intermediate-axis torque; (iii) the pointing-error picture; (iv) outcome-level validation of a separatrix-map reduction.
Recommendation (2026-11-27): option C. Treat Project 01 as the foundation; publish when Projects 02-03 add results; if a Project 01 manuscript is written, frame it as
validation and application with novelty not claimed. To pursue A or B: read items 6, 9, 41-46 in full first (institutional access needed for several).
