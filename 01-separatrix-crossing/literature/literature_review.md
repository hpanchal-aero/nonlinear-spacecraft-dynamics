# Project 01 Literature Review

Status: DRAFT, first pass, 2026-11-05.
Access levels used below:
- ABSTRACT = read abstract or publisher page only.
- CITED-ONLY = seen only as an entry in another paper's reference list; not read.
- UNVERIFIED FIELD = a bibliographic field I could not confirm; do not cite until checked.
No entry has yet been read in full. Findings are therefore provisional.

## A. Foundations: Melnikov method and Hamiltonian perturbation theory

1. V. K. Melnikov, "On the stability of the center for time-periodic perturbations",
   Trudy Moskov. Mat. Obshch. 12, 3-52 (1963); Trans. Moscow Math. Soc. 12, 1-53 (1963).
   Access: CITED-ONLY (reference list of Agafonov and Muratova 2013).
   Relevance: origin of the Melnikov function used for separatrix splitting.

2. P. J. Holmes and J. E. Marsden, "Horseshoes in perturbations of Hamiltonian systems
   with two degrees of freedom", Commun. Math. Phys. 82, 523-544 (1982).
   DOI: 10.1007/BF01961239. Access: ABSTRACT and first pages.
   Content: Hamiltonian and non-Hamiltonian perturbations of integrable two-degree-of-freedom
   systems containing homoclinic and periodic orbits.
   Relevance: standard framework for proving horseshoes, hence non-integrability and chaos.

3. P. J. Holmes and J. E. Marsden, "Horseshoes and Arnold diffusion for Hamiltonian systems
   on Lie groups", Indiana Univ. Math. J. 32, 273-309 (1983).
   Access: CITED-ONLY (reference list of a Cambridge Core page).
   Relevance: Lie-group formulation suited to rigid bodies.

4. J. Guckenheimer and P. Holmes, "Nonlinear Oscillations, Dynamical Systems, and
   Bifurcations of Vector Fields", Springer (1983). DOI: 10.1007/978-1-4612-1140-2.
   Access: CITED-ONLY. Relevance: standard textbook for Melnikov analysis.

5. C. Robinson, "Horseshoes for autonomous Hamiltonian systems using the Melnikov integral",
   Ergodic Theory Dynam. Systems 8*, 395-409 (1988). DOI: 10.1017/S0143385700009500.
   Access: ABSTRACT. Relevance: peripheral; autonomous internal perturbations.

## B. Perturbed torque-free rigid body: Melnikov-type studies

6. G. L. Gray, D. C. Kammer, I. Dobson, A. J. Miller, "Heteroclinic bifurcations in rigid
   bodies containing internally moving parts and a viscous damper", J. Appl. Mech. 66(3),
   720-728 (1999). Access: ABSTRACT.
   Content: Melnikov analysis of a minor-axis to major-axis transition under viscous damping
   and non-autonomous perturbations; criterion compared with numerical simulation.
   Relevance: closest prior work to a "criterion versus simulation" comparison. MUST READ FULLY.

7. Authors UNVERIFIED FIELD, "Chaos in a spacecraft attitude maneuver due to time-periodic
   perturbations", journal and year UNVERIFIED FIELD (Penn State research-output record).
   Access: ABSTRACT. Content: chaos attributed to Smale horseshoes caused by oscillating
   subbodies; analytical criterion from Melnikov's method.

8. J. H. Peng and Y. Z. Liu, "Chaotic attitude motion of a satellite on a Keplerian elliptic
   orbit", Technische Mechanik 20(4), 311-318. Year UNVERIFIED FIELD (archive page shows a 2019
   upload date). Access: ABSTRACT. Content: Serret-Andoyer variables, Euler-Poinsot motion with
   small periodic excitation, Melnikov method, Poincare section in angular-momentum space.

9. A. Y. T. Leung and J. L. Kuang, "Chaotic rotations of a liquid-filled solid",
   J. Sound Vib. 302(3), 540-563 (2007). DOI: 10.1016/j.jsv.2006.11.009. Access: ABSTRACT.
   Content: Melnikov-Holmes-Marsden criteria cross-checked with Poincare sections and Lyapunov
   exponents.

10. J. Kuang, S. Tan, K. Arichandran, A. Y. T. Leung, "Chaotic dynamics of an asymmetrical
    gyrostat", 2001, pp. 1213-1233. Journal UNVERIFIED FIELD. Access: ABSTRACT.
    Content: Deprit variables, homoclinic solutions via elliptic functions, Melnikov
    functions, Runge-Kutta checks. Relevance: also for Project 04.

11. S. A. Agafonov and T. V. Muratova, "Onset of chaotic motion in a gyroscopic system",
    Mech. Solids 48(6), 620-622 (2013). DOI: 10.3103/S0025654413060046. Access: ABSTRACT.
    Relevance: Melnikov distance for a gimbal gyro; peripheral.

12. arXiv:1212.1848, "Perturbed pendulum-like motions of a rigid body about a fixed point".
    Authors and publication status UNVERIFIED FIELD. Access: excerpt.
    Content: Melnikov integral for a body in a weak gravity field; states that it confirms
    Kozlov's known result on separatrix splitting for an asymmetric body.
    Relevance: shows gravity-type splitting is already known.

13. Title "A mechanical system with a 'wild' horseshoe"; authors, journal, year UNVERIFIED FIELD.
    Access: ABSTRACT. Content: gyrostat with flywheel; Melnikov function amplitude diverges
    in the limit of vanishing flywheel angular momentum from negative values. Relevance: Project 04.

## C. Separatrix crossing and adiabatic theory

14. J. Bao and A. Neishtadt, "Separatrix crossing in rotation of a body with changing geometry
    of masses", SIAM J. Appl. Dyn. Syst. 18(1), 150-171 (2019); arXiv:1712.05357.
    Access: arXiv preprint read in full (2026-11-05); SIAM version not checked; formulas not yet independently verified.
    Content: free rotation with slowly moving internal parts, a perturbation of Euler-Poinsot;
    adiabatic invariant; formulas for capture probabilities at separatrix crossing.
    Relevance: CRITICAL for novelty assessment. MUST READ FULLY.

15. Authors UNVERIFIED FIELD, "Probability phenomena due to separatrix crossing", Chaos 1(1),
    42-48 (1991). DOI: 10.1063/1.165816. Access: ABSTRACT.
    Content: scattering of trajectories, random jumps in adiabatic invariants, adiabatic chaos.

16. A. Neishtadt, "Passage through a separatrix in a resonance problem with a slowly-varying
    parameter", J. Appl. Math. Mech. 39, 594-605 (1975). Access: CITED-ONLY.
17. A. Neishtadt, "Averaging method for systems with separatrix crossing", Nonlinearity 30,
    2871-2917 (2017). Access: CITED-ONLY.
18. A. V. Borisov and I. S. Mamaev, "Adiabatic invariants, diffusion and acceleration in
    rigid body dynamics", Regul. Chaotic Dyn. 21(2), 232-248 (2016). Access: CITED-ONLY.
19. A. Deprit, "Free rotation of a rigid body studied in the phase plane", Am. J. Phys. 35(5),
    424-428 (1967). Access: CITED-ONLY. Relevance: phase-plane view of the free body.

## D. Intermediate-axis instability (orientation level)

20. M. S. Ashbaugh, C. C. Chicone, R. H. Cushman, "The twisting tennis racket",
    J. Dynam. Differential Equations 3(1), 67-85 (1991).
    Access: CITED-ONLY (via a secondary web page). Primary text still to be located.
21. L. Poinsot (1834): historical origin of the free-rotation description.
    Access: via encyclopedic secondary source only. Primary source not located.

## E. Research-gap notes (PRELIMINARY; nothing below is a claim of novelty)

Already known (from items above):
- Melnikov-type separatrix splitting for the perturbed Euler body is established for many
  perturbations: periodic torques, damping with internal parts, gravity, elliptic-orbit
  forcing, liquid-filled and gyrostat variants.
- Probabilistic separatrix crossing under slow parameter variation is analytically treated
  for slowly moving internal masses (item 14).
- The intermediate-axis flip is classical.

Not yet checked:
- Whether the literature contains a quantitative, systematic comparison between the Melnikov
  threshold and the measured fraction of initial conditions that actually change rotation
  basin as perturbation amplitude varies (item 6 may partly do this).
- How the time-periodic (splitting) regime connects to the slow (adiabatic) regime in
  one model, as the forcing frequency is varied.
- Which physically motivated spacecraft disturbances fall in which regime.

Candidate questions to test against further reading (NOT yet justified as gaps):
Q1. For one physically specified disturbance, how well does the Melnikov threshold predict the
    onset and extent of basin changes in full simulation?
Q2. Across forcing frequency, where does behaviour cross over from splitting-driven transitions
    to adiabatic-capture behaviour?

Evidence needed before claiming any contribution: full reading of items 6 and 14, plus a
second search for crossover-regime and basin-fraction studies.

## F. Update 2026-11-05: full read of item 14 (arXiv preprint)

- Model: Liouville equation dG/dt + (I^-1 G - f) x G = 0 with prescribed slowly varying
  inertia tensor I(tau) and a small internal-angular-momentum term eps*f(tau). Andoyer-Deprit
  variables (l, L) on the Deprit cylinder; H = H0 + eps*H1, with H1 = f . G.
- Unperturbed separatrices through the intermediate-axis equilibria split the cylinder into
  four domains D1 to D4. Area of D2 and D3 printed as S = 4 G arcsin k, with
  k^2 = (1/B - 1/A)/(1/C - 1/A) for A > B > C (to be re-derived independently).
- Action is approximately conserved; crossing time from S(tau*) = 2 pi I0.
- Capture probabilities: Theta = (1/2) dS/dtau, rho = f2 G. If Theta > 2 rho:
  P(D2) = (Theta + 2 rho)/(2 Theta), P(D3) = (Theta - 2 rho)/(2 Theta). Other cases use an
  integer k.
- Not treated in this paper: external time-periodic torques, damping, forcing frequency
  comparable to rotation rates, Melnikov analysis. (Statement about this paper only.)
- Planned use: reproduction target and validation benchmark for the numerical code
  (Monte Carlo capture fractions). NOT a novelty claim.
- Further references surfaced, all CITED-ONLY:
  M. Lara and S. Ferrer, arXiv:1101.0229 (Euler-Poinsot problem in new variables);
  Yu. A. Sadov, J. Appl. Math. Mech. 34(5), 922-925 (1970) (action-angle variables);
  P. Goldreich and A. Toomre, J. Geophys. Res. 74(10), 2555-2567 (1969);
  P. Goldreich and S. Peale, Astron. J. 71, 425-438 (1966);
  V. I. Arnold, Russ. Math. Surv. 18(6), 85-191 (1963);
  I. M. Lifshitz, A. A. Slutskin, V. M. Nabutovskii, Sov. Phys. Dokl. 6, 238-240 (1961);
  Borisov and Mamaev 2016 (item 18): time-varying inertia without internal motion.
- Gap status: unchanged; no gap established.

## G. Update 2026-11-24 (Stage 6 start): separatrix chaos and the separatrix map
Access levels as in the header. Search was general (not rigid-body specific); NOT exhaustive.

22. S. M. Soskin, R. Mannella, O. M. Yevtushenko, "Matching of separatrix map and resonant dynamics,
    with application to global chaos onset between separatrices", Phys. Rev. E 77, 036221 (2008).
    Access: ABSTRACT. Content: method matching the separatrix map with the resonance Hamiltonian;
    maximum chaotic-layer width in energy can be much larger than previously assumed.
23. S. M. Soskin and R. Mannella, "Maximal width of the separatrix chaotic layer", arXiv:0908.0459 (2009).
    Venue UNVERIFIED FIELD. Access: ABSTRACT and introduction. Content: for a weak time-periodic
    perturbation of a 1D Hamiltonian system, the layer width has sharp, universal peaks vs frequency from
    logarithmically small to moderate frequencies (nonlinear-resonance involvement); verified in simulations.
    Relevance: closest general theory to the frequency peaks in Project 01 (R4). MUST READ FULLY.
24. S. M. Soskin, R. Mannella, O. M. Yevtushenko, I. A. Khovanov, P. V. E. McClintock,
    "A new approach to the treatment of separatrix chaos and its applications", arXiv:0906.3444 (2009).
    Authors taken from a core.ac.uk record assumed to be the same document; venue UNVERIFIED FIELD.
    Access: ABSTRACT. Relevance: review-style account of the same approach.
25. S. M. Soskin, O. M. Yevtushenko, R. Mannella, "Drastic facilitation of the onset of global chaos in a
    periodically driven Hamiltonian system due to an extremum in the dependence of eigenfrequency on
    energy", arXiv:nlin/0206002; cited elsewhere as Phys. Rev. Lett. 90, 174101 (2003) (journal record not
    checked). Access: ABSTRACT. Relevance: peripheral (global chaos, not single separatrix).
26. I. I. Shevchenko, "On the maximum Lyapunov exponent of the motion in a chaotic layer",
    arXiv:1605.08623. Venue UNVERIFIED FIELD. Access: abstract and introduction.
    Relevance: Lyapunov exponent of the separatrix map; Stage 6 tool.
27. "Width of the chaotic layer: maxima due to marginal resonances", arXiv:1312.5564.
    Authors and venue UNVERIFIED FIELD. Access: excerpt. Relevance: maxima of layer width at marginal resonances.
28. "The width of a chaotic layer", arXiv:1312.7099. Authors and venue UNVERIFIED FIELD. Access: excerpt.
    Content: separatrix map accuracy is of the order of the perturbation amplitude.
29. CITED-ONLY (full citations not retrieved): Chirikov (1979) and Zaslavsky (1998 book) as the sources of the
    separatrix map and layer theory; Lichtenberg and Lieberman (textbook). Details unverified.

Notes:
- Known: weak time-periodic perturbation of a 1D Hamiltonian system with a separatrix gives a chaotic layer;
  the separatrix map (energy kick, phase advance ~ log of inverse energy offset) describes it.
- Difference: the rigid body with a body-fixed torque is not a 1D Hamiltonian system (|h| not conserved);
  the reduction to S is exact only at first order (and exactly trivial for an axis-2 torque).
- Not yet found: a rigid-body-specific treatment of resonant separatrix crossing under a body-fixed torque
  (absence NOT established; a targeted search is still needed).
- Candidate question Q3 (validation type): does a separatrix map built from verified ingredients predict
  the measured crossing fraction vs (Omega, eps, torque axis)? Q2 (crossover) is partly covered by the general theory.

## H. Update (Stage 7): rigid-body-specific search (3 queries, English, excerpt level; NOT exhaustive)

30. arXiv:astro-ph/9909220 (v6, Dec 2001), "Precession of a Freely Rotating Rigid ..." (title truncated in what was
    retrieved). Authors UNVERIFIED FIELD; venue UNVERIFIED FIELD. Access: excerpt.
    Content: separatrix crossing of the angular-velocity vector under slow dissipation plus occasional interactions
    (tidal) may give chaotic flipovers; mentions asteroid simulations. Qualitative; no resonance structure.
31. arXiv:1311.6750, "Spin-orbit coupling and chaotic rotation for coorbital bodies in quasi-circular orbits".
    Authors UNVERIFIED FIELD. Access: excerpt. Different system (spin-orbit); Poincare sections and a chaotic layer
    around the synchronisation separatrix. Methodological relevance only.
32. I. I. Shevchenko, "Marginal resonances and intermittent behaviour in the motion in the vicinity of a separatrix",
    arXiv:1605.08986. Venue UNVERIFIED FIELD. Access: excerpt. Relevance: marginal resonances at the layer border,
    intermittent bursts (possible link to the slow escape tail, untested).
33. "Melnikov-Arnold integrals and optimal normal forms", arXiv:2604.13840. Authors, venue UNVERIFIED FIELD.
    Access: excerpt. Content: separatrix map; for asymmetric perturbation (a != b) the separatrix algorithmic map.
34. "Analysis of the separatrix map in Hamiltonian systems", ScienceDirect record (URL contains pii 0167278995002200).
    Authors, journal, year UNVERIFIED FIELD. Access: ABSTRACT. Content: exact separatrix map; twist with logarithmic
    singularities; anti-integrable limit.
35. A. C. J. Luo and R. P. S. Han, "The resonance theory for stochastic layers in nonlinear dynamic systems",
    Chaos, Solitons and Fractals 12 (2001). Access: ABSTRACT (as listed on a ScienceDirect page). Not read.
36. "Generalized separatrix mapping in a system with more than two degrees of freedom", DOI 10.1103/q7pl-5lk3.
    Authors, journal UNVERIFIED FIELD (APS record). Access: ABSTRACT. 3D separatrix map; deviations from 2D
    expectations in a low-order-resonance regime.
37. "Analyzing the spatial motion of a rigid body subjected to constant body-fixed torques and gyrostatic moment"
    (PMC10914825). Authors, journal UNVERIFIED FIELD. Access: excerpt. Constant torques along minor and middle axes;
    separatrix surfaces. Different perturbation class; relevant to Project 04.
38. arXiv:2608.08886, "Estimation of Spacecraft Inertia Tensor Using Attitude-Only Data from Torque-Free Motion".
    Preprint, status UNKNOWN. Access: excerpt. Statement: separatrix period near the intermediate axis diverges
    as C |ln eps| + O(1) (agrees with the Project 01 Stage 4 result).
39. arXiv:1312.5560, "Lyapunov exponents in resonance multiplets". Authors UNVERIFIED FIELD. Access: excerpt.
    Separatrix algorithmic map for asymmetric perturbation.
(Also seen, not used: arXiv:2607.07731 on spectral taxonomy of quartic systems including torque-free rigid-body rotation.)

Status of the gap questions (2026-11):
- Q3 (does a separatrix map from verified ingredients predict crossing fractions?): ANSWERED for the tested cases
  (agreement 0.90-0.99, class cross-table 94.9%); this is a validation result, not a novelty claim.
- Q1, Q2: partly covered by general separatrix-chaos theory.
- NOT FOUND in this search: a rigid-body-specific quantitative treatment of resonant crossing under a body-fixed periodic
  torque with axis-dependent resonance families. Absence NOT established (3 English queries only; Russian-school and
  celestial-mechanics literature on satellite chaos not yet searched).
- Open question: relation between the constant-plus-alternating kick and the separatrix algorithmic map (untested).
