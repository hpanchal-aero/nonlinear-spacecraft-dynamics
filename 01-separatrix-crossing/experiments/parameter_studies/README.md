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
