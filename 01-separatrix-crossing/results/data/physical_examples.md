Physical-unit examples (illustrative inertias; see the module docstring for the scaling and its limits).

### A: CubeSat-class inertia  (body 1: I = (0.01, 0.02, 0.03) kg m^2, spin 5.0 deg/s about the intermediate axis)
H = 0.001745 N m s; time scale T0 = J/H = 5.73 s; torque scale tau0 = H^2/J = 0.0003046 N m
saddle growth rate lambda = 0.05038 1/s (e-folding time 19.85 s); check against omega*sqrt(...) passes
  S0 = 2e-05: tilt of H from the intermediate axis at a linger = 0.36 deg; time between flips = 228.5 s
  S0 = 2e-04: tilt of H from the intermediate axis at a linger = 1.15 deg; time between flips = 182.8 s
  S0 = 2e-03: tilt of H from the intermediate axis at a linger = 3.63 deg; time between flips = 136.9 s
Reference S0 = 2e-04: flips every 182.8 s; the 1300-unit observation window = 2.07 h (about 40 flips)
    family   naive period   period at 0.91
c1 (axis 1)        182.8 s          200.9 s
a1 (axis 3)        365.6 s          401.7 s
c2 (axis 1)         91.4 s          100.4 s
a2 (axis 3)        121.9 s          133.9 s
c3 (axis 1)         60.9 s           67.0 s
a3 (axis 3)         73.1 s           80.3 s
Torque amplitude (N m) giving a first-order kick of kappa*S0 at the first resonance (frequency 0.91 of naive):
  c1, axis-1 torque: kappa = 0.1 -> 1.7e-09 N m;  kappa = 0.4 -> 6.78e-09 N m
  a1, axis-3 torque: kappa = 0.1 -> 2.17e-09 N m;  kappa = 0.4 -> 8.7e-09 N m

### B: 100 kg m^2 class  (body 1: I = (100.0, 200.0, 300.0) kg m^2, spin 6.0 deg/s about the intermediate axis)
H = 20.94 N m s; time scale T0 = J/H = 4.775 s; torque scale tau0 = H^2/J = 4.386 N m
saddle growth rate lambda = 0.06046 1/s (e-folding time 16.54 s); check against omega*sqrt(...) passes
  S0 = 2e-05: tilt of H from the intermediate axis at a linger = 0.36 deg; time between flips = 190.4 s
  S0 = 2e-04: tilt of H from the intermediate axis at a linger = 1.15 deg; time between flips = 152.3 s
  S0 = 2e-03: tilt of H from the intermediate axis at a linger = 3.63 deg; time between flips = 114.1 s
Reference S0 = 2e-04: flips every 152.3 s; the 1300-unit observation window = 103.5 min (about 40 flips)
    family   naive period   period at 0.91
c1 (axis 1)        152.3 s          167.4 s
a1 (axis 3)        304.6 s          334.8 s
c2 (axis 1)         76.2 s           83.7 s
a2 (axis 3)        101.5 s          111.6 s
c3 (axis 1)         50.8 s           55.8 s
a3 (axis 3)         60.9 s           67.0 s
Torque amplitude (N m) giving a first-order kick of kappa*S0 at the first resonance (frequency 0.91 of naive):
  c1, axis-1 torque: kappa = 0.1 -> 2.44e-05 N m;  kappa = 0.4 -> 9.77e-05 N m
  a1, axis-3 torque: kappa = 0.1 -> 3.13e-05 N m;  kappa = 0.4 -> 0.000125 N m

### C: second body, J = 500 kg m^2  (body 2: I = (500.0, 750.0, 2000.0) kg m^2, spin 0.5 deg/s about the intermediate axis)
H = 6.545 N m s; time scale T0 = J/H = 76.39 s; torque scale tau0 = H^2/J = 0.08567 N m
saddle growth rate lambda = 0.004878 1/s (e-folding time 205 s); check against omega*sqrt(...) passes
  S0 = 2e-05: tilt of H from the intermediate axis at a linger = 0.44 deg; time between flips = 40.7 min
  S0 = 2e-04: tilt of H from the intermediate axis at a linger = 1.40 deg; time between flips = 32.8 min
  S0 = 2e-03: tilt of H from the intermediate axis at a linger = 4.44 deg; time between flips = 24.9 min
Reference S0 = 2e-04: flips every 32.8 min; the 1300-unit observation window = 27.59 h (about 40 flips)
    family   naive period   period at 0.91
c1 (axis 1)       32.8 min         36.1 min
a1 (axis 3)       65.6 min         72.1 min
c2 (axis 1)       16.4 min         18.0 min
a2 (axis 3)       21.9 min         24.0 min
c3 (axis 1)       10.9 min         12.0 min
a3 (axis 3)       13.1 min         14.4 min
Torque amplitude (N m) giving a first-order kick of kappa*S0 at the first resonance (frequency 0.91 of naive):
  c1, axis-1 torque: kappa = 0.1 -> 6.01e-07 N m;  kappa = 0.4 -> 2.41e-06 N m
  a1, axis-3 torque: kappa = 0.1 -> 4.07e-07 N m;  kappa = 0.4 -> 1.63e-06 N m

Pointing error (body 1, S0 = 2e-4, MAP results of the beta scan; the full simulation was checked only at beta = 30 and 60 deg):
  torque nominally along axis 1, misaligned by beta towards axis 3; amplitude set so the larger first-order kick is 0.4 S0 at every frequency
  beta    max crossing fraction near a1 (Omega 0.08-0.10)    near c1 (0.17-0.19)   eps at a1  torque at a1 (N m)
     0                                               0.00                   0.66   1.650e-05            7.24e-05
    15                                               0.25                   0.66   1.479e-05            6.49e-05
    30                                               0.50                   0.59   1.429e-05            6.27e-05
