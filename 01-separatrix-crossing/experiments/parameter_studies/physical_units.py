"""
Stage 7: physical-unit examples for the normalised results of Project 01.

Scaling (derivation in the comments below): physical inertia I_p = J I (I the normalised inertia of the body), angular
momentum H_p, time t_p = T0 t with T0 = J / H_p, torque tau_p = eps tau0 with tau0 = H_p^2 / J, frequency Omega_p = Omega / T0.
The spin is taken about the intermediate axis: H_p = I2_p * omega. The inertias below are ILLUSTRATIVE, not real missions.
Resonance positions: naive 2 pi m / T_half(S0) (axis 1, 'c' family) and pi (2m - 1) / T_half(S0) (axis 3, 'a' family); the first peak
of every sweep so far lay at 0.90-0.94 of the naive position, 0.91 is used for the 'observed' column.
Torque amplitudes give a first-order kick of kappa * S0 at the given frequency (closed-form kick; theory/perturbation_theory.md).

Usage (from the repository root):
    .venv/bin/python 01-separatrix-crossing/experiments/parameter_studies/physical_units.py
    .venv/bin/python ...physical_units.py --body 2 --J 500 --spin-deg-s 0.5 --name "my case"
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from bodies import BODY1, BODY2  # noqa: E402
from mixed_direction_study import eps_for_peak_kick  # noqa: E402
from separatrix_map import half_period, kick_amplitude  # noqa: E402

OBS_FACTOR = 0.91
EXAMPLES = [("A: CubeSat-class inertia", 1, 0.01, 5.0), ("B: 100 kg m^2 class", 1, 100.0, 6.0),
            ("C: second body, J = 500 kg m^2", 2, 500.0, 0.5)]


def fmt_time(s):
    return f"{s:.1f} s" if s < 600 else (f"{s / 60:.1f} min" if s < 7200 else f"{s / 3600:.2f} h")


def example(name, body_id, J, spin_deg_s, S0, lines):
    body = BODY1 if body_id == 1 else BODY2
    w = np.radians(spin_deg_s)
    I_p = J * np.array([body.I1, body.I2, body.I3])
    H = I_p[1] * w
    T0, tau0 = J / H, H**2 / J
    lam_n = body.saddle_growth_rate(1.0)
    lam_p = lam_n / T0
    lam_check = w * np.sqrt((I_p[2] - I_p[1]) * (I_p[1] - I_p[0]) / (I_p[0] * I_p[2]))
    assert abs(lam_p / lam_check - 1.0) < 1e-12, "scaling inconsistent"
    c3a = 1.0 / body.I1 - 1.0 / body.I2
    P = lines.append
    P(f"\n### {name}  (body {body_id}: I = {tuple(float(x) for x in np.round(I_p, 6))} kg m^2, spin {spin_deg_s} deg/s about the intermediate axis)")
    P(f"H = {H:.4g} N m s; time scale T0 = J/H = {T0:.4g} s; torque scale tau0 = H^2/J = {tau0:.4g} N m")
    P(f"saddle growth rate lambda = {lam_p:.4g} 1/s (e-folding time {1 / lam_p:.4g} s); check against omega*sqrt(...) passes")
    for S in (2e-5, 2e-4, 2e-3):
        th = half_period(body, 1.0, S) * T0
        tilt = np.degrees(np.arcsin(np.sqrt(S / c3a)))
        P(f"  S0 = {S:.0e}: tilt of H from the intermediate axis at a linger = {tilt:.2f} deg; time between flips = {fmt_time(th)}")
    Th_n = half_period(body, 1.0, S0)
    Th = Th_n * T0
    P(f"Reference S0 = {S0:.0e}: flips every {fmt_time(Th)}; the 1300-unit observation window = {fmt_time(1300 * T0)} (about 40 flips)")
    P(f"{'family':>10s} {'naive period':>14s} {'period at 0.91':>16s}")
    for m in (1, 2, 3):
        for fam, om_n in (("c%d (axis 1)" % m, 2 * np.pi * m / Th_n), ("a%d (axis 3)" % m, np.pi * (2 * m - 1) / Th_n)):
            P(f"{fam:>10s} {fmt_time(2 * np.pi * T0 / om_n):>14s} {fmt_time(2 * np.pi * T0 / (OBS_FACTOR * om_n)):>16s}")
    P("Torque amplitude (N m) giving a first-order kick of kappa*S0 at the first resonance (frequency 0.91 of naive):")
    for fam, ax, om_n in (("c1, axis-1 torque", 1, 2 * np.pi / Th_n), ("a1, axis-3 torque", 3, np.pi / Th_n)):
        K = abs(kick_amplitude(body, 1.0, ax, 1.0, OBS_FACTOR * om_n))
        vals = {k: k * S0 / K * tau0 for k in (0.1, 0.4)}
        P(f"  {fam}: kappa = 0.1 -> {vals[0.1]:.3g} N m;  kappa = 0.4 -> {vals[0.4]:.3g} N m")
    return body, T0, tau0


def pointing_error(T0, tau0, lines):
    f = ROOT / "results" / "data" / "mixed_direction_map_kick0.4_dT0.0001.csv"
    if not f.exists():
        return
    d = pd.read_csv(f)
    P = lines.append
    P("\nPointing error (body 1, S0 = 2e-4, MAP results of the beta scan; the full simulation was checked only at beta = 30 and 60 deg):")
    P("  torque nominally along axis 1, misaligned by beta towards axis 3; amplitude set so the larger first-order kick is 0.4 S0 at every frequency")
    P(f"{'beta':>6s} {'max crossing fraction near a1 (Omega 0.08-0.10)':>50s} {'near c1 (0.17-0.19)':>22s} {'eps at a1':>11s} {'torque at a1 (N m)':>19s}")
    for b in (0.0, 15.0, 30.0):
        s = d[np.isclose(d.beta_deg, b)]
        fa = s[(s.omega >= 0.08) & (s.omega <= 0.10)].crossing_fraction_map.max()
        fc = s[(s.omega >= 0.17) & (s.omega <= 0.19)].crossing_fraction_map.max()
        eps = eps_for_peak_kick(b, 0.09, 0.4, 1e-4)
        P(f"{b:6.0f} {fa:50.2f} {fc:22.2f} {eps:11.3e} {eps * tau0:19.3g}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--body", type=int, choices=(1, 2))
    p.add_argument("--J", type=float)
    p.add_argument("--spin-deg-s", type=float)
    p.add_argument("--name", default="custom")
    p.add_argument("--S0", type=float, default=2e-4)
    a = p.parse_args()
    lines = ["Physical-unit examples (illustrative inertias; see the module docstring for the scaling and its limits)."]
    exs = [(a.name, a.body, a.J, a.spin_deg_s)] if a.body else EXAMPLES
    last = None
    for name, bid, J, spin in exs:
        body, T0, tau0 = example(name, bid, J, spin, a.S0, lines)
        if bid == 1:
            last = (T0, tau0)
    if last and a.S0 == 2e-4:
        pointing_error(*last, lines)
    text = "\n".join(lines)
    print(text)
    if not a.body:
        (ROOT / "results" / "data" / "physical_examples.md").write_text(text + "\n")
        print(f"\nsaved {ROOT / 'results' / 'data' / 'physical_examples.md'}")


if __name__ == "__main__":
    main()
