"""
Stage 3 figure: polhodes on the angular-momentum sphere, the separatrix, and the
'linger and flip' time series for an orbit started near the intermediate-axis saddle.

Run from the repository root:
    .venv/bin/python 01-separatrix-crossing/experiments/baseline/polhodes_figure.py
Output: 01-separatrix-crossing/results/figures/polhodes_baseline.png
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # file output only, no GUI needed
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from integrator import integrate  # noqa: E402
from model import RigidBody  # noqa: E402

BODY = RigidBody(1.0, 2.0, 3.0)
H0 = 1.0
OUT = ROOT / "results" / "figures" / "polhodes_baseline.png"
T_SEP = BODY.separatrix_energy(H0)
ABOVE = [0.30, 0.38, 0.46]      # energies above T_sep: orbits circle +/- e1
BELOW = [0.18, 0.21, 0.235]     # energies below T_sep: orbits circle +/- e3


def start_on_level(T):
    """A point on the sphere with kinetic energy T (in a coordinate plane)."""
    if T > T_SEP:  # start in the plane h3 = 0
        h1sq = (2 * T - H0**2 / BODY.I2) / (1 / BODY.I1 - 1 / BODY.I2)
        return np.array([np.sqrt(h1sq), np.sqrt(H0**2 - h1sq), 0.0])
    h2sq = (2 * T - H0**2 / BODY.I3) / (1 / BODY.I2 - 1 / BODY.I3)  # plane h1 = 0
    return np.array([0.0, np.sqrt(h2sq), np.sqrt(H0**2 - h2sq)])


def separatrix_circles():
    s = BODY.separatrix_slope()
    phi = np.linspace(0, 2 * np.pi, 600)
    circles = []
    for sign in (+1, -1):
        u = np.array([1.0, 0.0, sign * s])
        u /= np.linalg.norm(u)
        circles.append(H0 * (np.outer(np.sin(phi), u) + np.outer(np.cos(phi), [0.0, 1.0, 0.0])))
    return circles


def draw_sphere(ax, orbits, circles, elev, azim, title):
    u, v = np.mgrid[0:2 * np.pi:60j, 0:np.pi:30j]
    ax.plot_surface(H0 * np.cos(u) * np.sin(v), H0 * np.sin(u) * np.sin(v), H0 * np.cos(v),
                    color="0.85", alpha=0.07, linewidth=0, shade=False)
    for h, color in orbits:
        for sgn in (1, -1):  # h and -h are both solutions
            ax.plot(sgn * h[0], sgn * h[1], sgn * h[2], color=color, lw=0.9, alpha=0.9)
    for c in circles:
        ax.plot(c[:, 0], c[:, 1], c[:, 2], color="crimson", lw=2.4)
    for sgn in (1, -1):
        ax.scatter(*(sgn * np.array([1.0, 0, 0])), color="navy", s=35, marker="o", depthshade=False)
        ax.scatter(*(sgn * np.array([0, 0, 1.0])), color="darkgreen", s=35, marker="o", depthshade=False)
        ax.scatter(*(sgn * np.array([0, 1.0, 0])), color="crimson", s=70, marker="X", depthshade=False)
    ax.set_xlabel("h1"); ax.set_ylabel("h2"); ax.set_zlabel("h3")
    ax.set_xlim(-1.05, 1.05); ax.set_ylim(-1.05, 1.05); ax.set_zlim(-1.05, 1.05)
    ax.set_xticks([-1, 0, 1]); ax.set_yticks([-1, 0, 1]); ax.set_zticks([-1, 0, 1])
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=elev, azim=azim)
    ax.set_title(title, fontsize=10)


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    print(f"Body I = ({BODY.I1}, {BODY.I2}, {BODY.I3}), H = {H0}, T_sep = {T_SEP:.4f}")

    orbits = []
    print(f"\n{'T target':>9s} {'T start':>9s} {'max |T-T0|/T0':>14s} {'max ||h|-1|':>12s}")
    for T, color in [(T, "tab:blue") for T in ABOVE] + [(T, "tab:green") for T in BELOW]:
        h0 = start_on_level(T)
        _, h = integrate(BODY, h0, 120.0, rtol=1e-11, atol=1e-13, n_samples=6000)
        T_t = BODY.kinetic_energy(h)
        dT = np.max(np.abs(T_t - T_t[0]) / T_t[0])
        dH = np.max(np.abs(BODY.momentum_magnitude(h) - H0))
        print(f"{T:9.3f} {BODY.kinetic_energy(h0):9.4f} {dT:14.2e} {dH:12.2e}")
        orbits.append((h, color))

    circles = separatrix_circles()
    sep_err = max(np.max(np.abs(BODY.kinetic_energy(c.T) - T_SEP)) for c in circles)
    sep_norm = max(np.max(np.abs(BODY.momentum_magnitude(c.T) - H0)) for c in circles)
    print(f"\nSeparatrix circles: max |T - T_sep| = {sep_err:.2e}, max ||h| - H| = {sep_norm:.2e}")

    # Time series near the saddle
    v = np.array([1e-3, 1.0, 1e-3])
    h0 = H0 * v / np.linalg.norm(v)
    t, h = integrate(BODY, h0, 250.0, rtol=1e-12, atol=1e-14, n_samples=5001)
    sign_changes = np.where(np.diff(np.sign(h[1])) != 0)[0]
    flip_times = t[sign_changes]
    print(f"\nTime series: start T - T_sep = {BODY.kinetic_energy(h0) - T_SEP:.3e}, "
          f"1/lambda = {1 / BODY.saddle_growth_rate(H0):.2f}")
    print(f"h2 changes sign at t = {np.round(flip_times, 1).tolist()}")

    fig = plt.figure(figsize=(17, 5.2))
    ax1 = fig.add_subplot(1, 3, 1, projection="3d")
    draw_sphere(ax1, orbits, circles, elev=22, azim=35, title="Oblique view of the sphere |h| = H")
    ax2 = fig.add_subplot(1, 3, 2, projection="3d")
    draw_sphere(ax2, orbits, circles, elev=0, azim=-90,
                title="Looking along the h2 axis: four regions")
    ax3 = fig.add_subplot(1, 3, 3)
    for k, name in enumerate(("h1", "h2", "h3")):
        ax3.plot(t, h[k], lw=1.4, label=name)
    ax3.set_xlabel("time"); ax3.set_ylabel("angular momentum component (H = 1)")
    ax3.set_title("Start near the saddle: linger, flip, linger", fontsize=10)
    ax3.legend(loc="upper right"); ax3.grid(alpha=0.3)
    fig.suptitle("Torque-free asymmetric body, I = (1, 2, 3). Blue: orbits around the h1 axis. "
                 "Green: around the h3 axis. Red: separatrix and saddle points.", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT, dpi=150)
    print(f"\nSaved {OUT}")


if __name__ == "__main__":
    main()
