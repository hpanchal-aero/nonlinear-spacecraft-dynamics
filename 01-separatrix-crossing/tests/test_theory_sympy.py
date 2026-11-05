"""
Symbolic and high-precision verification (check V1) of the Project 01 governing
equations in theory/governing_equations.md.

Run from the repository root:
    .venv/bin/python -m pytest -s -v 01-separatrix-crossing/tests/test_theory_sympy.py

Inertias are parametrised as I1 = p, I2 = p + q, I3 = p + q + r with p, q, r > 0,
which enforces I1 < I2 < I3 exactly (so we never test an invalid body).
"""
import sympy as sp

p, q, r, H, t, mu = sp.symbols("p q r H t mu", positive=True)
h1, h2, h3 = sp.symbols("h1 h2 h3", real=True)
w1, w2, w3 = sp.symbols("w1 w2 w3", real=True)

I1, I2, I3 = p, p + q, p + q + r

# Quantities defined in governing_equations.md
a = (I3 - I2) * I1
b = (I2 - I1) * I3
lam = H * sp.sqrt((I3 - I2) * (I2 - I1) / (I1 * I3)) / I2   # growth rate at the saddle
s2 = b / a                                                  # s**2, separatrix slope squared

T_energy = h1**2 / (2 * I1) + h2**2 / (2 * I2) + h3**2 / (2 * I3)  # kinetic energy
H_sq = h1**2 + h2**2 + h3**2                                       # |angular momentum|^2

# Parameter sets (p, q, r) -> inertias (1,2,3), (1,3,5), (2,5,11), (1,3/2,7)
PARAM_SETS = [
    {p: 1, q: 1, r: 1, H: 1},
    {p: 1, q: 2, r: 2, H: sp.Rational(5, 2)},
    {p: 2, q: 3, r: 6, H: 1},
    {p: 1, q: sp.Rational(1, 2), r: 5, H: 2},
]
TIMES = [0, sp.Rational(3, 10), sp.Rational(-17, 10), sp.Rational(42, 10)]
TOL = sp.Float("1e-20")


def rhs_h(x1, x2, x3):
    """Right-hand side of the h-form equations: d(h)/dt as a function of h."""
    return sp.Matrix([
        (1 / I3 - 1 / I2) * x2 * x3,
        (1 / I1 - 1 / I3) * x3 * x1,
        (1 / I2 - 1 / I1) * x1 * x2,
    ])


def test_euler_form_equals_h_form():
    euler = sp.Matrix([
        (I2 - I3) * w2 * w3,
        (I3 - I1) * w3 * w1,
        (I1 - I2) * w1 * w2,
    ])  # equals I_i * d(w_i)/dt
    h_form = rhs_h(I1 * w1, I2 * w2, I3 * w3)  # equals d(h_i)/dt with h_i = I_i w_i
    diff = (euler - h_form).applyfunc(sp.simplify)
    assert diff == sp.zeros(3, 1)
    print("\nPASS: Euler form and h-form are identical")


def test_invariants_are_conserved():
    f = rhs_h(h1, h2, h3)
    dH = sp.simplify(sum(sp.diff(H_sq, v) * fi for v, fi in zip((h1, h2, h3), f)))
    dT = sp.simplify(sum(sp.diff(T_energy, v) * fi for v, fi in zip((h1, h2, h3), f)))
    assert dH == 0 and dT == 0
    print("\nPASS: d(H^2)/dt = 0 and dT/dt = 0 exactly")


def test_equilibria_and_linear_stability():
    f = rhs_h(h1, h2, h3)
    J = f.jacobian([h1, h2, h3])  # linearisation (Jacobian matrix)
    axis_sq = {  # square of the eigenvalue pair: mu^2 = axis_sq
        1: (I3 - I1) * (I1 - I2) / (I2 * I3) * (H / I1) ** 2,
        2: H**2 * (I3 - I2) * (I2 - I1) / (I1 * I2**2 * I3),
        3: (I2 - I3) * (I3 - I1) / (I1 * I2) * (H / I3) ** 2,
    }
    assert sp.simplify(lam**2 - axis_sq[2]) == 0
    for k in (1, 2, 3):
        for sign in (1, -1):
            point = {h1: 0, h2: 0, h3: 0}
            point[(h1, h2, h3)[k - 1]] = sign * H
            assert sp.simplify(f.subs(point)) == sp.zeros(3, 1)  # is an equilibrium
            # Characteristic polynomial det(mu*I - J), built with our own symbol mu
            cp = sp.expand((mu * sp.eye(3) - J.subs(point)).det())
            expected = sp.expand(mu**3 - axis_sq[k] * mu)
            assert sp.simplify(cp - expected) == 0
    # signs of mu^2: axes 1 and 3 negative (oscillatory), axis 2 positive (saddle)
    for params in PARAM_SETS:
        v1, v2, v3 = (sp.N(axis_sq[k].subs(params), 20) for k in (1, 2, 3))
        assert v1 < 0 and v2 > 0 and v3 < 0
    print("\nPASS: linearisation at all six equilibria matches Section 5 "
          "(axes 1, 3 oscillatory; axis 2 saddle with rate lambda)")


def test_separatrix_planes_lie_on_T_sep():
    sub = {h3: sp.sqrt(s2) * h1}
    lhs = T_energy.subs(sub)
    rhs = (h1**2 + h2**2 + s2 * h1**2) / (2 * I2)  # H^2/(2 I2) with H^2 on the plane
    assert sp.simplify(lhs - rhs) == 0
    print("\nPASS: the planes h3 = +/- s h1 lie exactly on T = H^2/(2 I2)")


def test_heteroclinic_solution():
    sech = 1 / sp.cosh(lam * t)
    tanh = sp.tanh(lam * t)
    # (sign h1, sign h3, sign h2): four arcs; sign(h2 change) = sign(h1*h3)
    arcs = [(1, 1, 1), (-1, -1, 1), (1, -1, -1), (-1, 1, -1)]
    for s1, s3, s2sign in arcs:
        hh1 = s1 * H * sp.sqrt(a / (a + b)) * sech
        hh2 = s2sign * H * tanh
        hh3 = s3 * H * sp.sqrt(b / (a + b)) * sech
        res = sp.Matrix([sp.diff(hh1, t), sp.diff(hh2, t), sp.diff(hh3, t)]) - rhs_h(hh1, hh2, hh3)
        # invariants on the arc: H^2 and T = H^2/(2 I2)
        inv = sp.Matrix([
            (hh1**2 + hh2**2 + hh3**2) - H**2,
            T_energy.subs({h1: hh1, h2: hh2, h3: hh3}) - H**2 / (2 * I2),
        ])
        worst = sp.Float(0)
        for params in PARAM_SETS:
            for tv in TIMES:
                vals = dict(params)
                vals[t] = tv
                for expr in list(res) + list(inv):
                    worst = max(worst, abs(sp.N(expr.subs(vals), 30)))
        assert worst < TOL, f"arc {(s1, s3, s2sign)}: residual {worst}"
        print(f"\nPASS: heteroclinic arc (sign h1, sign h3, sign h2)=({s1},{s3},{s2sign}): "
              f"max residual {sp.N(worst, 3)} over {len(PARAM_SETS)} inertia sets x {len(TIMES)} times")
    # Exact symbolic attempt at the baseline set (informational only; never fails the test)
    try:
        base = PARAM_SETS[0]
        hh1 = H * sp.sqrt(a / (a + b)) * sech
        hh2 = H * tanh
        hh3 = H * sp.sqrt(b / (a + b)) * sech
        res = sp.Matrix([sp.diff(hh1, t), sp.diff(hh2, t), sp.diff(hh3, t)]) - rhs_h(hh1, hh2, hh3)
        exact = res.subs(base).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))
        if exact == sp.zeros(3, 1):
            print("INFO: exact symbolic residual at the baseline set is identically zero")
        else:
            print("INFO: exact symbolic simplification inconclusive; numeric check above is the evidence")
    except Exception as err:  # noqa: BLE001
        print(f"INFO: exact symbolic attempt skipped ({type(err).__name__}); numeric check is the evidence")


def test_lune_areas_and_literature_consistency():
    for params in PARAM_SETS:
        s = sp.sqrt(s2.subs(params))
        total = 2 * (4 * sp.atan(s) + 4 * sp.atan(1 / s))
        assert abs(sp.N(total - 4 * sp.pi, 30)) < TOL
        # Bao and Neishtadt Eq. (9) k^2 with A=I3, B=I2, C=I1
        k2 = (1 / I2 - 1 / I3) / (1 / I1 - 1 / I3)
        sin2 = sp.sin(sp.atan(1 / s)) ** 2
        assert abs(sp.N((k2 - sin2).subs(params), 30)) < TOL
    print("\nPASS: lune solid angles sum to 4 pi; B-N k^2 = sin^2(atan(1/s)) for all sets")


def test_baseline_values():
    base = {p: 1, q: 1, r: 1, H: 1}
    vals = {
        "a": a.subs(base), "b": b.subs(base), "a+b": (a + b).subs(base),
        "s": sp.sqrt(s2.subs(base)), "lambda": sp.simplify(lam.subs(base)),
        "lune area around +/-e1": sp.simplify(4 * sp.atan(sp.sqrt(s2.subs(base)))),
        "lune area around +/-e3": sp.simplify(4 * sp.atan(1 / sp.sqrt(s2.subs(base)))),
        "k": sp.sqrt(((1 / I2 - 1 / I3) / (1 / I1 - 1 / I3)).subs(base)),
    }
    expected = {
        "a": 1, "b": 3, "a+b": 4, "s": sp.sqrt(3), "lambda": 1 / (2 * sp.sqrt(3)),
        "lune area around +/-e1": 4 * sp.pi / 3, "lune area around +/-e3": 2 * sp.pi / 3,
        "k": sp.Rational(1, 2),
    }
    print("\nBaseline I=(1,2,3), H=1:")
    for key in vals:
        assert sp.simplify(vals[key] - expected[key]) == 0, key
        print(f"  {key:>24s} = {vals[key]}  (= {sp.N(vals[key], 12)})")
    print("PASS: baseline values match Section 8")
