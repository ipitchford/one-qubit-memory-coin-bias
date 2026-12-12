"""Independent checks for the one-qubit counter (estimation paper).

Written independently of the bundle's evidence scripts.
Run: uv run --no-project --python 3.12 --with sympy==1.14.0 --with numpy==2.3.5 python3 -I est_exact.py
"""
import sys
from fractions import Fraction as F
import numpy as np
import sympy as sp

out = []
def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.append(s)

# ---------------------------------------------------------------- 1. symbolic response
# Generic counter: stop prob g, continuation multiplier z_X = a + i*c*(X - j/K).
# True noise model: after every tick, dephase with prob nu (coherence * (1-nu) on average),
# including the tick that resets the qubit. Measured coherence after m continuations:
# (1-nu)^(m+1) zbar^m, zbar = a + i*c*(p - j/K) = a + i*(c/K)*x, x = K p - j.
x, nu, K = sp.symbols('x nu K', real=True)
def response(g, a, c, noisy_reset=True):
    zb = (1 - nu) * (a + sp.I * c / K * x)
    pref = (1 - nu) if noisy_reset else 1
    S = pref * g / (1 - (1 - g) * zb)
    return sp.simplify(sp.im(sp.expand_complex(S)))

def as_AB(mu):
    # write mu = A x/(x^2+B)
    num, den = sp.fraction(sp.together(mu))
    pden = sp.Poly(sp.expand(den), x)
    lead = pden.LC()
    A = sp.simplify(sp.expand(num) / x / lead)
    B = sp.simplify(pden.as_expr().coeff(x, 0) / lead)
    assert sp.simplify(pden.as_expr().coeff(x, 1)) == 0
    assert sp.simplify(mu - A * x / (x**2 + B)) == 0
    return sp.simplify(A), sp.simplify(B)

tunings = {
    'first':  (1 / (1 + K**2), 1 - 1 / (4 * K**2), 1 / (4 * K)),
    'second': (3 / (4 * K**2 + 3), 1 - 1 / (16 * K**2), 1 / (4 * K)),
}
AB = {}
for name, (g, a, c) in tunings.items():
    mu = response(g, a, c)
    A, B = as_AB(mu)
    AB[name] = (A, B)
    A0, B0 = A.subs(nu, 0), B.subs(nu, 0)
    say(f"[{name}] noisy (every-tick dephasing) A =", sp.factor(A), " B =", sp.factor(B))
    say(f"[{name}] ideal A, B =", sp.simplify(A0), sp.simplify(B0))
    # sensitivity model of the source (noise only on continuations): reset not dephased
    As, Bs = as_AB(response(g, a, c, noisy_reset=False))
    say(f"[{name}] continuation-only noise A =", sp.factor(As), " B =", sp.factor(Bs))
    assert sp.simplify(A - (1 - nu) * As) == 0 and sp.simplify(B - Bs) == 0

assert sp.simplify(AB['first'][0].subs(nu, 0) - 4) == 0 and sp.simplify(AB['first'][1].subs(nu, 0) - 25) == 0
assert sp.simplify(AB['second'][0].subs(nu, 0) - 3) == 0 and sp.simplify(AB['second'][1].subs(nu, 0) - sp.Rational(169, 16)) == 0

# generic drift identity for V = x^4 + (2B-2) x^2 with mu = A x/(x^2+B)
Asym, Bsym = sp.symbols('A B', positive=True)
mu = Asym * x / (x**2 + Bsym)
V = lambda y: y**4 + (2 * Bsym - 2) * y**2
drift = sp.simplify((1 + mu) / 2 * V(x - 1) + (1 - mu) / 2 * V(x + 1) - V(x))
assert sp.simplify(drift - (2 * Bsym - 1 - (4 * Asym - 6) * x**2)) == 0
say("generic drift identity E[dV|x] = 2B-1-(4A-6)x^2 : verified symbolically")

# ---------------------------------------------------------------- 2. exact stationary laws
def mu_exact(Kv, p, j, g, a, c, nuv=F(0)):
    xr = Kv * p - j
    zb_re = (1 - nuv) * a
    zb_im = (1 - nuv) * c * (p - F(j, Kv))
    # Im[(1-nu) g / (1-(1-g) zb)]
    dre = 1 - (1 - g) * zb_re
    dim = -(1 - g) * zb_im
    return (1 - nuv) * g * (-dim) / (dre**2 + dim**2)

def stationary_exact(Kv, p, which, nuv=F(0)):
    if which == 'first':
        g, a, c = F(1, 1 + Kv * Kv), 1 - F(1, 4 * Kv * Kv), F(1, 4 * Kv)
    else:
        g, a, c = F(3, 4 * Kv * Kv + 3), 1 - F(1, 16 * Kv * Kv), F(1, 4 * Kv)
    mus = [mu_exact(Kv, p, j, g, a, c, nuv) for j in range(Kv + 1)]
    w = [F(1)]
    for j in range(Kv):
        w.append(w[-1] * (1 + mus[j]) / (1 - mus[j + 1]))
    Z = sum(w)
    risk = sum(wj * (F(j, Kv) - p)**2 for j, wj in enumerate(w)) / Z
    return risk, mus

n_exact = 0
for which, bnd in [('first', lambda k: F(49, 10 * k * k)), ('second', lambda k: F(161, 48 * k * k))]:
    for Kv in [1, 2, 3, 5, 8, 13, 21]:
        for p in [F(0), F(1, 9), F(2, 7), F(1, 2), F(3, 5), F(1)]:
            r, mus = stationary_exact(Kv, p, which)
            A0, B0 = (4, 25) if which == 'first' else (3, F(169, 16))
            for j, m in enumerate(mus):
                xr = Kv * p - j
                assert m == A0 * xr / (xr * xr + B0)
            assert r <= bnd(Kv), (which, Kv, p)
            n_exact += 1
say(f"exact rational stationary laws and response formula: {n_exact} (tuning,K,p) cases, all within proved bound")

# ---------------------------------------------------------------- 3. full Bloch-vector solve, true noise model
def full_risk(Kv, p, which, nuv):
    """Linear stationary solve on (mass, X, Y, Z)-unnormalised coordinates per label.
    Tick: with prob g measure Y (outcome +-1 moves label, clipped), reset to |+>;
    else on sample X apply phase-rotation+dephasing with multiplier z_X.
    After the tick, dephase in Z basis with prob nu (scales X,Y by 1-nu)."""
    if which == 'first':
        g, a = 1 / (1 + Kv**2), 1 - 1 / (4 * Kv**2)
    else:
        g, a = 3 / (4 * Kv**2 + 3), 1 - 1 / (16 * Kv**2)
    n = Kv + 1
    M = np.zeros((4 * n, 4 * n))
    for j in range(n):
        h = 4 * j
        for X, pX in [(0, 1 - p), (1, p)]:
            b = (X - j / Kv) / (4 * Kv)
            # v -> z v with z = a + i b ; (Xc, Yc) = (Re v, Im v)
            blk = np.array([[1, 0, 0, 0], [0, a, -b, 0], [0, b, a, 0], [0, 0, 0, 1.0]])
            M[h:h + 4, h:h + 4] += pX * (1 - g) * blk
        for s in (-1, 1):
            t = 4 * min(Kv, max(0, j + s))
            # prob of outcome s is (m + s*Y)/2 ; resulting state |+>: (mass, X=mass, Y=0, Z=0)
            M[t, h] += g / 2; M[t, h + 2] += g * s / 2
            M[t + 1, h] += g / 2; M[t + 1, h + 2] += g * s / 2
    Dph = np.eye(4 * n)
    for j in range(n):
        Dph[4 * j + 1, 4 * j + 1] = Dph[4 * j + 2, 4 * j + 2] = 1 - nuv
    M = Dph @ M
    A = M - np.eye(4 * n)
    A[0, :] = 0; A[0, ::4] = 1
    y = np.zeros(4 * n); y[0] = 1
    rho = np.linalg.solve(A, y)
    res = np.abs(rho - M @ rho).sum()
    risk = rho[::4] @ ((np.arange(n) / Kv - p)**2)
    return risk, res

def chain_risk(Kv, p, which, nuv):
    A, B = AB[which]
    Af = float(A.subs({nu: nuv, K: Kv})); Bf = float(B.subs({nu: nuv, K: Kv}))
    xs = Kv * p - np.arange(Kv + 1)
    m = Af * xs / (xs**2 + Bf)
    lw = np.concatenate([[0], np.cumsum(np.log1p(m[:-1]) - np.log1p(-m[1:]))])
    w = np.exp(lw - lw.max()); w /= w.sum()
    return float(w @ (xs**2)) / Kv**2

maxdev = 0
for which in ('first', 'second'):
    for Kv in (7, 31, 63):
        for p in (0.0, 0.2, 0.5, 0.93, 1.0):
            for nuv in (0.0, 1e-4, 1e-2):
                r1, res = full_risk(Kv, p, which, nuv)
                r2 = chain_risk(Kv, p, which, nuv)
                maxdev = max(maxdev, abs(r1 - r2))
                assert res < 1e-10
say(f"full Bloch solve (true every-tick dephasing, no preparation flag) vs nearest-neighbour chain: max |risk diff| = {maxdev:.2e} over 90 cases")
assert maxdev < 1e-10

# ---------------------------------------------------------------- 4. certified noisy separation (extension)
def classical_lower(D):
    return 1 / (np.sqrt(6 * (D - 1)) + 3)**2

def bound_noisy(which, Kv, nuv):
    A, B = AB[which]
    Af = float(A.subs({nu: nuv, K: Kv})); Bf = float(B.subs({nu: nuv, K: Kv}))
    if 4 * Af - 6 <= 0:
        return np.inf
    return (2 * Bf - 1) / ((4 * Af - 6) * Kv**2)

def nu_star(which, Kv):
    D = 2 * (Kv + 1)
    target = classical_lower(D)
    if bound_noisy(which, Kv, 0.0) >= target:
        return 0.0
    lo, hi = 0.0, 0.5
    for _ in range(200):
        mid = (lo + hi) / 2
        (lo, hi) = (mid, hi) if bound_noisy(which, Kv, mid) < target else (lo, mid)
    return lo

def grid_max(which, Kv, nuv, count=1025):
    return max(chain_risk(Kv, p, which, nuv) for p in np.linspace(0, 1, count))

say("D, K, classical_lower, best ideal bound, nu*_first, nu*_second, nu*_second*D^2")
rows = []
for D in (64, 128, 256, 512, 1024, 2048, 4096, 8192):
    Kv = D // 2 - 1
    cl = classical_lower(D)
    b1, b2 = bound_noisy('first', Kv, 0), bound_noisy('second', Kv, 0)
    n1, n2 = nu_star('first', Kv), nu_star('second', Kv)
    rows.append((D, Kv, cl, min(b1, b2), n1, n2))
    say(f"{D}, {Kv}, {cl:.9f}, {min(b1,b2):.9f}, {n1:.3e}, {n2:.3e}, {n2*D*D:.3f}")

# empirical crossover from the grid maximum (not certified)
say("empirical crossover (grid max of second tuning on 257 biases vs classical lower bound):")
emp = []
for D in (128, 256, 512, 1024):
    Kv = D // 2 - 1
    cl = classical_lower(D)
    lo, hi = 0.0, 0.01
    for _ in range(40):
        mid = (lo + hi) / 2
        (lo, hi) = (mid, hi) if grid_max('second', Kv, mid, 257) < cl else (lo, mid)
    emp.append((D, lo))
    say(f"  D={D}: nu_emp ~ {lo:.3e}  (nu_emp*D^2 = {lo*D*D:.2f})")

# table numbers
for D, Kv in ((128, 63), (256, 127)):
    say(f"D={D}: classical lower {classical_lower(D):.9f}; first {49/(10*Kv*Kv):.9f}; second {161/(48*Kv*Kv):.9f}; "
        f"reduction(second) {100*(1-161/(48*Kv*Kv)/classical_lower(D)):.2f}%")
say(f"1/(9D+3) at D=256: {1/(9*256+3):.9f}")

import csv, pathlib
here = pathlib.Path(__file__).parent
with open(here / 'noise_threshold.csv', 'w', newline='') as f:
    wtr = csv.writer(f)
    wtr.writerow(['D', 'K', 'classical_lower', 'ideal_upper_best', 'nu_star_first', 'nu_star_second'])
    for r in rows: wtr.writerow([r[0], r[1], f"{r[2]:.12g}", f"{r[3]:.12g}", f"{r[4]:.6e}", f"{r[5]:.6e}"])
with open(here / 'est_exact.txt', 'w') as f:
    f.write("\n".join(out) + "\n")
say("ALL CHECKS PASSED")
