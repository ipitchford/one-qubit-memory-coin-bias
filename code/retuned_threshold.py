"""Retuned counter (stop prob h^2/(1+h^2), multiplier 1-h^2/4 + i h (X-j/K)/4) under every-tick
dephasing with probability nu, no preparation flag.  Checks the response formula against a full
Bloch-vector solve and computes the certified noise threshold, optimising h >= 1/K.
Run: uv run --no-project --python 3.12 --with numpy==2.3.5 --with scipy==1.17.0 python3 -I retuned_threshold.py"""
import numpy as np, csv, pathlib
from scipy.optimize import minimize_scalar
here = pathlib.Path(__file__).parent
def AB(K, h, nu):
    s = K * h
    return 4 * s, s * s * ((5 + (4 / h**2 - 1) * nu) / (1 - nu))**2
def bound(K, h, nu):
    A, B = AB(K, h, nu)
    return np.inf if 4 * A - 6 <= 0 else (2 * B - 1) / ((4 * A - 6) * K * K)
def classical_lower(D): return 1 / (np.sqrt(6 * (D - 1)) + 3)**2
def full_risk(K, p, h, nu):
    g, a = h * h / (1 + h * h), 1 - h * h / 4
    n = K + 1; M = np.zeros((4 * n, 4 * n))
    for j in range(n):
        q = 4 * j
        for X, pX in ((0, 1 - p), (1, p)):
            b = h * (X - j / K) / 4
            M[q:q+4, q:q+4] += pX * (1 - g) * np.array([[1,0,0,0],[0,a,-b,0],[0,b,a,0],[0,0,0,1.]])
        for sg in (-1, 1):
            t = 4 * min(K, max(0, j + sg))
            M[t, q] += g/2; M[t, q+2] += g*sg/2; M[t+1, q] += g/2; M[t+1, q+2] += g*sg/2
    Dp = np.eye(4*n)
    for j in range(n): Dp[4*j+1,4*j+1] = Dp[4*j+2,4*j+2] = 1 - nu
    M = Dp @ M; A = M - np.eye(4*n); A[0] = 0; A[0, ::4] = 1
    y = np.zeros(4*n); y[0] = 1; rho = np.linalg.solve(A, y)
    return rho[::4] @ ((np.arange(n)/K - p)**2)
def chain_risk(K, p, h, nu):
    A, B = AB(K, h, nu); xs = K*p - np.arange(K+1); m = A*xs/(xs**2+B)
    lw = np.concatenate([[0], np.cumsum(np.log1p(m[:-1]) - np.log1p(-m[1:]))]); w = np.exp(lw-lw.max()); w /= w.sum()
    return float(w @ xs**2) / K**2
dev = 0; viol = 0
for K in (15, 40, 63):
    for h in (1/K, 0.05, 0.2):
        for nu in (1e-4, 1e-3, 0.05):
            for p in (0, .3, .5, 1):
                r1 = full_risk(K, p, h, nu); r2 = chain_risk(K, p, h, nu); dev = max(dev, abs(r1-r2))
                if max(r1, r2) > bound(K, h, nu) * (1 + 1e-12): viol += 1
print(f"retuned family: full Bloch vs chain max diff {dev:.2e} over 108 cases; bound violations {viol}")
assert dev < 1e-10 and viol == 0
def best_bound(K, nu):
    r = minimize_scalar(lambda lh: bound(K, np.exp(lh), nu), bounds=(np.log(1/K), np.log(1.0)), method='bounded', options={'xatol':1e-10})
    return min(r.fun, bound(K, 1/K, nu)), np.exp(r.x)
def nu_star(D):
    K = D//2 - 1; t = classical_lower(D)
    if best_bound(K, 0)[0] >= t: return 0.0
    lo, hi = 0.0, 0.5
    for _ in range(80):
        mid = (lo+hi)/2; lo, hi = (mid, hi) if best_bound(K, mid)[0] < t else (lo, mid)
    return lo
rows = []
for k in range(7, 27, 1):
    D = 2**k; ns = nu_star(D); rows.append((D, ns)); print(f"D=2^{k}: certified nu* (h optimised) = {ns:.4e}")
# asymptotic: K*risk -> sqrt(nu) * min_c c(5+4/c^2)^2/8 (to first order in nu); classical K*lower -> 1/12
c = np.sqrt(12/5); f = c*(5+4/c**2)**2
print(f"min_c c(5+4/c^2)^2 = {f:.4f} at c = {c:.4f}; first-order asymptotic threshold sqrt(nu) < 8/(12 f) -> nu < {(8/(12*f))**2:.4e}")
for nu in (1e-6, 1e-5, 3e-5):
    print(f"nu={nu:g}: asymptotic risk ratio hybrid/classical-lower ~ {12*f*np.sqrt(nu)/8:.3f}")
with open(here/'retuned_threshold.csv','w',newline='') as fh:
    w = csv.writer(fh); w.writerow(['D','nu_star_retuned_certified']); [w.writerow([D, f"{ns:.6e}"]) for D, ns in rows]
