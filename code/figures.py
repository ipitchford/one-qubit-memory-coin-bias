"""Figures for the estimation paper, computed directly from the nearest-neighbour stationary law.

Run: uv run --no-project --python 3.12 --with numpy==2.3.5 --with matplotlib==3.10.7 --with scipy==1.17.0 python3 -I figures.py
Writes fig-risk.pdf, fig-threshold.pdf and figures.txt next to this file.
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

here = pathlib.Path(__file__).parent
plt.rcParams.update({"font.family": "serif", "font.size": 9, "pdf.fonttype": 42,
                     "svg.hashsalt": "0", "path.simplify": False})
md = {"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None}

def AB(which, K, nu):
    if which == "first":
        return 4.0, ((5 + (4 * K * K - 1) * nu) / (1 - nu))**2
    return 3.0, (16 * K * K * nu - nu + 13)**2 / (16 * (1 - nu)**2)

def risk_curve(which, K, nu, ps):
    A, B = AB(which, K, nu)
    xs = K * ps[:, None] - np.arange(K + 1)[None, :]
    m = A * xs / (xs**2 + B)
    lw = np.concatenate([np.zeros((len(ps), 1)),
                         np.cumsum(np.log1p(m[:, :-1]) - np.log1p(-m[:, 1:]), axis=1)], axis=1)
    lw -= lw.max(axis=1, keepdims=True)
    w = np.exp(lw); w /= w.sum(axis=1, keepdims=True)
    return (w * xs**2).sum(axis=1) / K**2

def bound(which, K, nu):
    A, B = AB(which, K, nu)
    return (2 * B - 1) / ((4 * A - 6) * K * K)

def classical_lower(D):
    return 1 / (np.sqrt(6 * (D - 1)) + 3)**2

log = []
Ds = np.array([16, 32, 64, 128, 256, 512, 1024, 2048, 4096])
ps = np.linspace(0, 1, 1025)
ideal = {w: [risk_curve(w, D // 2 - 1, 0.0, ps).max() for D in Ds] for w in ("first", "second")}
noisy = [risk_curve("second", D // 2 - 1, 1e-5, ps).max() for D in Ds]
for i, D in enumerate(Ds):
    log.append(f"D={D} grid-max first={ideal['first'][i]:.6e} second={ideal['second'][i]:.6e} "
               f"second(nu=1e-5)={noisy[i]:.6e} classical_lower={classical_lower(D):.6e}")

fig, ax = plt.subplots(figsize=(5.6, 3.4))
Dc = np.geomspace(16, 4096, 200)
ax.loglog(Dc, 1 / (4 * (Dc - 1)), color="#9B4028", lw=1.2, label="classical: simple counter (upper bound)")
ax.loglog(Dc, classical_lower(Dc), color="#9B4028", lw=1.2, ls="--", label="classical: best possible (lower bound)")
ax.loglog(Ds, ideal["second"], "o-", color="#09625A", ms=3.5, lw=1.4, label="one qubit + counter, ideal")
ax.loglog(Ds, noisy, "s-", color="#663F83", ms=3.2, lw=1.2, label=r"one qubit + counter, dephasing $\nu=10^{-5}$ per tick")
ax.loglog(Dc, 1 / (12 * Dc**2), color="#09625A", lw=1.0, ls=":", label="any quantum memory: lower bound")
ax.set_xlabel("total memory dimension $D$ (classical labels $\\times$ qubit levels)")
ax.set_ylabel("worst-case long-run mean squared error")
ax.set_xticks(Ds); ax.set_xticklabels([str(d) for d in Ds])
ax.grid(True, which="major", color="#DDDDDD", lw=0.5)
ax.legend(fontsize=7, frameon=False, loc="lower left")
fig.tight_layout()
fig.savefig(here / "fig-risk.pdf", metadata=md)

# threshold figure
from scipy.optimize import minimize_scalar
Dt = np.array([2**k for k in range(7, 21)])
def nu_star(which, K):
    D = 2 * (K + 1); t = classical_lower(D)
    if bound(which, K, 0.0) >= t: return np.nan
    lo, hi = 0.0, 0.5
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if bound(which, K, mid) < t else (lo, mid)
    return lo
def bound_retuned(K, h, nu):
    s = K * h; A = 4 * s; B = s * s * ((5 + (4 / h**2 - 1) * nu) / (1 - nu))**2
    return np.inf if 4 * A - 6 <= 0 else (2 * B - 1) / ((4 * A - 6) * K * K)
def nu_star_retuned(D):
    K = D // 2 - 1; t = classical_lower(D)
    def best(nu):
        r = minimize_scalar(lambda lh: bound_retuned(K, np.exp(lh), nu), bounds=(np.log(1 / K), 0.0),
                            method="bounded", options={"xatol": 1e-10})
        return min(r.fun, bound_retuned(K, 1 / K, nu))
    if best(0.0) >= t: return np.nan
    lo, hi = 0.0, 0.5
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if best(mid) < t else (lo, mid)
    return lo
ns1 = [nu_star("first", D // 2 - 1) for D in Dt]
ns2 = [nu_star("second", D // 2 - 1) for D in Dt]
nsr = [nu_star_retuned(D) for D in Dt]
for D, a, b, c in zip(Dt, ns1, ns2, nsr):
    log.append(f"threshold D={D} fixed: first={a:.4e} second={b:.4e}; retuned={c:.4e}")
fig, ax = plt.subplots(figsize=(5.6, 3.1))
best = np.fmax(np.array(ns1), np.array(ns2))
ax.fill_between(Dt, 1e-9, nsr, color="#09625A", alpha=0.12, lw=0)
ax.loglog(Dt, nsr, "o-", color="#09625A", ms=3.2, lw=1.4, label=r"retuned counter (Proposition 2): $\nu^*(D)\to 9.37\times10^{-5}$")
ax.loglog(Dt, best, "s-", color="#9B4028", ms=3.0, lw=1.2, label=r"fixed counter (Proposition 1): $\nu^*(D)\approx 0.46\,D^{-3/2}$")
ax.axhline(9.372e-5, color="#666666", lw=0.8, ls="--")
ax.text(260, 3.5e-9, "below a curve: the qubit counter provably beats\nevery classical machine of the same dimension", fontsize=7.2, color="#09625A")
ax.set_ylim(1e-9, 1e-3)
ax.set_xlabel("total memory dimension $D$")
ax.set_ylabel(r"dephasing probability per sample $\nu$")
ax.grid(True, which="major", color="#DDDDDD", lw=0.5)
ax.legend(fontsize=7, frameon=False, loc="upper right")
fig.tight_layout()
fig.savefig(here / "fig-threshold.pdf", metadata=md)
(here / "figures.txt").write_text("\n".join(log) + "\n")
print("\n".join(log))
