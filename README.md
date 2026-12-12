# One qubit of memory for estimating a coin's bias

**Author:** Anonymous. **Date:** 12 December 2026.
**Status:** AI-assisted research. The proofs were checked internally by independent exact computation and adversarial reading. Not peer reviewed. Not formalised in a proof assistant. No priority is claimed.
**Licences:** text CC0-1.0 (`LICENSE-TEXT.md`); code MIT (`LICENSE`).
**Version:** 0.1.0-candidate. **DOI:** [10.5281/zenodo.25136304](https://doi.org/10.5281/zenodo.25136304) (all versions: [10.5281/zenodo.25136303](https://doi.org/10.5281/zenodo.25136303)).

## What the paper shows

A device sees coin tosses one at a time and must keep a running estimate of the bias in a memory of fixed size, with the same update at every step and no clock. With `D` classical memory states the best worst-case long-run mean squared error is of order `1/D` (sharp constant `1/6`; `pi^2/64` under a uniform prior). If one binary component of the memory is a qubit, so that the total Hilbert dimension is still `D`, the error falls to order `1/D^2`, which matches a lower bound of `1/(12 D^2)` for every quantum memory of dimension `D`. At `D = 256` an explicit design is guaranteed to have at least 63.1% lower worst-case error than every classical machine with 256 states.

New in this version: explicit dephasing thresholds. A counter tuned for noiseless operation keeps a certified advantage only for dephasing `nu` below about `0.46 D^(-3/2)` per toss. A counter whose probe length is retuned to the noise keeps a certified advantage for all large `D` whenever `nu <= 9e-5` (the exact threshold of this certificate is about `9.37e-5`; to first order `3/32000`).

The comparison counts memory by Hilbert-space dimension. The qubit is used as one continuous quantity, so a classical device storing one exact real-valued quantity could imitate it; see Remark 1 and the Limitations section.

## Contents

| Path | What it is |
|---|---|
| `manuscript.pdf`, `manuscript.tex` | The paper (30 pages). Build: `tectonic manuscript.tex` from this folder. |
| `code/est_exact.py` | Symbolic response formulas under dephasing, generic drift identity, exact rational stationary laws (84 cases), full Bloch-vector stationary solve against the chain (90 cases), threshold table. Output `code/est_exact.txt`, `code/noise_threshold.csv`. |
| `code/retuned_check.py` | Symbolic check of the retuned counter's response with and without a preparation flag. |
| `code/retuned_threshold.py` | Full Bloch-vector check of the retuned counter (108 cases) and its certified thresholds. Output `code/retuned_threshold.txt`, `code/retuned_threshold.csv`. |
| `code/figures.py` | Draws `code/fig-risk.pdf` and `code/fig-threshold.pdf`; numbers in `code/figures.txt`. |
| `code/original-checks/` | The earlier test programs with their recorded outputs in `results/` and the CSV files they write. Some functions there test related material that is not part of this paper; they are kept unchanged. |

## Replay

Python 3.12 with numpy 2.3.5, scipy 1.17.0, sympy 1.14.0, mpmath 1.3.0 and matplotlib 3.10.7. Single-threaded; each script runs in under 10 seconds on a laptop.

```
uv run --no-project --python 3.12 --with numpy==2.3.5 --with sympy==1.14.0 --with mpmath==1.3.0 python3 code/est_exact.py
uv run --no-project --python 3.12 --with sympy==1.14.0 --with numpy==2.3.5 --with mpmath==1.3.0 python3 code/retuned_check.py
uv run --no-project --python 3.12 --with numpy==2.3.5 --with scipy==1.17.0 --with mpmath==1.3.0 python3 code/retuned_threshold.py
uv run --no-project --python 3.12 --with numpy==2.3.5 --with scipy==1.17.0 --with matplotlib==3.10.7 python3 code/figures.py
```

Each script overwrites its own output files next to itself. `SHA256SUMS` lists the files as released.

## Limits

Grid values do not certify continuum maxima. The multiscale constructions (Theorems 2 and 5) have astronomically large constants and are not evaluated numerically. Noise thresholds are values of a sufficient certificate found by floating-point bisection; exceeding them removes the guarantee but does not prove the advantage is lost.
