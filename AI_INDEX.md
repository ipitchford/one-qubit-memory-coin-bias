# AI index: one qubit of memory for estimating a coin's bias

This index tells an automated reader where each claim lives and how it was checked. Everything here is AI-assisted research by an anonymous author, internally checked, not peer reviewed and not formalised in a proof assistant.

## Release

- Version 0.1.0-candidate, 2026-12-12. DOI [10.5281/zenodo.25136304](https://doi.org/10.5281/zenodo.25136304) (all versions: [10.5281/zenodo.25136303](https://doi.org/10.5281/zenodo.25136303)). Repository https://github.com/ipitchford/one-qubit-memory-coin-bias. Page https://evidencepress.org/releases/one-qubit-memory-coin-bias/
- Citation metadata: [CITATION.cff](CITATION.cff). Prior-art, limitation and extension records: [RESEARCH_GATES.json](RESEARCH_GATES.json). Release replay: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md); environment: [ENVIRONMENT.txt](ENVIRONMENT.txt); continuous integration: [.github/workflows/verify.yml](.github/workflows/verify.yml); deposit metadata: [.zenodo.json](.zenodo.json).
- Licences: text, figures and data CC0-1.0 ([LICENSE-TEXT.md](LICENSE-TEXT.md)); code MIT ([LICENSE](LICENSE)). Readable overview: [README.md](README.md). File digests: [SHA256SUMS](SHA256SUMS).

## Claims and where they are proved

| Claim | Location in [manuscript.pdf](manuscript.pdf) | Check |
|---|---|---|
| Theorem 1: classical optimum Theta(1/D) with bounds 1/(9D+3), 1/(sqrt(6(D-1))+3)^2 and 1/(4(D-1)); quantum lower bound 1/(12D^2); one-qubit counter upper bounds 49/(10K^2) and 161/(48K^2) | Sections 1-3, 11 | Exact rational stationary laws, 84 cases, in [code/est_exact.py](code/est_exact.py) with output [code/est_exact.txt](code/est_exact.txt) |
| Remark 1: the qubit acts as one continuous quantity; comparison is by Hilbert dimension | Section 2 | Argument only |
| Theorem 2: optimal error Theta(D^-2 + t^-1) at every sample size | Section 4 | Proof; 1,188 promotion cases and 10,404 probe identities in [code/original-checks/check_limits.py](code/original-checks/check_limits.py) |
| Drift bound under every-tick dephasing, R <= (2B-1)/((4A-6)K^2) | Section 5, equation (1) | Symbolic and full Bloch-vector checks in [code/est_exact.py](code/est_exact.py) (90 cases) |
| Proposition 1: noiseless tuning keeps a certified advantage only for nu below about 0.456 D^(-3/2) | Section 5 | Thresholds in [code/noise_threshold.csv](code/noise_threshold.csv) |
| Proposition 2: retuned counter has a certified advantage for all large D when nu <= 9e-5 | Section 5 | [code/retuned_check.py](code/retuned_check.py), [code/retuned_threshold.py](code/retuned_threshold.py), output [code/retuned_threshold.txt](code/retuned_threshold.txt) |
| Proposition 3: classical constants 1/6 (worst case) and pi^2/64 (uniform prior) | Section 6 | Smooth-design checks in [code/original-checks/check_extensions.py](code/original-checks/check_extensions.py) |
| Theorem 3: classical 1/D barrier on any positive fraction of a time window | Section 7 | Proof; enumeration of 745 tables at T=6 in [code/original-checks/check_limits.py](code/original-checks/check_limits.py) |
| Proposition 4: lower bound 1/(12+24(6D+1)/nu) with a dephasing qubit | Section 8 | Proof; event chain against the full noisy channel (40 cases) in [code/original-checks/check_limits.py](code/original-checks/check_limits.py); full 512-coordinate solve in [code/original-checks/channel_checks.py](code/original-checks/channel_checks.py) |
| Theorem 4: order D^-2 + sqrt(nu)/D with re-preparation on transfers | Section 9 | Proof only |
| Theorem 5: order D^-2 + sqrt(nu)/D + T^-1 on time windows | Section 10 | Proof only |

## Figures

- [code/fig-risk.pdf](code/fig-risk.pdf): worst-case error against memory dimension, classical and quantum, with and without dephasing.
- [code/fig-threshold.pdf](code/fig-threshold.pdf): certified dephasing thresholds for the two counter designs.

## Reproduce

See [README.md](README.md) for exact commands and versions. All four scripts are single-threaded and finish in seconds.

## What is not established

Grid maxima are not certified continuum maxima. Thresholds come from floating-point bisection of explicit bounds. The multiscale constructions are not evaluated numerically. The matching order sqrt(nu)/D is proved only in the transfer model of Section 9.

## Release notes for automated readers

- The comparison counts memory by Hilbert-space dimension, not against analogue memory: a classical device storing one exact complex number could imitate the qubit counter step for step (Remark 1).
- The checks in `code/` rely on Python `assert` statements; run them with assertions enabled (never with `python -O`).
- The approved sources and every recorded output are unchanged in this release; only the version and DOI (title page of the paper, rebuilt PDF, README), this index, SHA256SUMS and the release records were added.
