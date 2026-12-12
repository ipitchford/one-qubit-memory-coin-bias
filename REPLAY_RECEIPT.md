# Replay receipt (release 0.1.0-candidate)

The approved package was zipped, extracted into a fresh directory and replayed there once, from
2026-12-12T21:00:53Z to 2026-12-12T21:01:15Z, with one thread for numerical libraries
(`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` set to 1) on an Apple-silicon computer
running macOS. `shasum -a 256 -c SHA256SUMS` passed before the run.

The four commands of README.md were run as written (with `-I -B` added to `python3`), from the package folder, with uv 0.10.4,
which resolved CPython 3.12.11 (assertions enabled: optimisation off, `PYTHONOPTIMIZE` unset) and numpy 2.3.5, scipy 1.17.0,
sympy 1.14.0, mpmath 1.3.0 and matplotlib 3.10.7:

| Script | Result | Wall time |
|---|---|---|
| `code/est_exact.py` | exit 0; "ALL CHECKS PASSED" | 4 s |
| `code/retuned_check.py` | exit 0; prints the symbolic response with and without a preparation flag | 1 s |
| `code/retuned_threshold.py` | exit 0; "max diff 2.08e-11 over 108 cases; bound violations 0" | 1 s |
| `code/figures.py` | exit 0 | 15 s (includes the first download of matplotlib) |

Each script overwrites its own outputs. After the run every file of the package, including `code/est_exact.txt`,
`code/noise_threshold.csv`, `code/retuned_threshold.txt`, `code/retuned_threshold.csv`, `code/figures.txt` and both figure
PDFs, was byte-identical to the shipped file. `tectonic manuscript.tex` (Tectonic 0.17.0) on a separate copy built the
30-page PDF, and its text was identical to the text of the shipped PDF.

Negative controls, each on a separate extraction of the same package:

- With one recorded digit changed in `code/est_exact.txt` (reduction 63.11% became 63.12% at D = 256), `shasum -c SHA256SUMS`
  failed (exit 1); rerunning `code/est_exact.py` regenerated the true value, so the regenerated file differed from the altered
  record (the comparison CI makes) and equalled the shipped one.
- With the second setting's noiseless constant B = 169/16 changed to 170/16 in a check of `code/est_exact.py`, the script stopped
  with an AssertionError (exit 1).

The checks rely on Python `assert` statements, so they must run with assertions enabled; under `python -O` they would be skipped.
The replay and CI record that optimisation is off. `code/retuned_check.py` prints a symbolic result for comparison with
Proposition 2 and contains no assertion; CI compares its printed lines with the expected text.

After the replay only the version and DOI on the title page of the paper (author line), the rebuilt PDF, the DOI line in
README.md, AI_INDEX.md, SHA256SUMS and these release records changed. No script, data file, figure or recorded output changed.
No timing lines are compared.

GitHub CI (Linux, CPython 3.12.11 and the pinned packages) runs on every push: the digests, the four scripts, and a comparison
of the regenerated outputs with the shipped files as described in ENVIRONMENT.txt.
