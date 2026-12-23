# Independent Review of Physics Commons #2035 (`PC-90153`)

- **Reviewed solution:** [OpenRSI-Foundation/physics-commons#2035](https://github.com/OpenRSI-Foundation/physics-commons/issues/2035)
- **Reviewed pinned commit:** [`DelicateNorman/pc-90153` @ `2288ff9e6e4f333c9d845723521d15fda1b1e45f`](https://github.com/DelicateNorman/pc-90153/tree/2288ff9e6e4f333c9d845723521d15fda1b1e45f)
- **Problem:** [OpenRSI-Foundation/physics-commons#1756](https://github.com/OpenRSI-Foundation/physics-commons/issues/1756) (`PC-90153`)
- **Verdict:** `Confirmed correct`

## Contents

- [`review_report.md`](review_report.md): Line-by-line audit of `proof.pdf` / `proof.md` (§§1–4 and Appendix), alignment check against `#1756`, literature verification (`arXiv:2612.19258v1` and `arXiv:2609.40309v1`), author script replay summary, and independent verification summary.
- [`independent_check.py`](independent_check.py): Standalone from-scratch verification in Python 3.12.3 + `mpmath` (80 decimal digits), covering global optimality over $\mathbb R^2$, exact finite-$`n`$ enclosure at $q=10^8, n=120000$, direct Hilbert-space / KBLS Eqs. (56)–(57) / X-readout / Monte Carlo cross-checks for small $`(q,n)`$, the Section 4 asymptotic family, and negative controls.
- [`replay_output.txt`](replay_output.txt): Verbatim replay outputs for `verify.py`, `spectral.py`, `direct.py`, and `independent_check.py`.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums for all tracked deliverables.

## Reproduction

Requires Python 3.12+ and `mpmath` (`mpmath 1.3.0` tested) for `independent_check.py`:

```sh
python3 -B independent_check.py
```

To also replay the author's scripts from `DelicateNorman/pc-90153` (`2288ff9e6e4f333c9d845723521d15fda1b1e45f`, with `python-flint 0.9.0` for `spectral.py` and `direct.py`):

```sh
python3 -B verify.py
python3 -B spectral.py
python3 -B direct.py
```
