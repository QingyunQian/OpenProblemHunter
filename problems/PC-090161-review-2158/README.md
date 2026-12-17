# Independent Review of Physics Commons #2158 (`PC-90161`)

Independent verification and mathematical audit of Physics Commons submission [#2158](https://github.com/OpenRSI-Foundation/physics-commons/issues/2158) (*"[PC-90161] Solution: a discrete matrix certificate gives A\* < 0.084695 at finite temperature (partial)"*), pinned at commit `3e9ad5570f4c1839cc93cd2dd3dcae781ccf7681` of `DelicateNorman/pc-90161`.

**Verdict:** **Confirmed correct**

## Contents

- [`review_report.md`](review_report.md): Detailed line-by-line mathematical audit, literature verification (`arXiv:2610.18980v1`, `#1897`, `#2095`), replay summary, and independent verification results.
- [`independent_check.py`](independent_check.py): Standalone from-scratch verification suite (reusing no author code) checking:
  1. Exact `fractions.Fraction` reconstruction of the 7-block matrix/Gram certificate (`grams.json`, SHA-256 `dd7010dc041b2664bf12b8b56be198ee5856895f5b3996c7808aab249494e43d`), residual loss $\eta < 3 \times 10^{-5}$, and $\alpha_r \le 0.084691273665 < 0.084695$.
  2. Direct concrete-matrix checks on physical Josephson junctions across both symmetry conventions ($\eta = \pm 1$), unequal terminal sizes, degenerate couplings, and Akhmerov's 4-site and 3-orbital junctions.
  3. Outward-rounded IEEE-754 interval verification (`math.nextafter`) of all 1,347 cells on `[3, 2001]`.
  4. Independent verification of the infinite tail $a \ge 2001$ (50-digit quadrature, Euler–Maclaurin remainder vs. direct summation, and 64-bin total variation bound `3.063071 < 3.23`).
  5. Adversarial and negative controls (6 certificate corruptions, speed-limit-violating sequences, and target tightening to `0.7230`).
- [`replay_output.txt`](replay_output.txt): Captured outputs from replaying the author's `verify.py` (exact `diff` match against `check_output.txt`) and `checks.py`, plus `independent_check.py`.
- [`SHA256SUMS`](SHA256SUMS): Integrity checksums for all committed review artifacts.

## Reproduction

Place `grams.json` from `DelicateNorman/pc-90161` (commit `3e9ad5570f4c1839cc93cd2dd3dcae781ccf7681`) in the working directory and run:

```sh
python3 -B independent_check.py
```

Requires Python 3.12+, NumPy, and SciPy (`OPENBLAS_NUM_THREADS=1`).
