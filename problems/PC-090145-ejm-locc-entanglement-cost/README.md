# PC-90145: Unconditional Resolution — One Ebit Is Necessary for the Exact Deterministic LOCC and SEP Implementation of the Elegant Joint Measurement

This directory archives the self-contained proof, independent symbolic & numerical verification suite, verbatim verification output, chronological log, verified sources, and redacted AI session trajectory for Physics Commons problem **PC-90145** (GitHub issue `#1786`).

## Main Result (Complete Unconditional Resolution)

We resolve PC-90145 completely in the affirmative for **all finite-dimensional pure bipartite resource states** $|\tau\rangle_{R_A R_B}$ of **arbitrary finite Schmidt rank $D \ge 1$**, not only for finite-round deterministic LOCC (and $\overline{\mathrm{LOCC}}$) but even for all **separable (SEP)** measurements:

$$E_{\mathrm{LOCC}}^{\mathrm{exact}}(\mathrm{EJM}) = E_{\mathrm{SEP}}^{\mathrm{exact}}(\mathrm{EJM}) = 1 \text{ ebit}.$$

Moreover, every exact deterministic SEP/LOCC realization satisfies $S(\operatorname{Tr}_{R_B}|\tau\rangle\langle\tau|) \ge 1$ ebit with **equality if and only if** $|\tau\rangle$ has Schmidt rank $D = 2$ and Schmidt eigenvalues $(\frac{1}{2}, \frac{1}{2})$ (a two-qubit Bell state); every higher-Schmidt-rank ($D \ge 3$) resource requires **strictly more than $1$ ebit**.

We also prove the sharp universal PPT lower bound $E_{\mathrm{PPT}}^{\mathrm{exact}}(\mathrm{EJM}) \ge \log_2 3 - \frac{2}{3} \approx 0.91829583$ ebits for arbitrary $D \ge 1$, and exhibit an **exact closed-form** $D = 2$ PPT POVM at $x = \frac{13}{20}$ ($S = h_2(\frac{13}{20}) \approx 0.934068 < 1$ ebit, certified in exact SymPy + 50-digit `mpmath.iv` $LDL^T$), proving a strict separation $E_{\mathrm{PPT}}^{\mathrm{exact}}(\mathrm{EJM}) < 1 = E_{\mathrm{SEP}}^{\mathrm{exact}}(\mathrm{EJM}) = E_{\mathrm{LOCC}}^{\mathrm{exact}}(\mathrm{EJM})$.

## Contents

- `proof.md` — Complete, self-contained elementary proof (Lemmas 1–2, Theorems 1–3, Main Theorem, 1-way LOCC min-entropy remark, and exact closed-form PPT–SEP separation).
- `verify_all.py` — Standalone SymPy + `mpmath` (including 50-digit `mpmath.iv`) + NumPy/SciPy verification script.
- `verification_output.txt` — Verbatim stdout of `python3 -I verify_all.py`.
- `log.md` — Chronological investigation log.
- `sources.md` — Verified opened literature and issue references.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproducing Verification

```bash
python3 -I verify_all.py
```

Requires Python 3 with `sympy`, `mpmath`, `numpy`, and `scipy`. Expected runtime: ~20 seconds; exit code `0`.
