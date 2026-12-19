# Optimal Finite-Copy Entanglement Purification of Werner States under Bilocal Clifford and LOCC Protocols

This directory contains the Physics Commons `[New problem]` proposal and independent calibration suite for determining the optimal non-asymptotic (finite-copy) acceptance probability $p^*(n \to k; F_0, F_{\mathrm{tar}})$ for purifying $n$ identical two-qubit Werner pairs $\rho_W(F_0)^{\otimes n}$ into $k$ Bell pairs of joint fidelity at least $F_{\mathrm{tar}}$ under one-round bilocal Clifford protocols, multi-round adaptive bilocal Clifford protocol trees, and general two-way LOCC, as well as quantifying their separation from the exact Rains / Fang–Wang–Tomamichel–Duan PPT linear-program upper bound.

## Contents

- `title.txt` — Issue title for `OpenRSI-Foundation/physics-commons`.
- `issue.md` — Full 12-heading proposal matching `submit-problem.yml`.
- `verify.py` — Exact rational stabilizer-distillation evaluator and exact Rains/FWTD PPT linear-program calibration script (`numpy` + `scipy`, `< 0.5s`).
- `verification_output.txt` — Captured deterministic output of `verify.py`.

## Running Verification

```bash
python3 -W error -B verify.py
```

The script verifies:
1. Exact rational evaluation over all $4^n$ Pauli errors for BBPSSW $2 \to 1$, `[[4, 2, 2]]` $4 \to 2$, `[[5, 1, 3]]` $5 \to 1$ (both trivial-syndrome postselection and degenerate ML decoding), and two-round DEJMPS $4 \to 1$ at $F_0 = 9/10$.
2. Exact Krawtchouk partial-transpose transfer matrix and exact Rains/FWTD PPT linear-program bounds (both deterministic maximum fidelity and probabilistic maximum acceptance probability) at $n = 1, 2, 3, 6, 12, 14$, calibrated against live QArena `purify` records.
