# Optimal Expected $T$-Count Scaling for Adaptive Clifford+$T$ Synthesis of Single and Parallel $Z$-Rotations

This directory contains the Physics Commons `[New problem]` proposal and independent calibration suite for determining the optimal asymptotic expected $T$-count leading coefficients $c_{\mathrm{free}}^*(m)$ (catalyst-free, $m \ge 1$ parallel equal rotations $R_z(\theta)^{\otimes m}$) and $c_{B}^*(1)$ (fixed finite catalyst bank) for adaptive Clifford+$T$ synthesis to precision $\varepsilon > 0$.

## Contents

- `title.txt` — Issue title for `OpenRSI-Foundation/physics-commons`.
- `issue.md` — Full 12-heading proposal matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library exact RUS, Hamming-weight phasing, Proposition A.13, and December-2026 lower/upper bound calibration script (`< 0.05s`).
- `verification_output.txt` — Captured deterministic output of `verify.py`.

## Running Verification

```bash
python3 -W error -B verify.py
```

The script verifies:
1. Exact statevector verification of the Nielsen–Chuang Ex. 4.41 / Paetznick–Svore (2014) exact Repeat-Until-Success circuit for $z = (3+4i)/5$ ($p_{\mathrm{succ}} = 5/8$, zero error on success, exact $Z$ recovery on failure).
2. Exact Hamming-weight phasing identity (Gidney 2018; Kivlichan et al. 2020) across all $2^m$ basis states for $m = 1, \dots, 8$.
3. Exact Beverland et al. (2020) Proposition A.13 parallel-rotation reduction for $k = 1, 2, 3$.
4. Exact Motlagh & Azad (Dec 2026, `arXiv:2612.13839v1`, Theorem 1) lower-bound constants ($0.39322$, $0.19661$, $0.04915$) calibrated against Kliuchnikov et al. (2023), Bocharov–Roetteler–Svore (2015), Ross–Selinger (2016), and live QArena `rotbank` records.
