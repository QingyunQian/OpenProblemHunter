# Research & Verification Log — PC-004755

## Problem Identification
- **Problem ID**: `PC-004755`
- **Title**: *Reduced kinetic model for cavity-modified reaction rates under collective vibrational coupling*
- **Open-problem scope**: Full solution specifying a physically faithful class of unpumped ground-state reactions under collective vibrational strong coupling (Pauli–Fierz length-gauge ensemble with exact dipole self-energy), constructing a zero-free-parameter reduced kinetic model (`SC-BSB`) calibrated strictly from independent bare-molecule equilibrium properties and linear FTIR transmission spectroscopy, and validating out-of-sample transfer across detuning, cavity loss, molecular concentration, Fano interference, and unseen reactions against converged microscopic quantum HEOM and full $(N+2)$-body classical Langevin MD rate calculations.

## Chronological Summary
1. **Source Reading & Literature Verification**:
   - Directly opened and read the posing and progress sources (`arXiv:2509.10111`, `arXiv:2601.14187`, `arXiv:2610.04817`, `arXiv:2605.24227`, `arXiv:2601.16299`, `10.1021/jacs.5c03182`, `10.1038/s41467-026-75222-2`) plus 14 foundational reaction-rate, HEOM, and VSC references.
   - Verified all 21 references independently via arXiv and CrossRef APIs.
2. **Analytical Formulation (Theorems 1–5)**:
   - Proved exact Stage-1 bright–dark decoupling, static PMF invariance, and spectral-weight conservation (Theorem 1).
   - Proved the linear-spectroscopy denominator identity linking FTIR transmission directly to $J_{\mathrm{eff}}(\omega)$ (Theorem 2).
   - Constructed the exact Padé + 4-pole `SC-BSB` Schur-compressed fixed-point reduced kinetic operator with zero fitted rate parameters (Theorem 3).
   - Proved exact $1/N$ vs. $O(1)$ collective scaling, the $3\times 3$ Sherman–Morrison network Green's function, the 3D Fabry–Pérot band-edge integral, and the Mori–Zwanzig/Grote–Hynes classical limit (Theorems 4 & 5).
3. **Independent Clean Replay (`verify_all.py`)**:
   - Independently replayed all 6 verification parts (analytical identities to $10^{-14}\text{–}10^{-16}$, noisy synthetic FTIR calibration, 4-axis quantum HEOM convergence audit, 29 held-out quantum VSC conditions across `Q1`–`Q6`, 10 explicit $(N+2)$-body classical Langevin MD trajectories up to $N=32$, and aggregate transfer statistics) on clean Linux CPU under `/usr/bin/python3 -W error -B` with single-threaded BLAS.
   - All assertions passed with 0 errors and 0 warnings (`verification_output.txt`).
4. **Integrity & Hygiene Audit**:
   - Confirmed zero leaks across all tracked files including the redacted trajectory, zero `.tex` line-number locators, verified `SHA256SUMS`, and confirmed HTTP 200 on all pinned repository URLs.
