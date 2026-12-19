# Research & Verification Log — PC-004755

## Problem Identification
- **Problem ID**: `PC-004755`
- **Title**: *Reduced kinetic model for cavity-modified reaction rates under collective vibrational coupling*
- **Open-problem scope**: Full solution specifying a physically faithful class of unpumped ground-state reactions under collective vibrational strong coupling (Pauli–Fierz length-gauge ensemble with exact dipole self-energy), constructing a zero-free-parameter reduced kinetic model (`SC-BSB`) calibrated strictly from independent linear FTIR spectroscopy (including non-circular microscopic quantum Kubo response and classical time-domain MD-FFT spectra), and validating out-of-sample transfer across converged quantum HEOM (`Q1`–`Q6` + pre-registered locked `Q7`), independent non-`J_eff` multi-reactive-molecule and anharmonic-spectator quantum simulations (`M1`, `M2`), and explicit multi-body classical Langevin MD (`C1`, `C2`).

## Chronological Summary
1. **Source Reading & Literature Verification**:
   - Directly opened and verified all 21 references (including `arXiv:2509.10111`, `arXiv:2601.14187`, `arXiv:2610.04817`, `arXiv:2605.24227`, `arXiv:2601.16299`, `10.1021/jacs.5c03182`, `10.1038/s41467-026-75222-2`, and foundational rate-theory/HEOM/VSC works) via arXiv and CrossRef APIs.
2. **Analytical Formulation (Theorems 1–5)**:
   - Proved exact Stage-1 bright–dark decoupling, static PMF invariance, and spectral-weight conservation (Theorem 1).
   - Proved the linear-spectroscopy denominator identity linking FTIR transmission directly to $J_{\mathrm{eff}}(\omega)$ (Theorem 2).
   - Constructed the exact Padé + 4-pole `SC-BSB` Schur-compressed fixed-point reduced kinetic operator with zero fitted rate parameters (Theorem 3), generalizable to arbitrary cavity-free bare-molecule generators $\mathcal{L}_0$.
   - Proved exact $1/N$ vs. $O(1)$ collective scaling, the $3\times 3$ Sherman–Morrison network Green's function, the 3D Fabry–Pérot band-edge integral, and the Mori–Zwanzig/Grote–Hynes classical limit (Theorems 4 & 5).
3. **Revision 2 Upgrades (Addressing Both Review Points)**:
   - **Point 2 (Full HEOM Convergence & Protocol Disclosure):** Implemented exact total-parity sector decoupling for symmetric double wells (verified against full HEOM to $1.161\times 10^{-13}$, $\sim 25\times$ speedup with zero approximation) and upgraded the entire quantum HEOM benchmark from `L=3, Np=2` to converged `L=4, Np=3` (4-axis baseline uncertainty reduced $10\times$ from $1.90\%$ to $0.182\%$, with explicit per-point `L=4->5` truncation errors $\le 0.259\%$ across all 29 symmetric points and `L=3->4` errors $\le 2.15\%$ across all 4 asymmetric points). Explicitly disclosed the development condition (`R1` resonance) vs. Revision-1 suites (`Q1`–`Q6`) and locked a brand-new pre-registered held-out suite `Q7` (`R5_SlowBath_Supp`, `R6_Asym_FastBath_Enh`, $n=4$) fixed a priori before evaluation ($R^2 = 0.9902$, $\max|\text{rel. err.}| = 2.68\%$).
   - **Point 1 (Independent Non-`J_eff` Benchmarks & Non-Circular Microscopic FTIR Calibration):** Added three genuinely independent microscopic benchmarks that never call `J_eff_collective` or `decompose_C_eff` in their reference dynamics and never use analytical `T_filled` to generate calibration spectra:
     - `M1`: Explicit $N_m = 1, 2$ anharmonic double-well reactive molecules + explicit quantized cavity Fock mode + non-Drude Ohmic-exponential baths, calibrated strictly from exact many-body quantum Kubo linear-response FTIR ($n=20$, $R^2 = 0.9554$; `M1a`: $R^2 = 0.9978$, $\max|\text{err}|=0.75\%$), plus single-molecule strong-coupling boundary audit `M1c`.
     - `M2`: Explicit quantized anharmonic Morse spectator ($\Delta_{\mathrm{anh}} = 0, 20, 40\,\mathrm{cm}^{-1}$) + explicit quantized cavity Fock mode + non-Drude Ohmic-exponential bath (Fock-converged $<0.005\%$), calibrated strictly from microscopic quantum Kubo FTIR ($n=9$, $R^2 = 0.8084$; realistic $\Delta_{\mathrm{anh}} \le 20\,\mathrm{cm}^{-1}$: $R^2 = 0.8787$).
     - `C2`: Explicit multi-reactive ($N_r=4$) + translation-invariant anharmonic quartic solvent ($N_s=12$, $\alpha_4 = 0, 0.30$) + non-Markovian OU colored bath classical MD, calibrated strictly from time-domain Welch-FFT equilibrium MD velocity spectra ($n=8$, $\chi^2/\mathrm{dof} = 1.263$, $\max|z| = 2.11$).
4. **Independent Clean Replay (`verify_all.py`)**:
   - Replayed all 7 verification parts cleanly on Linux CPU under `python -I -W error verify_all.py` with single-threaded BLAS per worker (`ProcessPoolExecutor`, 12 workers). All assertions passed with 0 errors and 0 warnings (`586.02 s`, captured verbatim in `verification_output.txt`).
5. **Integrity & Hygiene Audit**:
   - Regenerated and verified `SHA256SUMS` across all 6 tracked files (keeping `trace/session_trajectory_redacted.jsonl` intact) and passed a strict zero-leak audit.
