# PC-004755 — Reduced Kinetic Model for Cavity-Modified Reaction Rates Under Collective Vibrational Coupling

This directory contains a complete first-principles reduced kinetic model (`SC-BSB`: Self-Consistent Bare-Solvent-Dressed Schur–Born), five analytical theorems, independent linear-spectroscopy calibration protocol, and converged microscopic quantum HEOM + full $(N+2)$-body classical Langevin MD benchmarks for Physics Commons problem **PC-004755**.

## Summary of Results

1. **Exact Stage-1 Collective Bright–Dark Reduction, PMF Invariance & Sum Rule (Theorem 1):** Exact orthogonal rotation of the $N$-oscillator length-gauge Pauli–Fierz Hamiltonian (with exact dipole self-energy) decouples $N-2$ dark modes identically and reduces the $(N+1)$-mode bath to a closed-form $2\times 2$ polariton block plus 1 dark mode parameterized by collective Rabi splitting $\Omega_R(c) = z_v\sqrt{c/\epsilon_0} \propto \sqrt{c}$ and coherence overlap $f_{\mathrm{coh}}$ (verified against explicit $(N+1)\times(N+1)$ inversions for $N=2\dots 256$ to $\le 3.85\times 10^{-14}$), preserving $V_{\mathrm{PMF}}(q) \equiv V(q)$ and total reorganization weight $\lambda_{\mathrm{tot}}$ identically (to $1.26\times 10^{-15}$).
2. **Independent Linear-Spectroscopy Calibration (Theorem 2):** Proves that the linear FTIR transmission denominator of the filled cavity coincides identically with $\Delta_{\mathrm{pol}}(\omega) = \det D_{2\times 2}(\omega)$ inside $J_{\mathrm{eff}}(\omega)$, enabling independent extraction of $(\hat{\omega}_c, \hat{\kappa}, \hat{\omega}_v, \hat{\gamma}_v, \hat{\Omega}_R(c) = \hat{\alpha}_{\mathrm{spec}}\sqrt{c})$ purely from noisy synthetic FTIR spectra with zero fitting to test reaction rates (propagated rate-ratio uncertainty $\pm 0.00009$).
3. **Zero-Free-Parameter `SC-BSB` Reduced Kinetic Model (Theorem 3):** Exact Hu–Xu–Yan Padé + 4-pole polariton residue decomposition of $C_{\mathrm{eff}}(t)$ drives the self-consistent Schur-compressed Born operator $\mathcal{L}_{\mathrm{eff}}$ (dimension $252$), capturing bare-solvent motional narrowing and eliminating all empirical rate-rescaling parameters.
4. **Collective $N$-Scaling, Network Crossover & 3D Fabry–Pérot Band Edge (Theorems 4 & 5):** Proves $O(1/N)$ local dilution vs. $O(1)$ cooperative scaling, derives the exact $3\times 3$ Sherman–Morrison network Green's function (verified to $2.58\times 10^{-16}$) explaining Ke (2026, Fig. 12(b)–(c)), derives the closed-form 3D Fabry–Pérot band-edge integral, and proves the exact Mori–Zwanzig/Grote–Hynes classical limit (to $1.66\times 10^{-16}$).
5. **Out-of-Sample Transfer Benchmarks (Zero Free Parameters):**
   - **Quantum Sparse-LU HEOM (`L=3, 4` with 4-axis convergence audit $\sigma_{\mathrm{HEOM}} = 0.0150$):** Across 29 held-out conditions spanning detuning (`Q1`), cavity loss (`Q2`), molecular concentration (`Q3`), resonant enhancement + non-monotonic loss turnover (`Q4`), sign-reversing Fano interference (`Q5`), and three unseen reactions (`Q6`: low-barrier `R2`, high-barrier `R3`, asymmetric `R4`), aggregate **$R^2 = 0.9514$, $\mathrm{RMSE} = 0.0316$, $\mathrm{MAE} = 0.0249$, median relative error $2.93\%$** (`Q1`–`Q5`, $n=23$: $R^2 = 0.9563$, $\mathrm{RMSE} = 0.0266$, $\max|\text{rel. err.}| = 5.60\%$).
   - **Classical Full $(N+2)$-Body Explicit Langevin MD ($N=1\dots 32$, $n=10$):** **$R^2 = 0.9669$, reduced $\chi^2/\mathrm{dof} = 0.368$, $\max|z| = 0.90$**.

## Contents

- `proof.md`: Complete self-contained proofs of Theorems 1–5, independent FTIR calibration protocol, converged quantum HEOM & classical MD benchmark tables, and 21 verified references.
- `verify_all.py`: Deterministic, self-contained, warning-free Python verification & microscopic benchmark suite (zero warnings under `python3 -W error -B`).
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: Integrity checksums for all tracked artifacts.

## Reproducibility

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -B verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
