# PC-004755 — Reduced Kinetic Model for Cavity-Modified Reaction Rates Under Collective Vibrational Coupling

This directory contains a complete first-principles reduced kinetic model (`SC-BSB`: Self-Consistent Bare-Solvent-Dressed Schur–Born), five analytical theorems, independent non-circular linear-spectroscopy calibration protocols (microscopic quantum Kubo response, time-domain classical MD-FFT, and synthetic instrumental noise audit), converged microscopic quantum HEOM benchmarks across 33 conditions (`Q1`–`Q6` + pre-registered locked held-out `Q7`), truly independent non-`J_eff` quantum benchmarks (`M1` multi-reactive-molecule explicit cavity, `M2` anharmonic Morse spectator + non-Drude Ohmic-exponential bath), and explicit multi-body classical Langevin MD benchmarks (`C1`, `C2`) for Physics Commons problem **PC-004755**.

## Summary of Results

1. **Exact Stage-1 Collective Bright–Dark Reduction, PMF Invariance & Sum Rule (Theorem 1):** Exact orthogonal rotation of the $N$-oscillator length-gauge Pauli–Fierz Hamiltonian (with exact dipole self-energy) decouples $N-2$ dark modes identically and reduces the $(N+1)$-mode bath to a closed-form $2\times 2$ polariton block plus 1 dark mode parameterized by $\Omega_R(c) = z_v\sqrt{c/\epsilon_0} \propto \sqrt{c}$ and coherence overlap $f_{\mathrm{coh}}$ (verified against explicit $(N+1)\times(N+1)$ inversions for $N=2\dots 256$ to $\le 3.85\times 10^{-14}$), preserving $V_{\mathrm{PMF}}(q) \equiv V(q)$ and total reorganization weight $\lambda_{\mathrm{tot}}$ identically (to $1.26\times 10^{-15}$).
2. **Independent Non-Circular Linear-Spectroscopy Calibration (Theorem 2):** Proves that the linear FTIR transmission denominator coincides identically with $\Delta_{\mathrm{pol}}(\omega) = \det D_{2\times 2}(\omega)$ inside $J_{\mathrm{eff}}(\omega)$. Cavity and ensemble parameters $(\hat{\omega}_c, \hat{\kappa}, \hat{\omega}_v, \hat{\gamma}_v, \hat{\Omega}_R)$ are calibrated directly from **microscopic quantum Kubo linear-response spectra** (`M1`, `M2`) and **time-domain equilibrium MD-FFT velocity spectra** (`C2`) without using analytical spectra to generate reference data, supplemented by a noisy synthetic instrumental uncertainty audit ($\sigma_{\mathrm{FTIR}} = \pm 0.00012$).
3. **Zero-Free-Parameter `SC-BSB` Reduced Kinetic Model (Theorem 3):** Exact Hu–Xu–Yan Padé + 4-pole polariton residue decomposition of $C_{\mathrm{eff}}(t)$ drives the self-consistent Schur-compressed Born operator $\mathcal{L}_{\mathrm{eff}}$ built on any cavity-free bare-molecule generator $\mathcal{L}_0$ (converged Drude–Lorentz HEOM `L0=5, Np=3, dim0=396` or non-Drude Ohmic-exponential Bloch–Redfield), eliminating all empirical rate-rescaling parameters.
4. **Collective $N$-Scaling, Network Crossover & 3D Fabry–Pérot Band Edge (Theorems 4 & 5):** Proves $O(1/N)$ local dilution vs. $O(1)$ cooperative scaling, derives the exact $3\times 3$ Sherman–Morrison network Green's function (verified to $2.58\times 10^{-16}$), derives the closed-form 3D Fabry–Pérot band-edge integral, and proves the exact Mori–Zwanzig/Grote–Hynes classical limit (to $1.66\times 10^{-16}$).
5. **Converged & Independent Out-of-Sample Transfer Benchmarks (Zero Free Parameters):**
   - **Converged Quantum Sparse-LU HEOM (`L=4, N_pade=3`, 4-axis baseline audit $\sigma_{\mathrm{HEOM}} = 0.00143 / 0.182\%$, with explicit per-point `L=4->5` truncation errors $\le 0.259\%$ on all 29 symmetric points and `L=3->4` $\le 2.15\%$ on all 4 asymmetric points):**
     - All 33 conditions (`Q1`–`Q7`): **$R^2 = 0.9663$, $\mathrm{RMSE} = 0.0285$, $\mathrm{MAE} = 0.0182$, median relative error $1.13\%$**.
     - Pre-registered locked held-out suite `Q7` (`R5`, `R6`, $n=4$): **$R^2 = 0.9902$, $\mathrm{RMSE} = 0.0143$, $\mathrm{MAE} = 0.0105$, $\max|\text{rel. err.}| = 2.68\%$**.
   - **Independent Non-`J_eff` Quantum Benchmarks (ZERO `J_eff_collective` or `decompose_C_eff` in reference, calibrated strictly from microscopic Kubo FTIR):**
     - `M1` Explicit Multi-Reactive-Molecule Pauli–Fierz ($N_m = 1, 2$ explicit anharmonic double-well molecules + explicit quantized cavity + Ohmic-exponential baths, $n=20$): **$R^2 = 0.9554$, $\mathrm{RMSE} = 0.0315$, $\mathrm{MAE} = 0.0188$, $\max|\text{rel. err.}| = 7.80\%$** (`M1a`: $R^2 = 0.9978$, $\max|\text{err}| = 0.75\%$), plus explicit single-molecule strong-coupling breakdown audit `M1c`.
     - `M2` Explicit Quantized Anharmonic Morse Spectator ($\Delta_{\mathrm{anh}} = 0, 20, 40\,\mathrm{cm}^{-1}$) + Explicit Cavity + Non-Drude Ohmic-Exponential Bath (Fock-converged $<0.005\%$, $n=9$): **$R^2 = 0.8084$, $\mathrm{RMSE} = 0.0352$** (realistic $\Delta_{\mathrm{anh}} \le 20\,\mathrm{cm}^{-1}$: $R^2 = 0.8787$).
   - **Independent Classical Multi-Body Explicit Langevin MD Benchmarks (`C1` + `C2`):**
     - `C1` ($N=1\dots 32$, $n=10$): **$R^2 = 0.9669$, reduced $\chi^2/\mathrm{dof} = 0.368$, $\max|z| = 0.90$**.
     - `C2` ($N_r=4$ explicit reactive + $N_s=12$ anharmonic quartic solvent $\alpha_4 = 0, 0.30$ + non-Markovian OU colored bath + time-domain MD-FFT FTIR calibration, $n=8$): **reduced $\chi^2/\mathrm{dof} = 1.263$, $\max|z| = 2.11$**.

## Contents

- `proof.md`: Complete self-contained proofs of Theorems 1–5, non-circular FTIR calibration protocols, protocol disclosure, converged quantum HEOM (`Q1`–`Q7`), independent non-`J_eff` quantum (`M1`, `M2`) & classical MD (`C1`, `C2`) benchmark tables, and 21 verified references.
- `verify_all.py`: Deterministic, self-contained, warning-free Python verification & microscopic benchmark suite (zero warnings under `python3 -I -W error`).
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, revision, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: Integrity checksums for all tracked artifacts.

## Reproducibility

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -I -W error verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
