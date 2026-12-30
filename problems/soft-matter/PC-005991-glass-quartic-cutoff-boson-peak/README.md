# PC-005991: Single-Frequency Scaling Between the Quartic-Tail Cutoff and the Intrinsic Boson-Peak Frequency in Structural Glasses

**Contributor:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou)) — `https://github.com/QingyunQian`  
**Field:** Soft Matter (`soft_matter`)  
**Status:** Resolved (analytical theorems + exact mean-field & HET benchmarks + 6-glass-former 3D Swap-MC/KPM/Lanczos campaign + reproducible verification)

## Summary of Resolution

We test whether the ratio $\omega_g/\omega_p$ between the quartic-tail cutoff $\omega_g$ (defined by $A_g \omega_g^4 / D_G(\omega_g) = 2$ as in Suda, Lerner & Bouchbinder 2026, `arXiv:2607.23603`) and the intrinsic boson-peak frequency $\omega_p = \arg\max_{\text{low-}\omega} D_G(\omega)$ remains constant across annealing histories and across distinct structural glass formers.

- **Exact Governing Identity (Theorem 2):** In terms of the dimensionless peak-deficit invariant $\Gamma \equiv A_g \omega_p^4 / D_G(\omega_p)$, every excess spectrum obeys
  $$\frac{\omega_g}{\omega_p} = \left(\frac{2}{\Gamma}\right)^{1/4}\left(\frac{D_G(\omega_g)}{D_G(\omega_p)}\right)^{1/4} \le \left(\frac{2}{\Gamma}\right)^{1/4},$$
  with an exact sub-peak breakdown threshold at $\Gamma_c = 2$ ($\Gamma \le 2 \implies \omega_g \ge \omega_p$).
- **Annealing Histories of a Fixed Glass Former:** **No — single-frequency scaling breaks down decisively under deep swap annealing below $T_{\mathrm{MCT}}$.** While $\omega_g/\omega_p$ stays flat ($\approx 0.27\text{--}0.35$) on the high-$T$ liquid plateau (and in conventional non-swap `KA-BMLJ`, $\chi^2/\mathrm{dof} = 0.07$), deep swap annealing exponentially depletes $A_g$ while piling up modes at $D_G(\omega_p)$, driving $\Gamma$ down and forcing $\omega_g/\omega_p$ up by $2\times\text{--}3.75\times$:
  - `IPL12-Swap` ($T_p = 1.00 \to 0.062$): $0.277 \to 0.666 \pm 0.039$ ($\chi^2/\mathrm{dof} = 26.48$, $z = -13.31\sigma$).
  - `IPL6-Swap` ($T_p = 1.00 \to 0.036$): $0.267 \to 1.001 \pm 0.070$ at $\Gamma = 1.99 \approx \Gamma_c = 2$ ($\chi^2/\mathrm{dof} = 29.12$, $z = -12.68\sigma$), directly exhibiting a super-quartic excess shoulder ($R_{\min} = 0.22$).
  - `LJ-Poly-Swap` ($T_p = 2.00 \to 0.22$): $0.317 \to 0.637 \pm 0.033$ ($\chi^2/\mathrm{dof} = 8.28$, $z = -6.41\sigma$).
- **Across Glass Formers & Jammed Packings:** All 6 glass formers (`IPL12-Swap`, `IPL6-Swap`, `LJ-Poly-Swap`, `KA-BMLJ`, `Harmonic`, `Hertzian`; 33 production state points) cluster at $\omega_g/\omega_p \approx 0.27\text{--}0.36$ when $\Gamma \in [30, 88]$ (including $33\times$ pressure sweeps in `Harmonic` and `Hertzian` jammed packings) and collapse globally onto $\omega_g/\omega_p = 1.353\,\Gamma^{-0.370}$ ($r = -0.9671$, $R^2 = 0.9352$, 33/33 satisfying the exact upper bound).
- **Breakdown Regimes:** Complete four-regime breakdown taxonomy covering deep annealing / QLE depletion ($\Gamma \downarrow 2$), weak/moderate 3D Schirmacher HET disorder ($\Gamma < 2 \implies \omega_g/\omega_p > 1$), critical HET elastic instability ($\Gamma \to \infty \implies \omega_g/\omega_p \to 0$), and mean-field strong-coupling saturation ($h=0$, large $J$).

## Files

- `proof.md` — Complete analytical proofs (Theorems 1–4), exact mean-field and 3D HET benchmarks, 6-glass-former production tables, finite-size convergence ladder ($N = 2{,}000 \to 32{,}000$), and breakdown phase diagram.
- `verify_all.py` — Zero-dependency Python 3 + C++17 verification suite compiling and running all 7 live analytical, mean-field, unit-test, exact-QL, 3D Swap-MD/jammed-sphere, and production statistical checks.
- `verification_output.txt` — Recorded output of `python3 verify_all.py`.
- `glass_vdos.cpp` — Pure C++17 + OpenMP 3D glass engine (6 $C^2$-smooth glass formers, Hybrid Swap-MD, FIRE 2.0, exact Born–Huang + non-affine CG elastic moduli, overflow-proof Block-8 Chebyshev KPM, shift-invert Lanczos).
- `mf_exact_diag.cpp` — Pure C++17 + OpenMP exact Householder + implicit QL solver for the mean-field anharmonic oscillator model.
- `kpm_eval.cpp` — High-resolution Jackson-kernel KPM spectrum and continuum/discrete Debye evaluator.
- `val_eigh_cpp.cpp` — Exact dense Householder + implicit QL cross-validator against shift-invert Lanczos and KPM.
- `analyze_3d_all.py` & `master_analysis.py` — Uniform three-protocol spectral extraction, joint bootstrap, Debye sensitivity, and statistical constancy suite.
- `log.md` — Chronological research, negative-finding, and debugging log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the live session transcript.
- `SHA256SUMS` — Cryptographic checksums for all tracked files.

## Reproduction

Requires only Python 3 (standard library) and `g++` with C++17/OpenMP support:

```bash
python3 verify_all.py
```
