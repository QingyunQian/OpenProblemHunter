# Research & Verification Log — PC-004495

## Problem Identification
- **Problem ID**: `PC-004495`
- **Title**: *Proliferation, dynamics, and anisotropic pairing of quantized vortices in a two-dimensional strongly dipolar stripe supersolid*
- **Open-problem scope**: Full resolution of all aspects requested by the statement—quantifying how stripe contrast and separation angle relative to the in-plane dipole projection govern vortex production under a specified perturbation, single-vortex mobility, equal- and opposite-circulation pair trajectories, persistent paired motion, and changed annihilation rates—directly benchmarked against an unmodulated tilted dipolar gas at identical density and tilt.

## Chronological Summary
1. **Source Reading & Literature Verification**:
   - Opened and inspected the posing and progress arXiv papers directly (`arXiv:2512.13280`, `arXiv:2606.25687`, `arXiv:2608.20327`) together with 13 supporting primary references on quasi-2D dipolar eGPE theory, LHY stabilization, Leggett's superfluid fraction, dipolar vortex interactions, and supersolid vortices (`arXiv:2604.01751`, `arXiv:1310.3640`, `arXiv:2504.02485`, `arXiv:2005.05718`, `arXiv:2206.12265`, `arXiv:2403.18510`, and 13 CrossRef-verified DOIs).
   - Verified exact authors, journal volumes, page/article numbers, and publication years across arXiv and CrossRef with zero discrepancies.
2. **Analytical Formulation (Theorems 1–4)**:
   - Proved exact saturation of Leggett's superfluid-fraction bound in 1D-modulated eGPE theory ($f_s^\parallel = 1$, $f_s^\perp = [\langle n_0^{-1}\rangle\bar{n}]^{-1}$) and derived the scale-invariant long-range angular interaction anisotropy $\Delta E_{\mathrm{hydro}}^{\perp-\parallel} = -q_1 q_2 \frac{K(\mathcal{C})}{2}\ln(1/f_s^\perp)$ via exact affine rescaling.
   - Reduced the dissipative Hall–Vinen–Iordanskii equations in a stripe Peierls–Nabarro potential to an exact overdamped Adler depinning law with critical force $F_y^{\mathrm{crit}} = k_s U_0(\mathcal{C})$ and sub-threshold longitudinal mobility boost $1 + [G_M/(\gamma_d D_M)]^2$.
   - Derived the universal saddle-node threshold $\Lambda_c = (s_c\sin s_c)^{-1} \approx 0.549539$ ($s_c \approx 2.028758$, $D_c/d_s \approx 0.6458$) controlling ridge-straddling VA bound minima, anomalous retrograde translation, channeled oblique rocking oscillations ($\omega_{\mathrm{osc}}$), arrested dissipative annihilation ($\theta_0 = \pi/2$), and accelerated ridge-squeezed annihilation ($\theta_0 = 0$).
   - Derived exact closed-form VV trajectories with exponential stretch $\mathcal{A}_{\mathrm{VV}} = f_s^{\perp -1/2}e^{2\Lambda}$ and analyzed anisotropic moving-obstacle vortex nucleation, trough localization, and non-monotonic surviving yield.
3. **2D eGPE Numerical Verification (`verify_all.py`)**:
   - Implemented a deterministic spectral split-step quasi-2D dipolar eGPE solver (including exact quasi-2D dipolar Fourier kernel and LHY term) anchored to $^{166}\mathrm{Er}$ parameters ($a_{\mathrm{dd}}/l_z = 0.01274$, $\bar{n} l_z^2 = 120$, $\alpha = 60^\circ$) comparing $\varepsilon_{\mathrm{dd}} \in \{1.55, 1.65, 1.66, 1.68\}$ ($\mathcal{C} \in \{0.000, 0.610, 0.745, 0.873\}$).
   - Executed an independent clean replay of all 6 verification suites (SymPy symbolic proofs, twisted-BC superfluid tensor & PN barrier energetics, single-vortex mobility & channeling, conservative/dissipative VA pairing & annihilation across $\theta_0 \in \{0, \pi/4, \pi/2\}$, VV orbits, and moving repulsive Gaussian obstacle sweeps) under `python3 -W error -B` with single-threaded BLAS.
   - All 6 suites passed with 0 errors and 0 warnings; exact outputs are archived verbatim in `verification_output.txt`.
4. **Integrity & Hygiene Audit**:
   - Verified zero sensitive strings, zero local paths or environment metadata, zero `.tex` line-number locators, exact consistency between `proof.md` and `verification_output.txt`, and exact `SHA256SUMS` verification across all tracked files.
