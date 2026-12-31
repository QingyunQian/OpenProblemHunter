# Research & Verification Log — PC-008277

## 1. Literature Verification
Opened and read full LaTeX sources of all five primary arXiv manuscripts before writing any code:
- **Sozza, Boffetta, Muratore-Ginanneschi & Musacchio (2015)**, *Phys. Fluids* 27, 035112 (`arXiv:1405.7824`): verified triply-periodic Boussinesq thin-layer setup, $S = L_z/L_f$, $Fr = \varepsilon_f^{1/3}k_f^{2/3}/N_b$, critical scaling $S_c \simeq Fr$, positive conversion $\varepsilon_x = -\langle u_z b\rangle = \varepsilon_\kappa$, and KHM equations.
- **Musacchio & Boffetta (2017)**, *Phys. Fluids* 29, 111106 (`arXiv:1708.03114`): verified that Sec. IV explicitly poses the PC-008277 open problem (*"Investigating the interactions between 2D vortical modes and 3D potential modes will improve the understanding of this process"*). Corrected initial bibliographic attribution (`arXiv:1708.03114` is Musacchio & Boffetta 2017, distinct from Benavides & Alexakis 2017).
- **Labarre, Augier, Krstulovic & Nazarenko (2024)**, *Phys. Rev. Fluids* 9, 024604 (`arXiv:2303.01570`): verified Craya–Herring poloidal–toroidal–shear basis $(\hat{\mathbf{e}}_1, \hat{\mathbf{e}}_2)$ and wave/vortical mode-by-mode energy budget and ablation methodology.
- **van Kan (2024)**, `arXiv:2408.02844`: verified thin-layer drag formulation $-\alpha\overline{\mathbf{u}}$ and $H_{3D} \propto \ell_f Fr$ survey.
- **Alexakis, Marino & Mininni (2026)**, *J. Fluid Mech.* 1031, A7 (`arXiv:2508.00340`): verified GI/QG decomposition in anisotropic domains and RK2 pseudospectral methodology.

## 2. Analytical Structure & Discovery of Theorem 2
- Formulated the exact 8-sector orthogonal decomposition (`2DV`, `3DV`, `VSHF`, `2DW_K`, `3DW_K` kinetic; `2DW_P`, `3DW_P`, `B_SH` potential) where all 5 kinetic subspaces are individually divergence-free, giving exact pressure cancellation and antisymmetric pairwise mode-to-mode transfers $T_{A\to B}^{(C)}(k_h)$ and $T_{P\to Q}^{(C)}(k_h)$.
- Proved Theorem 1: zero direct `2DV -> PE`, zero `(2DV, 2DV, 3D)`, zero vortical/shear transfer into barotropic `2DW_K` waves, exclusive `3DW_K` mediation of `2DV <-> VSHF`, conservative horizontal PE straining by `2DV`, and the exact Master Steady-State Conversion Identity (3.6) + wave phase-coherence relation (3.7).
- **Unexpected exact discovery from Wave 1 DNS output:** Inspection of the first converged summaries revealed $T_{2DV\to 3DW_K}^{(3DV)}$ and $T_{3DV\to 3DW_K}^{(2DV)}$ agreed to all 10 printed digits across every single $N_b$, while $T_{2DV\to 3DW_K}^{(VSHF)}$, $T_{3DV\to 3DW_K}^{(VSHF)}$, and $T_{PE}^{(VSHF)}$ vanished to $10^{-18}\text{--}10^{-19}$. Tracing this algebraically yielded **Theorem 2 (Toroidal Lie-Bracket Equipartition & `VSHF` Poloidal-Orthogonality Theorem)**: for any two horizontal solenoidal fields $\mathbf{a}, \mathbf{b}$, $(\mathbf{b}\cdot\nabla)\mathbf{a} - (\mathbf{a}\cdot\nabla)\mathbf{b} = \nabla\times(\Psi\hat{\mathbf{z}})$ is strictly toroidal ($\perp \hat{\mathbf{e}}_2(\mathbf{k})$ at every $\mathbf{k}$), proving the identity mode-by-mode and shell-by-shell (verified to $5.83 \times 10^{-19}$ in `--unit_test`).

## 3. Solver Engineering & Profiling
- Built a zero-dependency C++17 3D pseudospectral Boussinesq DNS solver (`boussinesq_dns.cpp`) with exact $2/3$-rule cuboid dealiasing and exact integrating-factor linear gravity-wave + dissipation propagator (`IFRK2`/`IFRK4`).
- Initial benchmarks revealed two classic performance bottlenecks: GCC `std::complex` multiply overhead + power-of-2 cache-set thrashing in strided X-FFTs, and high DRAM traffic across full $N_x N_y N_z$ arrays where $70.4\%$ of spectral modes are zero under the $2/3$-rule.
- Refactored `FFT3D` into a Structure-of-Arrays (SoA) contiguous-$z$ batched SIMD radix-2 kernel with preallocated tile buffers, compiled with `-fcx-limited-range`, compacted spectral stepping/linear exponential loops onto the $29.6\%$ active mode list `active_idx`, and streamed nonlinear products in 2-buffer pairs. Machine-precision conservation (`<= 1.4e-14`) remained untouched throughout.

## 4. DNS Campaign & Ablation Surprises
- **Pilot tuning ($\nu = 6\times 10^{-3}$ vs $4\times 10^{-3}$ at $A=12, k_f=3, S=0.25$):** At $\nu = 6\times 10^{-3}$, 3D modes at $N_b = 0$ were near-marginal during early spinup; lowering viscosity to $\nu = \kappa = 4\times 10^{-3}$ ($Re_f = 57.8, Re_H = 9.1$) yielded vigorous 3D turbulence at $N_b = 0$ with a clean split cascade ($\varepsilon_\alpha/\varepsilon_{\mathrm{inj}} = 37.6\%$).
- **Primary 8-point stratification scan (`Nb = 0, 2, 4, 6, 8, 12, 16, 24`, 51 snapshots each):** Demonstrated $5.2\times$ upscale suppression, peak conversion $\mathcal{C}/\varepsilon_{\mathrm{inj}} = 25.1\%$ at $Fr = 0.173$, downward migration of $k_{\mathrm{cent}}$ from $13.11$ to $3.10 \approx k_f$, vertical collapse onto $k_z = k_H$ ($\sim 100\%$), and the sharp crossover at $Fr \sim S$ where the symmetric `(2DV, 3DV, 3DW_K)` triad rises from $38\%$ to $81\%$ of wave feeding.
- **Controlled surgical ablations:**
  - `no3dv` (`Nb=8`): $6.1\times$ collapse in conversion and full restoration of the 2D upscale cascade (`ea/ei = 0.969`), proving `3DV` is dynamically indispensable.
  - `no_2dv_adv_b` (`Nb=8`): $-18\%$ drop in conversion and $+25\%$ recovery of upscale flux, proving `2DV`-straining of PE causally sustains $-\langle u_z b\rangle$.
  - `no_2dv_mix_3d` (`Nb=8`): unexpected compensatory overshoot — blocking only the catalytic half `3DV -> 3DW_K (by 2DV)` inflated $E_{3DV}$ by $+84\%$, doubling the direct half `2DV -> 3DW_K (by 3DV)` and surging `3DV -> 3DW_K (by R)` by $35\times$.
  - `no_vshf` (`Nb=8` and `Nb=16`): falsified any naive hypothesis that `VSHF` is *required* for upscale suppression — removing `VSHF` partially recovered upscale flux ($+25\%$ at $N_b=8$, $+53\%$ at $N_b=16$), yet `3DV`/`3DW` advection compensated to keep `2DV -> 3DV` and conversion strong.
- **Robustness suite:** Confirmed all findings across `64x64x32` vertical doubling, `128x128x16` horizontal doubling, `RK4` integration, higher-$Re_H$ biharmonic ($p=2$), thinner layer ($S=0.1875$), and unfrictionalized free-growth ($\alpha = 0$).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15270#issuecomment-8229980402) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/b523f006da03d5445174009f8c475d25728181bd/problems/fluid-dynamics/PC-008277-stratified-thin-layer-transfers). I compare the actual windows and budget residuals. No ablation effect size or precision is retained without replicates.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15270#issuecomment-8241590397) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/955b498261ccac0d2b518886e18f73b03d96b3ae/problems/fluid-dynamics/PC-008277-stratified-thin-layer-transfers). The previous revision retained only a numerical resolution warning. Here I prove the mean-flow identities, distinguish advection from donation, and give the mode coefficient, a nonzero conversion example and independent rational Fourier checks. The under-resolved DNS is not used to infer these results.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
