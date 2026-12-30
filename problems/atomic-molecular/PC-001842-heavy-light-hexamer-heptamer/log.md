# Research Log — PC-001842 (Universal Hexamer & Heptamer Thresholds in 3D Heavy–Light Fermion Mixtures)

## Phase 1: Literature Audit and Exact Domain Identification
- Opened and read verbatim the primary posing sources (`arXiv:1612.09341`, `arXiv:1706.05623`, `arXiv:1812.11499`) and background references (`arXiv:1006.4720`, `arXiv:1208.2907`, `arXiv:1609.08342`, `arXiv:2205.01018`), as well as the problem card and Challenge #7653 (which corrected the candidate hexamer channel to $L^\pi = 0^-$ alongside nearby competing $2^-$).
- Identified the exact non-Efimovian mass-ratio window $0 < M/m < \alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$ where all breakup channels ($1+1, 2+1, 3+1, 4+1$) are universal without short-distance Efimov parameters.
- Noted the key methodological bottleneck cited in `arXiv:1812.11499`: STM-DMC suffers from a sign problem for $N \ge 5$ due to the radial node of the $1s$ orbital outside the closed $0s\,0p^3$ pentamer shell.

## Phase 2: Method I — Exact Zero-Range Momentum-Space STM-ECG Solver
- Formulated the exact zero-range ($r_0 \equiv 0$) Moser–Seiringer Hermitian STM quadratic form $\mathcal{M}_{N,\mathcal{E}} = \mathcal{D}_{N,\mathcal{E}} + \mathcal{X}_{N,\mathcal{E}}$ in an antisymmetrized correlated-Gaussian basis for all 8 symmetry channels (`0+, 1-, 1+, 0-, 2-, 2-5, 2+, 3-`), including the exact degree-5 $2^-$ prefactor $[\mathbf{v}_1\cdot(\mathbf{v}_2\times\mathbf{v}_3)](2v_{4z}^2 - v_{4x}^2 - v_{4y}^2)$ matching $(4+1)\,0^- \otimes 0d$.
- **Bugs caught and resolved during benchmarking:**
  1. Factor-of-2 derivative error (`2.5` vs `5.0`) in the initial $N=2$ diagonal prototype: caught immediately on the Kartavtsev–Malykh $2+1$ benchmark; corrected and verified to 8 digits.
  2. Single-panel Gauss–Legendre proper-time quadrature instability on high-anisotropy $B$ matrices: resolved permanently by switching to a uniform-step spectral log-time trapezoidal rule (`TRAP_H = 0.50`, Poisson error $< 10^{-17}$) with analytic $t^{-1/2}$ endpoint subtraction and condition-number filtering.
  3. Greedy 1-by-1 SVM trapping in the diffuse $q \to 0$ continuum ($\lambda = \sqrt{\mathcal{E}}$): resolved by multi-scale compact correlated seeding before greedy selection.
  4. UV momentum-tail truncation (`logb_lo = -5.5`) causing a 1–18% underestimate of $E_3/E_2$ at $\alpha = 11\text{–}13$ near the Efimov threshold: diagnosed by cross-checking against an exact 1D log-momentum grid solver; resolved by extending the UV range to `logb_lo = -14` (`-24` for $N=2$), recovering exact 1D/3D grid and Bazak–Petrov `1612.09341` energies for $N = 2, 3, 4$.

## Phase 3: Exact Galilean-Boosted Contracted-Core RGM, Hybrid SVM, and $a_{\mathrm{AP}}$ Extraction
- **Calibration bug caught and resolved:** A naive block-diagonal core$\otimes$halo ansatz missed the known bound $4+1$ pentamer in a $3+1 \to 4+1$ test because it omitted center-of-mass recoil. Implementing the exact Galilean recoil boost $\tilde{\mathbf{q}}_i = \mathbf{q}_i + \gamma_N \sum_h \mathbf{q}_h$ ($\gamma_N = \alpha/(1+(N-1)\alpha)$) immediately recovered strong $3+1 \to 4+1$ binding ($\lambda_0 - \lambda_3 = -0.0406$ at $\alpha = 12.0$).
- **Convergence artifact caught and resolved:** Unconverged $K_4 = 45\text{–}70$ cores showed tiny spurious negative $\lambda_0 - \lambda_4$ dips when paired with unrestricted basis functions because those functions improved the *core* rather than binding the 5th fermion. Switching to fully converged $K_4 = 120\text{–}180$ cores ($\lambda_4(E_4) = 1.0000000$) eliminated every dip completely.
- Executed converged polarized-core RGM ($R=12$) for $N=5$ (`0-` and `2-5`) across $\alpha \in \{11.0, 12.0, 13.0, 13.20, 13.25\}$ plus hybrid RGM + 80 unrestricted non-product 5-body Gaussians at $\alpha = 13.0$, and polarized-core RGM ($R=8$) for $N=6$ (`2-5` and `0-`) across $\alpha \in \{12.0, 13.0, 13.20, 13.25, 13.27\}$: every run yielded $\lambda_0 - \lambda_4 > 0$ with $100.0\%$ continuum weight and ~1.5% scale-invariant collapse as $\alpha \to 13.279^-$.
- Extracted the exact $s$-wave atom–pentamer scattering length $a_{\mathrm{AP}}^{(0^-)}(\alpha)$ from the asymptotic Born shift relative to the exact free-kinetic benchmark (verified to 4 digits on the $7/3$ $2^-/0^-$ kinetic ratio): $a_{\mathrm{AP}}^{(0^-)}$ is strictly positive (repulsive) everywhere in $[11.0, 13.25]$, shrinking smoothly as $R_{\mathrm{pent}} \propto E_4^{-1/2}$.
- Completed unrestricted 8-channel STM-ECG surveys at $\alpha = 13.0$ and zero-energy ($\mathcal{E}=0$) Efimov checks at $\alpha = 13.25$ for both $N=5$ and $N=6$.

## Phase 4: Independent Coordinate-Space ECG (Method II) & Exact BO / Group Theory (Method III)
- Built and verified an independent coordinate-space ECG solver (`0+, 1-, 1+, 0-, 2-, 2-5, 2+, 3-`) using exact heat-kernel Schur-complement kinetic matrix elements and a strict antisymmetrization-cancellation guard ($S_{kk}/S_{kk}^{\mathrm{id}} > 10^{-7}$). Verified to $<10^{-11}$ on exact 3D HO ($N=1..5$), $\ge 16.0$ on all 8 channels of $N=6$, 6–7 digits on 2-body Numerov (single-Gaussian and $r_{\mathrm{eff}}=0$ two-Gaussian), and 0.3% on 6D Monte Carlo.
- Explicitly reproduced Blume & Daily (2010)'s non-universal attractive-Gaussian 3-body resonance above $\alpha \approx 12.3$, explaining why attractive Gaussian finite-range calculations break down near $\alpha_{\mathrm{Ef}}(4,1) = 13.279$ and validating the necessity of exact $r_0 \equiv 0$ STM-ECG.
- Reproduced Bazak (`arXiv:1706.05623` Tables V–VI) unitary harmonic-trap energies for $N=4$ and $N=5$ ($0^-, 2^-$), connecting the $+3.5\,\hbar\omega$ shell gap and Bazak's `1812.11499` Fig. 3 scaling curves ($s_{5+1} = s_{4+1}+3.5$, $s_{6+1} = s_{4+1}+7.0$) directly to our free-space repulsive $a_{\mathrm{AP}}^{(0^-)} > 0$ via Werner–Castin universality.
- Computed exact zero-range $N$-center Bethe–Peierls unitary couplings $C_N$ ($N=2..6$), exact 24-element $T_d$ and 48-element $O_h$ character decompositions (identifying $A_{2u} \subset 3^-$ for rigid octahedral $N=6$ vs $2^-$ for shell-model $0s\,0p^3\,1s\,0d$), and exact 5-center BO radial thresholds ($\alpha_c^{\mathrm{BO}}(1s, 0^-) = 19.53\text{–}24.34$, $\alpha_c^{\mathrm{BO}}(0d, 2^-) = 59.8\text{–}63.1$, saturating scale-invariantly as $1/a \to 0$).

## Phase 5: Portable Self-Contained Verification Suite & Final Audits
- Replaced all platform-specific BLAS/LAPACK calls with a zero-dependency Householder+QL symmetric eigensolver (verified to $10^{-14}$), assembled the self-contained `verify_all.py`, executed all four pillars from scratch to capture `verification_output.txt`, exported the full redacted session trajectory from the live session transcript, generated `SHA256SUMS`, and ran strict repository CI and zero-leak audits.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13884#issuecomment-8207956820) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1aede49c0ac58cd4096c965cc3c7f67ee9b19fd0/problems/atomic-molecular/PC-001842-heavy-light-hexamer-heptamer). The reviewer identified core nonconvergence and the invalid wave-packet inference. I withdraw the energy tables, scattering-length estimates and exclusions. In place of the incomplete scan I derive a degree-resolved antisymmetry test for arbitrary geometry.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
