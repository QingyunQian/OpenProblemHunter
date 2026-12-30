# Research, Derivation, and Verification Log — PC-005295

## Chronological Work Log

1. **Primary Source Analysis (`arXiv:2506.16521`).**
   - Retrieved and read the full LaTeX source of Hoy, *Ultrastable jammed sphere packings with a wide range of particle dispersities*, Phys. Rev. E **112**, 045417 (2025) (`https://arxiv.org/abs/2506.16521`).
   - Verified the exact truncated power-law size distribution $P_{\mathcal{R}}(\sigma) = \frac{2}{\mathcal{R}-\mathcal{R}^{-1}}\sigma^{-3}$ on $[\sigma_{\min}, \mathcal{R}\sigma_{\min}]$ with $\Delta(\mathcal{R}) = \sqrt{\frac{\mathcal{R}+1}{2(\mathcal{R}-1)}\ln\mathcal{R}-1}$, the two-stage Lubachevsky–Stillinger + SWAP + late TDOF protocol, the Hertzian pair potential (Eq. 4), the hyperstatic mean coordination plateau $Z_J \approx 6.5\text{--}6.6$ across $\Delta \in [0.25, 0.50]$, the enhanced large-$Z$ contact tail ($Z_i > 12$), the rattler-fraction inversion of SWAP-only runs for $\Delta \gtrsim 0.45$, and the failure of $g(r)$ and $S(q)$ to distinguish high-$\Delta$ ensembles.
   - Opened and verified seven canonical companion papers (`arXiv:2105.10846`, `arXiv:1801.03796`, `arXiv:2309.16484`, `arXiv:cond-mat/0510677`, `arXiv:1102.0162`, `arXiv:cond-mat/0304421`, `arXiv:1705.10156`).

2. **Analytical Derivations (Theorems 1–4).**
   - **Theorem 1:** Derived exact closed-form cumulative volume-share $F_V(q; \mathcal{R}) = ([1 - q(1-\mathcal{R}^{-2})]^{-1/2} - 1)/(\mathcal{R}-1)$, proving that the smallest 50% of spheres by number carry only $21.91\%$ ($\Delta=0.25$) down to $8.04\%$ ($\Delta=0.50$) of total solid volume, and proved $\mathrm{CV}(\sigma_{ij}) = \Delta/\sqrt{2}$ explaining pair-correlation smearing.
   - **Theorem 2:** Proved the exact 3D Radical-Voronoi (Laguerre) volume-weight covariance identity $\Psi_{\mathrm{het}} \equiv \phi \langle 1/\phi_i^{\mathrm{rad}}\rangle_N - 1 = -(\phi/\langle\sigma^3\rangle_N)\mathrm{Cov}_N(\sigma_i^3, 1/\phi_i^{\mathrm{rad}})$, identifying two complementary, cutoff-free geometric order statistics strictly beyond $(\phi, \langle Z \rangle)$: Radical-Voronoi cell isoperimetric sphericity $\Psi_{\mathrm{iso}}$ (invariant to isotropic overcompression of plain `LS`) and multi-scale Apollonian cage-closure invariants ($\Psi_{\mathrm{ins}}$ via exact 4D Morse–Corwin inscribed-sphere LP, $\Psi_{\mathrm{het}}$, and $\Psi_\eta = \mathrm{Std}(\eta_i)$).
   - **Theorem 3:** Derived exact prestress-inclusive bulk and shear elastic moduli $K = K_{\mathrm{aff}} - K_{\mathrm{na}}$ (including the exact $+2 f_{ij} r_{ij}$ Cauchy prestress term in $K_{\mathrm{aff}}$) and $G^{(\alpha\beta)} = G_{\mathrm{aff}}^{(\alpha\beta)} - G_{\mathrm{na}}^{(\alpha\beta)}$, together with the exact four-factor log-decomposition separating density $\rho$, active coordination $Z_{\mathrm{act}}$, coordination-size Born weight $\bar{w}_M$, and nonaffine suppression $(1 - \chi_M)$.
   - **Theorem 4:** Derived the exact bond-level self-stress redundancy projector $r_e = (P_{\mathrm{SS}})_{ee} = 1 - \sum_{k=1}^r (\mathbf{u}_k^T \mathbf{s}_e)^2/\mu_k$ ($\sum_e r_e = N_{\mathrm{SS}}$) without forming an $N_c \times N_c$ matrix, and linked nonaffine velocity stratification and self-stress buffering to the asymmetric nonlinear breakdown under simple shear vs. isotropic compression.

3. **C++17+OpenMP Engine Construction, Debugging, and Calibration.**
   - Built an exact 3D periodic Radical-Voronoi half-space polyhedron clipper (including $3^3$ periodic shifts for high size ratios $\mathcal{R} \le 6$), verifying $\left|\sum_i V_i^{\mathrm{rad}}/V - 1\right| \le 1.2\times 10^{-15}$ across all packings.
   - Built a pure C++17 cache-contiguous Householder + implicit QL symmetric eigensolver (`tred2 + transposed-Q tql2`), exact 4-variable Simplex LP for Morse–Corwin inscribed spheres, Verlet-list FIRE 2.0 minimizer, and Lees–Edwards AQS shear/compression driver.
   - **Bugs caught and resolved during calibration:**
     1. *Verlet skin margin vs. large initial MC displacement:* Fixed `skin >= max(0.18 <sigma>, 4*disp_amp)` to guarantee zero missed overlaps (`exact_min_gap >= 0`).
     2. *Hard-sphere MC arrest below true mechanical jamming:* Early MC-only runs stalled $\sim 0.003$ below true mechanical $\phi_J$, leaving unjammed configurations at $\Delta\phi = 10^{-4}$; resolved by finishing all protocols with exact fixed-radius soft-sphere bisection (requiring $\|\mathbf{F}\|_\infty < 10^{-10}$ before accepting jammed brackets) and permanently freezing radii after late TDOF.
     3. *TDOF hyperstaticity tuning:* Unbounded TDOF drove $Z \approx 7.55$ (full Hagh–Corwin limit); adding bounded late TDOF ($\kappa_R = 4.0\times 10^{-3}$, $|\delta R|/R_0 \le 0.018$) + exact Morse–Corwin inscribed-sphere rattler closing cleanly locked $Z_{\mathrm{all}} \approx 6.5\text{--}6.7$ across $\Delta \in [0.25, 0.50]$ while preserving Hoy's near-invariant $P(\sigma)$.
     4. *Overcompressed Hertzian FIRE timestep stability:* `dt_max = 1.8` destabilized high-overlap Hertzian states (`phi = 0.72`); reverted to unconditionally stable `dt = 0.05, dt_max = 0.40`, restoring $3.4\times 10^{-8}$ (`relK`) and $8.6\times 10^{-7}$ (`relG`) agreement with finite-difference AQS slopes.
     5. *Small-strain AQS force tolerance & quadratic partial-OLS overfitting:* Tightened small-strain AQS FIRE tolerance to `f_tol = 1e-11` for $\gamma, \varepsilon_V \le 5\times 10^{-4}$ (eliminating premature $\gamma = 10^{-5}$ noise triggers on $\gamma_{\mathrm{nl},10}$), increased JSON output to 15 significant digits for machine-precision 4-factor log-decomposition checks, and replaced 6-parameter quadratic regression across 5 ensemble centroids with properly identified 3-parameter linear partial-OLS controlling for $(\phi, \langle Z \rangle)$.

4. **Full 6-Suite Independent Verification.**
   - Bundled the entire C++17+OpenMP engine and stdlib Python statistical verifier into `verify_all.py` (zero external Python dependencies).
   - Executed the complete 108-packing + 64-scaling-point + 8-matched-pressure-point verification suite (`N = 256` across $\Delta \in \{0.25, 0.35, 0.45, 0.50\}$ and `N = 512` FSS check at $\Delta \in \{0.35, 0.50\}$) and archived verbatim stdout in `verification_output.txt`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14324#issuecomment-8211671640) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/4dfb3a09d6455bdadb82167574887e080cb4f4fd/problems/soft-matter/PC-005295-hyperstatic-ultrastable-sphere-packings). The review identified a different preparation and censored endpoints. I replace the old comparisons by paired growth tests using the stated rate and move reductions, add explicit event flags, and separate geometrical cessation from mechanical stability.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
