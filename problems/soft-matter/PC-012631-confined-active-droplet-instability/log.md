# Research Log for PC-012631

## 1. Literature Verification & Exact PDE Formulation

- Opened and verified the four primary references directly:
  - Sessa, Cao, Pelcovits, Powers, and Duclos, *Phys. Rev. Research* **8**, 013120 (2026) (`https://doi.org/10.1103/ytwv-7swk`, `https://arxiv.org/abs/2506.17532`), including Appendix A (Eqs. (A1)–(A33) and Fig. 10 with Frank correlation length $\ell$).
  - Nejad and Yeomans, *PRX Life* **1**, 023008 (2023) (`https://doi.org/10.1103/PRXLife.1.023008`, `https://arxiv.org/abs/2305.04018`), verifying isotropic active droplet bulk linear stability and spontaneous rotation phenomenology.
  - Varghese, Baskaran, Hagan, and Baskaran, *Phys. Rev. Lett.* **125**, 268003 (2020) (`https://arxiv.org/abs/2007.09277`), verifying the 3D isotropic active nematohydrodynamic equations and bulk threshold.
  - Soni, Luo, Pelcovits, and Powers, *Soft Matter* **15**, 6318–6330 (2019) (`https://arxiv.org/abs/1904.01558`), verifying interfacial stability and active-capillary viscoelastic dispersion.
- Locked the exact dimensionless parameter collapse: bulk activity $\alpha = \lambda\tau_{\mathrm{LC}}/\tau_a$ (bulk threshold $\alpha_{\mathrm{bulk}} = 1$, matched-viscosity uniform-shear/lubrication threshold $\alpha_{\mathrm{int}} = 1 + \eta_{\mathrm{ext}}/\eta = 2$), dimensionless capillary velocity $\Gamma = \gamma\tau_{\mathrm{LC}}/(\eta\ell)$, and dimensionless droplet geometry $(R/\ell, H/\ell)$.

## 2. Analytical Breakthroughs & Iterative Debugging

- **Theorem 1 (Exact 3D Energy & Equipartition Identities)**: Derived the exact 3D coupled Stokes–$\mathbf{Q}$–capillary energy identities, proving (i) strictly real spectra and a Rayleigh-quotient variational principle for all shape-preserving ($h \equiv 0$) modes, (ii) universal real growth-rate bound $\sigma < \alpha - 1$, (iii) exact Hopf capillary–order equipartition $4\lambda\mathcal{E}_{\mathrm{cap}}[h] = a\|\mathbf{Q}\|^2$ (initial factor-of-2 draft caught and corrected via exact Gauss–Legendre radial quadrature in Suite 2 to $4.32 \times 10^{-16}$ relative error!), and (iv) the stationary-vs-Hopf dichotomy showing that stationary shape onset $\mathcal{C}_{\mathrm{shape}}^{\mathrm{stat}}$ is $\gamma$-independent and coincides with the rigid-interface $m = 2$ neutral curve.
- **Exact Asymptotic Discoveries**:
  - Tall-cylinder ($H \gg R$) $m = 0$ swirl exact torque-free Bessel solution: $\kappa_0 R_{\mathrm{swirl}}^{\mathrm{2D}} = j'_{2,1} \approx 3.05424$ (free interface) and $j_{2,1} \approx 5.13562$ (Dirichlet interface).
  - Wide-droplet ($R \gg H$) Dirichlet-plate finite-wavenumber cellular swirl instability ($k_h^* H \approx 2.66$, $\kappa_0 H = 5.6754 < 2\pi$) and edge-enhanced non-monotonic dip at $R/H \approx 1.5$.
  - Exact $H \to \infty$ $m = 1$ uniform axial dipolar shear mode ($\alpha_c = 1 + \eta_{\mathrm{ext}}/\eta = 2$ independent of $R$ and $\ell$) and exact Branch-2 Bessel equation $J_2'(\kappa_0 R)I_1(R) + J_1(\kappa_0 R)I_2'(R) = 0$ (whose sign was caught and verified in Suite 5, confirming root $\kappa_0 R \in (j'_{2,1}, j_{1,1})$ strictly above $m = 0$ swirl).
- **Spectral Discretization Refinements**:
  - Replaced Fourier-projected exterior DtN (which suffered high-mode aliasing at $N \ge 12$) with an algebraically mapped infinite exterior $r \in [R, \infty)$, eliminating aliasing cleanly.
  - Replaced equal-order collocated pressure (which produced corner pressure singularity) with exact $\mathbb{P}_M - \mathbb{P}_{M-2}$ staggered vertical pressure nodes, and pinned both interior and exterior pressure gauges in the rigid $m = 0$ even poloidal sector.
  - Upgraded interior radial representation from raw $(U_r, U_\theta, Q_1, Q_2)$ to **pole-regular helical spin-factored amplitudes** $f_\nu(r, z) = (r/R)^\nu g_\nu(r/R, z)$ after Suite 1 diagnostics revealed a coordinate-pole artifact at $m = 3$; the helical formulation eliminated every spurious pole mode across all $m = 1, 2, 3, 4$ and satisfied $\sigma < \alpha - 1 - (\pi/H)^2$ everywhere.
  - Cross-checked all three 3D interface kinematic models (Model S flat-meniscus footprint, Model N non-wetting $90^\circ$ free contact angle, and Model P strict no-slip pinned contact line), identifying Model S's zero-tension vertical corrugation caveat at large $H$ ($H \gtrsim 18\ell$ for $\alpha = 2.5$) and confirming $< 1\%$ agreement between Models N and P across both stationary and Hopf branches.

## 3. Final Verification

- Executed the complete 8-suite verification program `verify_all.py` deterministically on an isolated Linux compute environment and archived its full output in `verification_output.txt`: all 8 suites passed with zero warnings and zero failed assertions.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14307#issuecomment-8211669408) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/30ed160f84490426a32eea6e57dcf40b75a7a679/problems/soft-matter/PC-012631-confined-active-droplet-instability). The referee identified the missing modes. The new study tests both vertical parities for m=1,2,3, retaining complex eigenvalues, in both interface models at two resolutions.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14307#issuecomment-8231616405) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/702849df10cb301d42bf1d64df26432ab97a3727/problems/soft-matter/PC-012631-confined-active-droplet-instability). Following the reviewer I match the azimuthal number and axial parity in the rigid control. I withdraw the inference from the axisymmetric swirl comparison and all unpaired rate claims.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
