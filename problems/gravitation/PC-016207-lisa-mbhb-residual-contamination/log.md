# Research & Verification Log — PC-016207

## 1. Literature Reconnaissance & Benchmark Extraction

- Verified zero prior submissions for `PC-016207` on `OpenRSI-Foundation/physics-commons`.
- Opened and read primary sources directly:
  - LISA Consortium Waveform Working Group (arXiv:2311.01300, Living Rev. Relativ. 28, 9 (2025), Sec. 3.2.2 & Sec. 3.2.3): confirmed exact phrasing of the three open contamination questions (impact on detection/characterization of other sources, most vulnerable source classes, and implied contamination-based accuracy requirements).
  - S. Marsat (arXiv:2612.13688, Dec 2026): extracted exact $z = 1$ aligned-spin MBHB benchmark parameters ($q = 4, \chi_1 = \chi_2 = 0.5, \iota = \pi/3, \beta_L = \pi/6$), IMRPhenomXHM SNRs ($[324, 1953, 3912]$ at $M_z = [10^5, 10^6, 10^7]\,M_\odot$), Table 1 post-fit residual SNRs ($[3.8, 45.3, 88.0]$ medians, 95th percentile up to $388.1$), and sky-mode reversal fractions ($6\text{--}11\%$ at $10^6\,M_\odot$, $45\text{--}55\%$ at $10^7\,M_\odot$).
  - A. Antonelli, O. Burke & J. R. Gair (arXiv:2104.01897): verified block-Fisher LSA formalism (Eqs. 32–44) and identified the non-linear/trans-dimensional/SGWB gaps that our work closes.
  - D. Ferguson et al. (arXiv:2006.04272) & A. Toubiana & J. R. Gair (arXiv:2401.06845): verified single-source indistinguishability criteria and identified the exact Pythagorean duality inverting the Toubiana–Gair orthogonal-error relaxation in a global fit.
  - T. Robson, N. J. Cornish & C. Liu (arXiv:1803.01944) & T. B. Littenberg & N. J. Cornish (arXiv:2301.03673): extracted exact LISA SciRDv1 OMS/acceleration PSDs, 4-year Galactic foreground fit (Eq. 14 & Table 1), and GLASS blocked-Gibbs global-fit architecture.

## 2. Analytical Derivations

- **Theorem 1:** Derived exact Schur-complement global-fit bias identity $\Delta\Theta_W^{\mathrm{sys}} = \widetilde{\Gamma}_{WW}^{-1}(\mathbf{J}_W | P_{\perp,M}\delta h_M)_{aet}$ without weak-coupling approximation, proving exact zero tangent leakage, Pythagorean conservation $\|\delta h_M\|^2 = \|\Delta\Theta_M^{\mathrm{isol}}\|^2_{\Gamma_{MM}} + \rho_{\mathrm{res}}^2$, and the Toubiana–Gair inversion.
- **Theorem 2:** Derived unified stationary-phase master formula for $\kappa_c$, showing exact cancellation of $\dot{f}_c$ against $w_c \propto (\dot{f}_c T_c)^{-1}$ when $\dot{f}_c \ll \dot{f}_r$ (reproducing both narrowband GB Parseval scaling and broadband SOBHB/EMRI Fresnel crossings) and divergence toward $\mathcal{O}(1)$ when $\dot{f}_c \to \dot{f}_r$ (coincident MBHBs).
- **Theorem 3:** Derived exact 3-channel $(a,e,t)$ non-central $\chi^2_{2M_b}(\lambda_{\alpha,b})$ band-summed Whittle likelihood and Schur-projected SGWB bias law showing strictly positive-definite linear-in-$N_M$, quadratic-in-$\rho_{\mathrm{res}}$ stacking.
- **Theorems 4–6:** Derived trans-dimensional RJMCMC ghost-source creation threshold $\rho_{\mathrm{res,crit}} = \rho_{\mathrm{det}}/\kappa_{\mathrm{ghost}}$, exact $(2/m)^{8/5}$ higher-mode ghost chirp-mass mimicry law, non-linear template-capture threshold, contamination-based mismatch requirements $\mathcal{M}_{\mathrm{adm}}$, and time-domain merger-gating mitigation bounds.

## 3. Numerical Engine Construction, Debugging & Diagnostic Findings

1. **Exact 3-Arm LISA TDI-1.5 Verification:** Implemented full single-link transfer functions and deterministic $12\times 24$ Gauss-Legendre sky quadrature; verified $R_a + R_e(0.1\,\mathrm{mHz}) = 0.30000$ (exact $3/10$) and $T$-channel SNR$^2$ suppression of $5.04\times 10^{-7}$ at $1\,\mathrm{mHz}$.
2. **Demodulated Residual Interpolation Catch (Suite 2):** Initial carrier-demodulated linear interpolation of $\delta\tilde{h}_\perp$ across a $2\,\mathrm{mHz}$ window showed $2.2\%$ sagitta error from residual inspiral phase curvature; replaced with exact precomputed TDI sky-transfer interpolation plus direct polarization evaluation, cutting relative error to $5.83\times 10^{-8}$.
3. **Global Matched-Filter Ghost Finder Catch (Suite 4A):** Local Gauss-Newton seeded at $\Delta t_c = 0$ missed the 1PN time-phase offset ($\Delta t_c \approx -154\,\mathrm{s}$) between $(3,3)$ and $(2,2)$, trapping in a zero-overlap trough ($\kappa = 0.0015$). Implementing a vectorized global matched-filter scan over $(M_z, q, \chi_+, \Delta t_c, \Delta\phi_c)$ immediately located the true global ghost peaks: $\kappa_{\mathrm{ghost}}(3,3\to 2,2) = 0.8800$ at $\mathcal{M}_{c,g}/\mathcal{M}_c = 0.4728$, $\kappa_{\mathrm{ghost}}(4,4\to 2,2) = 0.7167$ at $0.3444$ ($q_g = 8$), and $\kappa_{\mathrm{ghost}}(\text{IMR-MR}) = 0.5538$.
4. **Fisher Matrix Conditioning & Spectral-Crossover Discovery (Suite 5A):** Initial unscaled $\Omega_0$ units ($1$ vs. $10^{-12}$) triggered a `LinAlgWarning` (`rcond ~ 1e-22`), and symmetric $q=1$ triggered a singular $\partial_q \eta = 0$ column. Switching to unit-diagonal scaled eigendecomposition (`safe_fisher_inv`) and $10^{-12}$ SGWB scaling eliminated all warnings and revealed the genuine physical **spectral sign crossover** at $f_{\mathrm{cross}} \approx 1.8\,\mathrm{mHz}$: $M_z = 10^7\,M_\odot$ residuals leak into low-$f$ acceleration noise $\eta_{\mathrm{acc}}$ (producing negative bias $\xi = -0.103$ on flat SGWBs but strong positive bias $\xi = +0.156$ on localized $2\,\mathrm{mHz}$ bumps).
5. **GLASS 3-Block Gibbs Convergence Polish (Suite 3A):** Replacing a single 8D coherent proposal (which hit $\hat{R}_{\max} = 1.098\text{--}1.602$ under grid-offset burn-in drift and strong bimodality) with a true GLASS-style 3-block Metropolis-within-Gibbs sampler (4D MBHB$_1$ | 4D MBHB$_2$ | 3D SGWB+PSD), bit-for-bit verified precomputed mode evaluator (`rel_err < 1e-11`), and matched-grid alternating MAP initialization reduced $\hat{R}_{\max}$ to $1.011\text{--}1.021$ across all regimes.
6. **Final Verification:** All 6 suites passed deterministically with exit code 0 and zero warnings (`ALL 6 VERIFICATION SUITES PASSED SUCCESSFULLY in 307.5 s`).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14051#issuecomment-8208953127) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/8db3a675a13493afbdde1e1923f79e4de01ccb52/problems/gravitation/PC-016207-lisa-mbhb-residual-contamination). The review identified a missing cross-source term. Here I give the full projection, equality cases and a test with several correlated parameter blocks. No IMRPhenomXHM or SEOBNRv5HM waveform is used.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
