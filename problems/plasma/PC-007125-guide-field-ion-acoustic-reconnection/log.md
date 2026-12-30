# Research & Verification Log — PC-007125

## 1. Source Verification and Setup Alignment
- Opened and read both the arXiv LaTeX source (`arXiv:2505.08983`) and the 30-page published *Journal of Plasma Physics* PDF (`10.1017/S002237782510113X`) of Li, Liu, and Loureiro (2026), focusing on §2 (Vlasov–Poisson IAI framework), §3 (OSIRIS Harris-sheet parameters: $\omega_{pe0}/\Omega_{ce0}=2$, $n_b/n_0=0.2$, $m_i/m_e=100$, $T_{i0}/T_{e0}\in\{1/50, 1/10, 1\}$), §4.4.1 & Appendix B (initial $T_{i,xx}$ cooling and $E_z$-driven $T_{i,zz} \sim T_e$ heating at $B_g=0$), and Appendix E (sub-ion KAW eddy reconnection estimates and the final paragraph noting persisting wave activity in preliminary $B_g \sim B_0$ runs).
- Opened and verified the full LaTeX source and Supplemental Material §§1–3 of Liu et al. (2025, `arXiv:2407.06020`, *PRL* 134, 155201), extracting the exact strong-guide-field electron-only reconnection scaling across both low-$\beta_e$ KREHM ($\mathcal{R}_{\mathrm{rec}} \sim \sqrt{1+T_i/T_e}\,\rho_s/R$, $u_{\mathrm{out}} \sim \sqrt{\beta_e/2}\,v_{A,e,\perp}$) and $\beta_e \sim 1$ ERMHD ($\mathcal{R}_{\mathrm{rec}} \sim \sqrt{\beta_e/(2+\beta_e)}\,d_i/R$, $u_{\mathrm{out}} \sim \sqrt{\beta_e/(2+\beta_e)}\,v_{A,e,\perp}$), plus critical-balance parallel coherence length $\ell_\parallel \sim \lambda B_g/\delta B_\perp$.
- Verified arXiv metadata/abstracts of Liu et al. (2024, `arXiv:2309.05563`) and Boldyrev & Perez (2012, `arXiv:1204.5809`), and canonical ECDI/MTSI references (Forslund et al. 1970; Lampe et al. 1972; McBride et al. 1972).

## 2. Exact Magnetized Kinetic Theory & Numerical Audits
- Built exact full-harmonic magnetized electrostatic and Galilean-boosted $3\times 3$ Stix electromagnetic Vlasov–Maxwell dispersion solvers using scaled modified Bessel functions $\Gamma_n(b) = I_n(b)e^{-b}$ and Faddeeva $w(\zeta)$.
- **Audit fix 1 (EM determinant scaling):** Raw $\det\mathbf{D}$ grows as $N^4 = (ck/\omega)^4 \sim 10^{10}$ at low $\beta_e$; normalizing by $(1-N^2)^2$ makes the dispersion function $O(1)$ across all $\beta_e$ and verified $\hat{\mathbf{k}}\cdot\boldsymbol{\chi}_e\cdot\hat{\mathbf{k}} = \chi_{e,\mathrm{es}}$ to $2.78\times 10^{-16}$ and EM$\to$ES convergence to $1.81\times 10^{-5}$ at $\beta_e = 10^{-4}$.
- **Audit fix 2 (Gordeyev orbit-curvature cutoff):** Direct unit test at $k_\parallel\rho_e = 1.35$, $k_\perp\rho_e = 5$ revealed a $5.3\times 10^{-4}$ first-period $O((k\rho_e)^{-2})$ curvature residual despite gyro-echo factor $e^{-2\pi^2(1.35)^2} < 10^{-15}$; tightened the unmagnetized fallback threshold to $|k_\parallel|\rho_e \ge 3.0$.
- **Audit fix 3 (Exact marginal drift $\Phi_{\mathrm{IA}}$):** Solving $\mathrm{Re}\,\epsilon = \mathrm{Im}\,\epsilon = 0$ directly on the real axis ($\gamma=0$) avoided lower-half-plane `wofz` overflow and reproduced Li, Liu & Loureiro's exact thresholds $\{0.682, 1.354, 7.188\}$ at $m_i/m_e=100$ while quantifying the proton–electron shift ($2.412\,c_s$ at $T_e/T_i=10$, $m_i/m_e=1836$).
- **Audit fix 4 (Unclipped high-$k$ dissipative negative-energy Bernstein tail):** Widening the $k_1$-scan from $k_{\max}\lambda_{De} = 6$ to $20$ revealed that for $k_1\lambda_{Di} \gtrsim 0.75$, reactive IA–Bernstein coupling is quenched by ion Landau damping, leaving a razor-thin sub-ion-Debye negative-energy Bernstein mode driven weakly by ion dissipation ($\gamma_{\mathrm{diss},1} \propto B_g^{-3}$, dropping $>35\times$ below peak ECDI by $k_1\lambda_{Di} \approx 1.7$ and quenched nonlinearly in 1D PIC).
- **Key theoretical discoveries verified numerically:**
  - Non-monotonic $k_\parallel = 0$ cross-field evolution: weak-field overlap ($\gamma_{\mathrm{IA}}/\Omega_{ce} \gtrsim 1/\pi$) $\to$ reactive ECDI peak ($3.7\times\gamma_{\mathrm{IA}}$ at $\Omega_{ce}/\omega_{pe} = 0.5$, matching Eq. (6) within $4\%$) $\to$ reactive collapse into a $B_g^{-3}$ dissipative negative-energy Bernstein tail at $k_1\lambda_{Di} \gtrsim 0.75$.
  - Finite-$\beta_e$ EM stabilization suppressing low-obliquity MTSI ($k_\parallel/k_\perp \le 0.1$) by $3\text{--}11\times$ while preserving $\ge 94\%$ electrostatic polarization at higher obliquity $k_\parallel/k_\perp \sim 0.4\text{--}1.0$.
  - Parallel-driven IAI exact $\theta=0^\circ$ invariance paired with oblique-wing broadening ($+54\%$ solid-angle growth weight at $\Omega_{ce}/\omega_{pe}=5$, correcting naive "cone narrowing" intuition).
  - Exact strong-guide-field sub-ion eddy convective-gain cutoff $N_{e,\parallel}^{\mathrm{rec}}$ and $N_{e,\mathrm{in}}^{\mathrm{conv}}$ plus cold parallel ion preservation $\Delta T_{i,\parallel}/T_{i0} \ll 1$.

## 3. Nonlinear PIC Simulation Campaigns & Calibration
- Built and verified two C++17 PIC engines: (i) a 2D3V relativistic electromagnetic Yee–FDTD + quadratic B-spline (TSC) Esirkepov charge-conserving PIC code (verified exact Gauss's law error $< 10^{-12}$ and $\nabla\cdot\mathbf{B} < 10^{-13}$), and (ii) a 2D3V spectral-Poisson TSC magnetized-drift PIC code with exact zero-mean velocity centering and 2D angular $(k_\perp, k_\parallel)$ energy diagnostics.
- **Calibration catch 1 (1D $B=0$ trapping & grid aliasing):** In 1D unmagnetized drift PIC at moderate $u_d$, single-mode electron trapping saturates early unless weak $B$ provides Larmor detrapping; moreover, coarse $\Delta x = 0.5\lambda_{De}$ allowed high-$k_1$ cyclotron grid aliasing at $\Omega_{ce}/\omega_{pe} = 2$. Refining to $\Delta x = 0.25\lambda_{De}$ eliminated aliasing and cleanly reproduced the full non-monotonic ECDI peak and complete quenching at $\Omega_{ce}/\omega_{pe} = 5.0$.
- **Calibration catch 2 (Nonlinear parallel-driven heating flip):** 2D parallel-driven PIC across $\Omega_{ce}/\omega_{pe} \in \{0, 0.5, 2, 5\}$ directly confirmed both the surge in oblique+perp wave energy ($36\% \to 87\%$) and the nonlinear anisotropy flip from $T_{i,\parallel} > T_{i,\perp}$ to $T_{i,\perp} > T_{i,\parallel}$.
- **Final Verification:** Packaged all 6 analytical, dispersion, and live compiled C++17 PIC verification suites into `verify_all.py` and verified `ALL 6 VERIFICATION SUITES PASSED`.


## Follow-up to the second review, 31 December 2026 (UTC+8)

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14387#issuecomment-8212575667) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/ce23f4a8b58471724b852bfd2475b8f8c561afff/problems/plasma/PC-007125-guide-field-ion-acoustic-reconnection). This revision separates the component peaks, removes the low-beta extrapolation of Corollary 4 and retracts the asserted corroboration in the old Section 6.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14387#issuecomment-8230740419) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1892ea17a72e4441ca4ac27d50152e906a98b118/problems/plasma/PC-007125-guide-field-ion-acoustic-reconnection). I withdraw the Suite 6C guide-field comparison because ion gyromotion is missing and the perpendicular moment was misidentified. I retain the necessary scale condition only.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
