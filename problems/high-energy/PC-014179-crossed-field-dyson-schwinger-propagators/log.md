# Research and Verification Log — PC-014179

## Phase 1: Primary Literature Extraction (Verbatim Source Inspection)
- Downloaded and inspected full LaTeX sources of all five primary references:
  - `arXiv:2203.00019` (`R-N_v2.tex`, `L-B-L.tex`, `ReviewBib.bib`): verified Ritus–Narozhny conjecture summary, 1–3 loop scaling table, one-loop crossed-field polarization operator Eqs. (146)–(162), and unstable-particle unitarity remarks.
  - `arXiv:2504.02608` (`main.tex`): verified Sec. 3.2B summary of strong-field higher loops and bubble-chain unboundedness.
  - `arXiv:2109.00634` (`paper2021_mass_op_subm.tex`, PRD 105, 033005 (2022)): extracted exact 5-structure mass operator Eq. (16), scalar functions Eqs. (17)–(18), exact dressed electron propagator Eqs. (23)–(24), proper-time representation Appendix A, and Sec. IV discussion of the $\slashed{k}k^\mu$ vertex cancellation hypothesis.
  - `arXiv:2003.06909` (`PRD_QED_revision_final_arxiv_v4.tex`, PRD 102, 053005 (2020)): extracted exact 1-loop polarization eigenvalues Eqs. (A2)–(A10), asymptotic constants $K_{1,2}$, $\mathcal{M}^{(0)}$, $\delta\mathcal{M}^{(\mathrm{II})}$, $C_{1,2}^{(\mathrm{III})}$, and scale hierarchy Table II.
  - `arXiv:2006.15370` (`VC_Laser.tex`, PRD 102, 076018 (2020)): extracted exact generalized Ward identity for the 1-loop vertex in a plane wave, light-cone decomposition $(\Gamma_q, \Gamma_-, \Gamma_{\perp,j})$, covariant $R_\xi$ gauge dependence Sec. IV, and LCFA/CCF expressions Eqs. (55)–(65).

## Phase 2: Analytical Derivations and Structural Catch
- Established the exact CCF identity $\frac{e^2(\gamma F^2 p)}{m^4\chi^2} = \frac{m^2\slashed{k}}{k\cdot p}$ and verified the factor $1/2$ in the Ritus eigenfunction prefactor $[1 - \frac{e\slashed{k}\slashed{a}}{2(k\cdot p)}\varphi]$.
- Derived the exact non-perturbative background-field LKF transformation (strictly $F$-independent) and exact Ritus-basis Ward–Takahashi identity $l_\mu\Gamma^\mu_{\mathrm{full}} = I D(p,F) - D(p',F)I$.
- **Critical analytical catch (correcting the heuristic $\slashed{k}^2=0$ argument in `2109.00634` Sec. IV):** Although the dominant self-energy term inside the numerator of $S^c_{\mathrm{dom}}(q,F)$ vanishes against $\slashed{k}$, the bare $\slashed{q}$ numerator gives $\slashed{k}\slashed{q}\slashed{k} = 2(k\cdot q)\slashed{k} \neq 0$. Therefore $\Lambda^{\mu\,(k)}_{\mathrm{WTI}} \propto k^\mu\slashed{k}$ does **not** decouple in covariant $R_\xi$ gauges (Feynman, Landau, Yennie); it decouples identically **only** in background-aligned light-cone gauge $k\cdot a = 0$ where $D^{\mathrm{LC}}_{\mu\nu}k^\nu = \epsilon^{(1,2)}_\nu k^\nu = 0$.
- Proved that dropping $\Lambda^{\mu\,(k)}_{\mathrm{WTI}}$ in $\Pi^{\mu\nu}_{\mathrm{bare}}$ causes constructive electron+positron addition in the pair channel ($0 < x < 1$, exact weight $9/20$), generating a non-local $\chi_l$-dependent UV-divergent Ward violation.
- Derived the exact soft-bubble eikonal resummation of the transverse vertex: perturbative $r$-bubble expansion breaks down as $\alpha g^r$ at $g\sim 1$, whereas resumming the dressed photon reduces it to $-\frac{3\alpha}{4\pi}\ln^2 g$ due to cancellation of $u^{\prime -2}$ by two soft electron propagators.
- Proved the Exact Phase-Factorization Theorem by shifting $p_+ \to \tilde{p}_+ + \frac{M(\chi_p)}{2p_-}$, yielding closed coupled integral equations for $(M(\chi), \Pi_1(\chi_l), \Pi_2(\chi_l))$ with exact mutual back-reaction.

## Phase 3: Numerical Implementation, Bug Catches, and Independent Verification
- **Bug catch 1 (contour deformation at $\operatorname{Re} z < 0$):** Initial single-ray contour $\sigma = t e^{-i\pi/6}$ suffered exponential blow-up for negative $\operatorname{Re} z$ (arising from weak-field $\operatorname{Re}\Pi_{1,2} < 0$ and tachyonic $\operatorname{Re} M < 0$), and switching at $\operatorname{Re} z = 0$ introduced rapid oscillations along $\sigma = it$ when $|\operatorname{Im} z| \gg |\operatorname{Re} z|$ (e.g. $\arg z \approx -95^\circ$). Fixed via optimal two-sector analytic continuation split at $\arg z = -2\pi/3$ ($\operatorname{Re} z = \sqrt{3}\operatorname{Im} z$), guaranteeing strict decay rate $\ge \frac{1}{2}|z|t + t^3/3$ across the entire lower half-plane $\operatorname{Im} z \le 0$ and exact Stokes Airy continuation in Sector 2.
- **Bug catch 2 (low-$\chi$ synchrotron scaling):** Extrapolating $\operatorname{Im} M(\chi)$ below $\chi_{\min}$ as $\chi^2$ created a spurious causal violation in `complex_pole`; correcting to the exact classical synchrotron scaling $\operatorname{Im} M \propto -\chi^1$ (while $\operatorname{Re} M \propto \chi^2$) restored exact causality ($\max\operatorname{Im} z_0 \le 2\times 10^{-11}$) across $\chi \in [10^{-2}, 10^{14}]$.
- **Bug catch 3 (IEEE-754 branch cut on `-x + 0j` and endpoint derivative singularity):** Enforcing $\operatorname{Im} z \le -10^{-30}$ in Sector 2 avoided `+pi` angle jumps on real negative arguments, and cubic substitution $x = t^3$ eliminated the $x^{2/3}$ endpoint quadrature error in Suite 2 (matching $9/20$ to $< 10^{-14}$).
- **Discovery & verification of Regime C saturation and unitarity breakdown:** Direct numerical solution of the coupled DSEs uncovered that $\Pi_{1,2}(\chi_l)$ decouples from $\chi_l^{2/3}$ at $\chi \gtrsim \alpha^{-6} \approx 6.6\times 10^{12}$ onto the exact logarithmic law $-\frac{m^2}{3\pi\alpha^3(C^{(\mathrm{III})})^2}\ln(\alpha^6\chi_l)$ (verified to $2.6\times 10^{-4}$), whose strictly positive imaginary slope $+3.4456\times 10^4 i$ forces an exact optical-theorem violation ($\operatorname{Im}\Pi_{1,2} > 0$) at $\chi_l^{\mathrm{crit}}(1) = 5.494\times 10^{16}$ and $\chi_l^{\mathrm{crit}}(2) = 1.298\times 10^{16}$.
- **Final 5-suite verification:** Executed `verify_all.py` end-to-end (`ALL 5 SUITES PASSED` in 26.70 s), recording full stdout in `verification_output.txt`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13424#issuecomment-8203702458) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1cc49fe95f6100aef5d9ee0505abb71e0796b17b/problems/high-energy/PC-014179-crossed-field-dyson-schwinger-propagators). The review identified a coarse-grid error, a coupled/uncoupled ambiguity and a surrogate integral. I recomputed both zeros and fixed-coordinate comparisons on seven meshes.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13424#issuecomment-8232831893) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/high-energy/PC-014179-crossed-field-dyson-schwinger-propagators). This replaces the earlier χ-only precision claim. The definition below includes the inner integrations, subtraction and proper-time cutoff.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
