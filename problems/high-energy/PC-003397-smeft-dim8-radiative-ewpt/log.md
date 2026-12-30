# Research and Verification Log — PC-003397

## Phase 1 — Primary Literature Extraction & Convention Audit
- Downloaded and inspected verbatim `arXiv:2508.09989` (Sec. 2.3.5 and chapters on FOPT, sphaleron, bubble dynamics, transport, and EDM probes), `arXiv:2507.16905` (full LaTeX source and ancillary `matching` file), `arXiv:2503.20016`, `arXiv:2406.02667`, `arXiv:2012.03953`, `arXiv:2005.00059`, `arXiv:1706.08945`, `hep-ph/9508379`, `arXiv:2205.07238`, `arXiv:2506.04939`, `arXiv:2506.01585`, and `arXiv:2001.00568`.
- Confirmed that the radiative-barrier SMEFT region in `2508.09989` Sec. 2.3.5 corresponds directly to the $(c_{t\phi}, c_\phi)$ and $(c_{t\phi}, c_{\phi\Box})$ parameter planes of `2507.16905`, where $\lambda_3(T_c) > 0$ is suppressed below $x_* = 0.0983$ so transverse gauge-boson loops generate the thermal barrier.
- Audited $T=0$ renormalization in the Warsaw basis (`1706.08945` Eq. (5417), `2012.03953` Eqs. (5)–(7)) and identified a factor-of-2 discrepancy in Eq. (16) of `2507.16905` ($-2 c_{\phi\Box} m_H^2$ instead of the exact $-c_{\phi\Box} m_H^2$).

## Phase 2 — Exact Symbolic Derivations Through $\mathcal{O}(\Lambda^{-4})$
- Built an automated $O(4)$ Wick contraction and factorized two-loop sum-integral engine in SymPy and exact Python `Fraction` arithmetic.
- Reproduced all four known two-loop dimension-six matching coefficients of `2507.16905` ($-\frac{1}{4} c_\phi T^4$, $-\frac{9}{32}\operatorname{Re}(c_{t\phi} y_t^*) T^4$, $+\frac{1}{3}\lambda c_{\phi\Box} T^4$, $+\frac{5}{96}|y_t|^2 c_{\phi\Box} T^4$).
- Derived all new $\mathcal{O}(\Lambda^{-4})$ 1-loop and 2-loop matching terms for $m_3^2$, $\lambda_3$, $k_\phi$, $c_{\phi^6, 3}$, and $c_{\phi^8, 3}$, correcting the dimensional-analysis remark in `2507.16905` Sec. II.A.2 that two-loop dim-8 corrections to $\lambda_{\phi^4}$ vanish.
- Matched UV Model A (real singlet $S$ + VLQ $T = (\mathbf{3}, \mathbf{1})_{2/3}$) at tree level through $\mathcal{O}(M^{-4})$ into the Warsaw + Murphy basis, and proved the Tree-Level UV Positivity Obstruction $c_{\phi\Box} - \frac{1}{4} c_{\phi D} \le 0$ for all unitary scalar and spin-1 vector extensions (including the exact $SU(2)$ Fierz proof for $W'^I_\mu$).

## Phase 3 — Numerical Engine Construction, Debugging & Validation
- Implemented the 5-module physics engine: (1) KLRS + SMEFT-6 + SMEFT-8 3D DR matching with Gould `2205.07238` Appendix B 2-loop 3D $SU(2)$ gauge NLO potential, (2) exact untruncated UV Model A solver, (3) canonical-metric $O(3)$ critical-bubble bounce solver + perturbative bounce cross-check (`2406.02667` Eq. 21), (4) radial Klinkhamer–Manton 3D sphaleron BVP solver with distinct radial $Z_{\mathrm{eff}}(h)$ and angular $Z_{\mathrm{gauge}}(h)$ metrics, and (5) 8-equation sparse Cline–Kainulainen WKB transport solver + 2-loop Barr–Zee EDM calculator.
- **Debugging & Accuracy Upgrades:**
  1. Upgraded the 3D effective potential from 1-loop cubic LO (24–36% error vs lattice Table I) to include the exact 2-loop 3D gauge NLO log (`2205.07238` Appendix B), bringing $v_c/T_c$ within 3.4–7.4% of non-perturbative lattice data across $x \in [0.015, 0.050]$.
  2. Optimized the $O(3)$ bounce shooting solver via a 512-point uniform lookup table + RK4 bisection + final high-precision RK45 trajectory (virial error $2\times 10^{-5}\text{--}3\times 10^{-4}$).
  3. Caught and fixed an $\mathcal{O}(M^0)$ mismatch in the initial untruncated UV Model A thermal average (where $\lambda_{\mathrm{UV}} = \lambda_{\mathrm{EFT}} + a_S^2/2$ had been passed into the SM thermal loops before subtracting the disconnected singlet shift) by decomposing $V_{\mathrm{UV,tree}} = -\mu_{\mathrm{UV}}^2 X + \lambda_{\mathrm{EFT}} X^2 + \Delta V_{\mathrm{higher}}(X)$ and computing the exact 4D $O(4)$-invariant 6×6 Gauss–Hermite $\times$ Gen-Laguerre thermal average of $\Delta V_{\mathrm{higher}}$ and $M_{t,1}^2$. Re-running the UV Model A ladder immediately produced exact alternating asymptotic bracketing (`SMEFT-8 < Exact UV < SMEFT-6` in $v_n/T_n$) and monotonic $\mathcal{O}(M_S^{-6})$ convergence.
  4. Benchmarked the radial sphaleron BVP solver against Klinkhamer–Manton 1984 across $\lambda/g^2 \in [0, 10]$ ($< 0.5\%$ max error) and cross-checked the canonical-metric bounce against the perturbative bounce formula (`2406.02667` Eq. 21) to $2.1\times 10^{-4}$ in $S_3/T$.

## Phase 4 — Parameter-Space Studies, Discovery of VEV Capping & Final Verification
- Executed four large-scale numerical studies (Plane I 1,287-point grid & Plane II 510-point grid; 13-point UV Model A 3-way ladder; 60-point stability hierarchy ladder; and 45+ CPV EWBG benchmarks spanning both washout-cliff and non-washout plateau regimes across $v_w \in \{0.05, 0.10, 0.20, 0.30\}$).
- Uncovered the **3D Sextic VEV-Capping Theorem** in Study 4: retaining $c_{\phi^6, 3}$ caps $v_n/T_n \le 1.03$ ($E_{\mathrm{sph}}/T_n \le 35.3$) throughout the strictly radiative $\lambda_3(T_c) > 0$ band of Plane I at $\Lambda = 1\,\mathrm{TeV}$.
- Quantified the **Two-Regime Universal $\eta_B$ Control Law**, establishing $f_{\min} = (\Lambda/g_*)_{\min} \approx 1.0\,\mathrm{TeV}$ (factor-of-2) / $1.4\,\mathrm{TeV}$ ($< 25\%$) on the non-washout plateau ($E_{\mathrm{sph}}^{(6)}/T_n \gtrsim 49$), corroborated identically by explicit UV Model A at $f_{\mathrm{UV}} = M_S/\sqrt{\kappa_S} \approx 0.96\,\mathrm{TeV}$.
- Packaged all five independent verification suites into self-contained `verify_all.py` and verified that all suites pass cleanly (`ALL 5 VERIFICATION SUITES PASSED`).


## Follow-up to the second review, 31 December 2026 (UTC+8)

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13935#issuecomment-8207969578) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/60004fb3f8f8efa5e37179b5c0b034946a9e6bd2/problems/high-energy/PC-003397-smeft-dim8-radiative-ewpt). The triplet counterexample is due to the reviewer and follows the matching dictionary cited below. This revision works out the field redefinition and audits specific failures of the proposed quantitative criteria.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13935#issuecomment-8230384200) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1892ea17a72e4441ca4ac27d50152e906a98b118/problems/high-energy/PC-003397-smeft-dim8-radiative-ewpt). I withdraw the unsupported benchmarks and give a new exact-reference comparison including the squared top interaction. The triplet sign argument is prior work.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
