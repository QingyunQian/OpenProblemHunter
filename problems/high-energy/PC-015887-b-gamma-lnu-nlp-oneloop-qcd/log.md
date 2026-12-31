# Research Log — PC-015887

**Problem**: One-loop QCD corrections to the subleading-power contributions to the $B \to \gamma\ell\nu$ form factors (`PC-015887`, `high_energy`).

## Chronological Derivation & Verification Log

### Phase 1: Literature Verification & Exact Convention Locking
1. Opened and verified all primary arXiv sources directly from their LaTeX sources:
   - Cui, Shen, Wang, Wei, arXiv:2308.16436 (Eur. Phys. J. C 85, 1052 (2025)) — primary reference posing the open problem, Table 1 inputs, Table 2 benchmarks, Eq. (24)/(26) Twist-2 NLO, Eq. (27)–(28) higher-twist LCSR, App. B photon LCDAs, Eq. (10) differential rate.
   - Beneke, Braun, Ji, Wei, arXiv:1804.04962 (JHEP 07 (2018) 154) — canonical non-double-counted NLP factorization classification and exact EOM relations.
   - Wang, Shen, arXiv:1803.06667 (JHEP 05 (2018) 184) — Twist-2 NLO LCSR, higher-twist photon DA anomalous dimensions (Sec. 5.1), 3PHT power counting $\mathcal{O}((\Lambda/m_b)^{5/2})$.
   - Wang, arXiv:1606.03080 (JHEP 09 (2016) 159) — leading-power one-loop SCET jet diagrams $A_1$–$A_4$ and soft-overlap dispersion sum rules.
   - Braun, Ji, Manashov, arXiv:1703.02446 (JHEP 05 (2017) 022) — three-particle $B$-meson LCDA twist-3/4 operator definitions and Appendix C evolution kernels $H^{22}, \overline{H}^{22}$.
   - Janowski, Pullin, Zwicky, arXiv:2106.13616 (JHEP 12 (2021) 008) — $B \to \gamma$ sum rules and NLO local OPE terms.
   - Beneke, Rohrwild, arXiv:1110.3228 (Eur. Phys. J. C 71, 1818 (2011)); Beneke, Kiyo, Yang, arXiv:hep-ph/0402241 (Nucl. Phys. B 692, 232 (2004)); Huang et al., arXiv:2611.18202.
2. Locked light-cone conventions ($n^2 = \bar n^2 = 0$, $n\cdot\bar n = 2$, $p_\gamma = E_\gamma \bar n$, $x = 2 E_\gamma / m_b$, $F_V = \frac{Q_u m_B}{2 E_\gamma} R + \xi + \Delta\xi$, $\hat F_A = \frac{Q_u m_B}{2 E_\gamma} R + \xi - \Delta\xi$, $F_A = \hat F_A + Q_\ell f_B / E_\gamma$).
3. Proved an exact algebraic **off-shell $k^2 \neq 0$ double-counting theorem** resolving the discrepancy between arXiv:2308.16436 Eq. (22)–(23) (which sets $k^2 = 0$ prior to expanding $(p-k)/(p-k)^2$) and arXiv:1804.04962 Eq. (3.5): when $k^2 = \omega (n\cdot k) - k_\perp^2$ is retained before expansion, the $+n\cdot k/(2 E_\gamma \omega)\,(\slashed{\bar n}/2)$ numerator term cancels identically against the denominator expansion, leaving purely the $k_\perp^2$ twist-4 operator $g_+(\omega)$ plus the genuine local $\slashed n/(4 E_\gamma)$ term.

### Phase 2: One-Loop Symbolic Computations for Mechanisms (A)–(D)
4. **Mechanism (B) ($Q_b$ heavy-quark photon emission)**: Built $D$-dimensional Dirac/Passarino–Veltman algebra engine (`D = 4 - 2\epsilon`, general $R_\xi$ QCD gauge). Initial bug in antiquark propagator routing and Clifford product sign was caught immediately by the $D$-dimensional QED Ward identity $p_\mu \mathcal{M}^\mu = 0$ and fixed. Derived exact UV/IR-finite 1-loop matching functions $C_V^{(b,1)}(x)$ and $C_A^{(b,1)}(x)$ in physical $f_B$: verified exact $\xi_{\rm QCD}$ independence, exact $x \to 0$ soft-photon Low-theorem limits ($C_V^{(b,1)}(0) = 0, C_A^{(b,1)}(0) = +6$), exact $x \to 1$ smoothness, and the newly induced 1-loop symmetry-preserving piece $\xi_b^{(1)} = \frac{1}{2}(C_V^{(b,1)} - C_A^{(b,1)})\Delta\xi_b^{(0)}$.
5. **Mechanism (A) (Local hard-collinear propagator expansion $\Delta\xi_{\rm hc}$)**: Computed exact 1-loop hard function $C_{\Delta\xi,\rm hc}^{(1)}(x, \mu_h)$ and hard-collinear jet function $J_{\Delta\xi,\rm hc}^{(1)}(2 E_\gamma\omega, \mu_{hc})$ separately in $D = 4 - 2\epsilon$. Verified zero $1/\epsilon^2$ cusp pole, QCD gauge invariance `(0, 0)`, exact Catani IR pole cancellation, exact 1-loop scale-independence $+\frac{1}{2} - 2 + \frac{3}{2} = 0$ with $K^{-1}(\mu)$ ($\tilde f_B$), single-log LL RG factor $U_{\Delta\xi}(\mu_h, \mu_{hc}) = (\alpha_s(\mu_{hc})/\alpha_s(\mu_h))^{-C_F/(2\beta_0)}$, and a newly induced 1-loop symmetry-preserving hard term $\xi_{\Delta\xi,\rm hc}^{(1)}$ (`HC = 0`, UV/IR finite).
6. **Mechanism (C) ($1/m_b$ HQET $b$-quark field expansion)**: Verified exact all-orders-in-$\epsilon$ RPI jet identity $J_{\rm hqe}^{(1)} = J_\perp^{(1)}$ for $i\slashed D_{s,\perp}/(2 m_b)$, derived exact RPI-derivative hard matching $x \partial_x C_\perp^{(1)}(x, \mu_h)$ for $i\bar n\cdot D_s/m_b$, opposite-chirality form factor $F_2^{(1)}(x)$, chromomagnetic matching $c_{\rm mag}(\mu_h)$, and a newly induced $1/m_b$ symmetry-breaking contribution $\Delta\xi_{[\phi_+]}^{(1)}$ with exact `0/eps^2 + 0/eps` finiteness and exact $3 - 5 + 2 = 0$ hard + HC + soft scale cancellation.
7. **Mechanism (D) (Non-local propagator expansion & 2-particle twist-4 $g_+(\omega)$)**: Computed exact $D$-dimensional 1-loop HC jet functions via $-\Box_k$ for $g_+(\omega)$ and via $\mathcal{O}(n\cdot k/(2 E_\gamma\omega))$: $J_{g_+}^{(1)} = J_\perp^{(1)} + \frac{\alpha_s C_F}{4\pi}(\frac{1}{\epsilon} + 3 - L_p)$ (on-shell EOM-subtracted; raw off-shell $k_\perp^2$ gives $+\frac{4}{\epsilon} + 5 - 4 L_p$, with the difference matching $\mathcal{O}(n\cdot k)$ jet $\frac{3}{\epsilon} + 2 - 3 L_p$ identically).

### Phase 3: Mechanism (E) Three-Particle Higher-Twist $B$-LCDAs ($\Phi_3, \Psi_4, \widetilde\Psi_4$)
8. Proved by SCET soft-collinear decoupling that twist-3 $\Phi_3(\omega_1, \omega_2)$ inherits exact LP hard and jet functions $C_\perp(x,\mu_h)$ and $J_\perp(2 E_\gamma\omega_1, \mu_{hc})$.
9. Constructed full 11-diagram $D$-dimensional SCET Wilson-line engine for twist-4 $\widetilde\Psi_4(\omega_1,\omega_2)$ ($G_{\perp\perp}$). Initial errors (using full heavy-quark vertex instead of SCET collinear Wilson line $W_{hc}$, omitting $-(\omega/2)\slashed n$ in $P_{1,\ell}, P_{12,\ell}$ and $\mathcal{O}(q_\perp)$ shifts, and self-energy sign) were caught via LP diagram-by-diagram calibration against arXiv:1606.03080 (`A1, A2, A3, A4` summing to $2/\epsilon^2 - 2 L_1/\epsilon + L_1^2 - \pi^2/6 - 1$) and fixed.
10. All 11 diagrams for $\widetilde\Psi_4$ satisfy $F_V = F_A$ identically, yield $1/\epsilon^2 = 2 C_F + 0\cdot C_A$, and the non-$L_1$ $C_F$ $1/\epsilon$ pole reproduces the dual Braun–Ji–Manashov (`1703.02446`) evolution kernel $2(H^{22}_{qh} + \frac{5}{4})$ acting on $1/(\omega_1(\omega_1+\omega_2))$ to **exact literal zero symbolic residual** for all $r = \omega_2/\omega_1 > 0$.

### Phase 4: Mechanism (F) Higher-Twist Photon-LCDA Resolved-Photon NLO
11. Constructed an exact 3-master IBP reduction $\{A_0(1), B_0(R_1), B_0(R_2)\}$ for the 1-mass triangle family $I(a,b,c; R_1, R_2)$. An initial spurious $+I(1,1,1)$ term in $I(2,1,1)/I(1,2,1)$ and an $\mathcal{O}(\epsilon^1)$ $\ln^2(1-R)$ sign in $B_0(R)$ were caught by direct 30-digit `mpmath` Feynman-parameter checks and corrected to $< 10^{-20}$ relative error.
12. Verified Twist-2 $\phi_\gamma$ 1-loop amplitude (`-W + B + S`, `Box = 0`) matches arXiv:2308.16436 Eq. (24) to **exact literal zero symbolic residual**, and spectral density matches Eq. (26) to $4 \times 10^{-9}$.
13. Derived exact symbolic 1-loop Twist-3 chiral-even kernel $T_3^{(1)}(r_1, r_2, r_3, L_\nu)$ for $\psi^{(v)}$ ($F_A$) and $\psi^{(a)}$ ($F_V$), proving an exact threshold-delta mass-shift splitting theorem $(8 + 6 L_\nu) m_b^2 \partial_{m_b^2} B_{\rm LO}$ that captures the $\delta(s - m_b^2)$ endpoint spike where $\psi^{(v)}(1) \neq 0$.
14. Derived exact $D$-dimensional $-\frac{1}{16}\Box_q[(p\cdot q)\Pi_{\rm tw2}^{\rm bare}]$ operator relation for Twist-4 $\mathbb{A}(u)$ (including the $\mathcal{O}(\epsilon)\times 1/\epsilon$ rational term from $2 D = 8 - 4\epsilon$) and the companion Twist-4 $\bar h_\gamma(u)$ amplitude, implementing an exact IBP-in-$s$ dispersion evaluator free of numerical $\partial_s^2$ noise.
15. Discovered and corrected a dimensional misprint in the published triple-pole Borel formula of arXiv:2308.16436 Eq. (27): the boundary derivative term $+\frac{1}{\kappa_0}\frac{d}{d\kappa_0}\rho^b(\kappa_0)$ must be $-\frac{\kappa_0}{m_b^2 - q^2}\frac{d}{d\kappa_0}\rho^b(\kappa_0)$, verified to $2.4 \times 10^{-8}$ against exact $-\frac{1}{16}\Box_q$ and consistent with arXiv:1803.06667 Eq. (4.3).

### Phase 5: Consolidated Phenomenology & Verification Packaging
16. Assembled deterministic 8-suite verifier `verify_all.py` covering all symbolic identities, numerical master checks, exact invariance/limit tests, and full Belle II phenomenology ($\Delta\mathcal{B}(E_{\rm cut})$, $\mathcal{R}(2.0, 1.5)$, and extracted $\lambda_B(1\,\mathrm{GeV})$ across Exponential, Local-Duality, and Two-Parameter BJM $B$-LCDA models).
17. Fixed an initial normalization factor typo in the Local-Duality model (`5/w0^2` with `w0 = 2.5 lambda_B`), confirmed all 8 suites pass cleanly with output archived in `verification_output.txt`, exported the full redacted session transcript, verified `SHA256SUMS`, zero-leak checks, and repository CI checks.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14232#issuecomment-8210782358) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/816de6d2621eb8c0e907d025dff06e28f270b57c/problems/high-energy/PC-015887-b-gamma-lnu-nlp-oneloop-qcd). The review located the wrong constant in mech_D_E. The audit computes the exact rational difference before expansion and reruns all conditional tables with two photon-energy quadratures. No diagram calculation or Ward-identity verification is represented by these tests.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14232#issuecomment-8233329214) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/888098a4a22d0ed9d4b57888b54df5b9b60ac80f/problems/high-energy/PC-015887-b-gamma-lnu-nlp-oneloop-qcd). The previous audit took the rational functions as inputs. The new script starts from the open chains in the original calculation, generates the longitudinal and transverse coefficients separately and compares two reductions of all 133 integral indices. The numerical audit switches the adjoint and magnetic inputs independently and restores each changed block in turn.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
