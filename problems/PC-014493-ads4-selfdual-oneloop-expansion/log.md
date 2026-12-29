# Derivation and Verification Log for PC-014493

## Phase 1: Source Verification and Convention Lock
- Opened and inspected the full LaTeX sources of all three primary references:
  - Chowdhury et al., *Light-cone actions and correlators of self-dual theories in $\mathrm{AdS}_4$*, JHEP 01 (2025) 172 (`https://arxiv.org/abs/2411.04172`), including light-cone actions (Section 2), half-space Feynman rules (Section 3), boundary terms (Appendix A), and alternative light-cone coordinates (Appendix B).
  - Gomez, Lipinski Jusinskas, Lipstein, and Lopez-Arcos, *All-multiplicity $\mathrm{AdS}_4$ correlators in the self-dual sector* (`https://arxiv.org/abs/2610.32957`), locking down the exact tree-level perturbiner recursions, merged momenta/polarizations, differential vertex operators $V_{A|B} = X_{A|B}\mathcal{D}_{A|B}$, and color-kinematics duality / double copy (Sections 2–5).
  - Doran, Monteiro, and Wikeley, *On the anomaly interpretation of amplitudes in self-dual Yang-Mills and gravity*, JHEP 07 (2024) 139 (`https://arxiv.org/abs/2312.13267`), locking down the exact flat-space one-loop all-plus amplitudes (eqs. (3.1)–(3.2)), light-cone non-local actions (eqs. (3.18)–(3.19)), Fradkin–Tseytlin–Paneitz operator $\Delta_4$, and Weyl-invariant curved-space conjectures (eqs. (5.6)–(5.7)).

## Phase 2: Exact One-Loop Functional Determinant and Half-Space Calculation
- Formulated the exact one-loop generating functional $W_{\mathrm{1-loop}}^{(\eta)}[\Phi_{\mathrm{bdry}}] = -\mathrm{Tr}\log(1 + G_\eta \circ \mathcal{K}[\Phi_{\mathrm{cl}}])$ dressed by the exact tree-level perturbiner $\Phi_{\mathrm{cl}}$ (Theorem 1).
- Specified boundary-covariant dimensional regularization in $D = 4 - 2\varepsilon$ ($d = 3 - 2\varepsilon$ boundary dimensions + $1$ radial dimension, equivalent to FDH/$\vec\mu$-shift regularization) and general homogeneous method-of-images loop propagators $G_\eta$ ($\eta = -1$ Dirichlet, $\eta = +1$ Neumann).
- Derived the exact Schwinger/heat-kernel representation of the 2-point SDYM bubble for arbitrary $(E_1, E_2, k)$:
  - Verified exact flat-space vanishing ($0$) on $z_1, z_2 \in (-\infty, \infty)$ with $E_2 = -E_1$.
  - Discovered that in half-space ($z > 0$), the $(+,+)$ direct-direct sector reduces via an exact total derivative to a pure boundary term $-\frac{k_w^2 k}{384\pi^2}$, independent of $E_1, E_2$.
  - Evaluated the $(-,-)$ double-image sector in closed hypergeometric form via modified Bessel functions $K_{3/2-\varepsilon}(ku)$ and $K_{1/2-\varepsilon}(ku)$, obtaining the exact boundary UV pole $-\frac{k_w^2(E_1+E_2)}{768\pi^2\varepsilon}$ and exact logarithmic branch cuts $\log(E_a + k)$.
  - Evaluated the $(+,-)+(-,+)$ single-image mixed sector via exact $(u, v)$ momentum-space integration plus the $\mu^2$-shift, proving UV finiteness ($c_1^{\mathrm{mix}} \equiv 0$) and discovering the exact closed-form weight-2 dilogarithmic function $\Phi_2(E_1, E_2, k)$ weighted by $S_1 S_2 (3 E_1 E_2 + k^2)$. Cross-checked against independent heat-kernel numerical quadrature and verified Landen's identity and $k \to 0$ smoothness.

## Phase 3: Higher Multiplicities ($n = 3, 4$, Arbitrary $n$), DMW Comparison, and SDG Double Copy
- Proved the Witt-index obstruction ($\lfloor 3/2 \rfloor = 1 < 2$) showing that no choice of light-cone coordinates can preserve $\langle q_u^2 \rangle = 0$ on half-space, matching the bulk-unitarity / AdS optical theorem consequence of non-vanishing single-minus tree correlators.
- Proved all-$m$ heat-kernel UV power counting $T^{(m-5)/2+\varepsilon}$ for SDYM, exact cancellation of the $m = 3$ 1PI triangle leading UV divergence by adjoint color antisymmetry $f^{a_1 a_2 a_3}$, and universal renormalization of all $n \ge 2$ via a single local boundary counterterm $\propto \frac{C_A}{\varepsilon}\int_{z=0} d^3x\,\mathrm{Tr}(\Phi\,\partial_z\partial_w^2\Phi)$ using the exact perturbiner identity $\partial_z \Phi_{1\cdots N}(0) = \mathcal{C}_{\mathrm{tree}}(1^+,\dots,N^+,(N+1)^-)$.
- Proved that at $n \ge 4$, UV-finite double-tree bubbles $B^{(\eta)}(P_1, P_2)$ cancel all spurious poles $S_{P_1}^{-1} S_{P_2}^{-1}$ identically and contribute irreducible weight-2 dilogarithms $\Phi_2$, falsifying any tree-like rational amplitude expansion and demonstrating that the DMW Weyl-invariant action captures only the rational $\mu^2$-evanescent flat-space anomaly.
- Evaluated the exact 4-point DMW correlator on $\mathrm{AdS}_4$ and verified exact cancellation of spurious poles and exact reproduction of the flat-space residue; verified the exact 4-point flat-space $\mu^4$ ($\frac{1}{3}$) and $\mu^8$ ($\frac{1}{120}$) anomaly prefactors.
- Derived the exact 2-point SDG bubble: integrand-level vertex factorization $\mathcal{V}_a^{\mathrm{SDG}} = \hat{X}(K_a,\ell_a)\hat{\mathcal{D}}_{K_a|\ell_a}$, exact $(++)$ half-space boundary term $-\frac{59}{7680\pi^2} k_w^4 k$, exact general-$(E_1, E_2)$ UV pole $-\frac{13}{2560\pi^2\varepsilon} k_w^4(E_1+E_2)$, vanishing mixed UV pole $c_1^{\mathrm{mix,SDG}} \equiv 0$, and exact on-shell $(-,-)$ MS-bar constant $-\frac{853}{19200}$. Tested the sector-wise integrated prescription (prediction corrected below) via the invariant ratio $1$ (SDYM) vs $\frac{59}{78}$ (SDG) vs $\frac{16}{9}$ ($\mathcal{D}_{1|2}^2$ prediction).

## Phase 4: Independent Full Replay Verification
- Executed the standalone verification suite `verify_all.py` covering all five test groups (`TEST 1` through `TEST 5`) with 100% pass rate and recorded full stdout in `verification_output.txt`.
- Generated redacted trajectory `trace/session_trajectory_redacted.jsonl`, computed `SHA256SUMS`, ran zero-leak audit and repository integrity check `scripts/check_repo.py` (`ALL CHECKS PASSED`).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11116#issuecomment-8147579357). The result concerns the two-point kernels and the specified sector-wise test only. No exclusion of expansions with arbitrary AdS-specific terms or of an integrated rule for summed correlators is claimed.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11116#issuecomment-8160356404) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/6e74479d2bc66326942bc6a37d4f0f690330bebb/problems/PC-014493-ads4-selfdual-oneloop-expansion). Corrected the sign of the derivative in §6.2, derived it from the light-cone momenta and checked its composed action on monomials. The kernel calculation is unchanged.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
