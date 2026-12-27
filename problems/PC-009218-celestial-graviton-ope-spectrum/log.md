# Research and Verification Log — PC-009218 (PC-9218)

1. **Literature inspection and exact conventions:**
   - Retrieved and inspected primary LaTeX sources of Zhu (`2606.24285`), Surubaru–Zhu (`2501.05805`), Liu–Liu–Ma (`2606.20433`), Liu–Ma (`2512.05882`), Ball–Hu–Pasterski (`2309.16602`), Calkins–Pate (`2601.04329`), Fan (`2311.11345`), Hu–Lippstreu–Spradlin–Srikant–Volovich (`2203.04255`), Mandal–Misra–Paul–Roy (`2410.13969`), Melton–Sharma–Strominger (`2312.07820`), Guevara–Himwich–Miller (`2506.05460`), Himwich–Pate (`2505.09499`), and Fan–Fotopoulos–Stieberger–Taylor–Zhu (`2108.10337`).
   - Verified zero competing submissions on Physics Commons for `PC-9218` and `PC-009218`.

2. **First-principles analytic derivations:**
   - Derived the exact $4\times 4$ translation Ward identity determinant $\det(q_1, q_2, q_3, q_4) = -4i\,z_{13}z_{24}\bar z_{13}\bar z_{24}(z-\bar z)$ and re-derived the Mellin four-graviton MHV amplitude in all three 4D scattering channels directly from momentum conservation.
   - Analyzed mixed-helicity three-collinear factorization $1^+ 2^+ 3^- \to P^+$ in pure Einstein gravity: confirmed $1/s_{123}$ cancels in $+++\to +$ and $++-\to -$, but proved that in $++-\to +$ the residue equals $M_4^{\mathrm{MHV}}(1^+,2^+,3^-,(-P)^-) \neq 0$, yielding an irreducible $1/s_{123}$ pole, nonzero $\mathbb{CP}^1$ double-residue obstruction, non-meromorphic ${}_2F_1$ branch cut on $\bar\eta \in (-\infty, 0)$, and non-factorizable iterated-OPE Beta ratios.
   - Established the single-minus vs. MHV algebraic non-closure obstruction via exact $SL(2,\mathbb{C})$ weight disjointness of all candidate representations in the $3^+ 4^+$ OPE.
   - Re-derived the generic non-soft shadow four-graviton integral $G^{21}_{34}(x,\bar x)$ directly in the $(z_{1'}=\infty, 1, x, 0)$ frame without intermediate coordinate ambiguities, identifying the exact Appell $F_1$ parameters $(a, b_1, b_2, c) = (1-\Delta_1-\Delta_3,\, 4-\Delta_1,\, -\Delta_1,\, \Delta_2-\Delta_1)$ and proving the Real-Axis Pinch Singularity Theorem with exact closed-form pinch amplitude $\mathcal{C}_{\mathrm{pinch}}(\Delta_1)$ and complete zero locus $\{0,1\}\cup\mathbb{Z}_{\ge 4}$ (explaining Surubaru–Zhu's accidental cancellation at $\Delta_1 = 0$).
   - Proved strict disjointness of the compatible $s$-channel shadow spectrum $\Delta = \tilde\Delta_1 + \Delta_2 + M$ from both the collinear graviton exchange $\Delta_3 + \Delta_4$ and its shadow $2 - \Delta_3 - \Delta_4$ at generic $\Delta_1, \Delta_2$.
   - Verified Olsson's exact three-term Appell $F_1$ continuations in both $t$- and $u$-channels and quantified the 99.88% breakdown of monodromy projection at generic non-soft weights.
   - Proved the leading soft-theorem violation at $\Delta_3 \to 1$ for Surubaru–Zhu's soft single-valued completion (spurious spin $J=-1$ pole with residue $(2+i\lambda_2)/\pi \neq 0$).
   - Derived the exact double-light-transformed four-graviton MHV integral partial-fraction exponents $(p,q,r,s) = (\Delta_2, \Delta_1, -\Delta_1-\Delta_2-\Delta_3, \Delta_3-2)$, proving the codimension-1 diagonal branch cut $|\bar z - z|^{\Delta_1+\Delta_2+1}$.
   - Demonstrated off-shell non-uniqueness of four-graviton MHV leaf amplitudes across Hodges, KLT, and Mandelstam-symmetric forms and proved that no single monomial prefactor times a spin-0 $\mathbb{H}_3$ contact Witten diagram reproduces both $t$-channel graviton poles.
   - Proved that every single-valued $s$-channel conformal partial wave $\Psi_{\Delta,J}$ for $(1^-,2^-,3^+,4^+)$ has equal balance $c-a-b = \bar c-\bar a-\bar b = \Delta_1+\Delta_4-1$ and strictly spin-0 leading $t$-channel asymptotics, ruling out finite-sum crossing of shadow-completed single-graviton partial waves.

3. **Independent computational verification:**
   - Implemented all 11 checks in `verify_all.py` using `sympy` and 38-digit `mpmath`.
   - Resolved two minor technical details during testing (using Laplace expansion for the 8-variable determinant, simple-pole cancellation instead of symbolic `sp.residue` at a rational root, and $u^4$/$u^6$ endpoint substitutions for algebraic integrand singularities to reach $10^{-39}$ accuracy; using `sp.simplify(lhs - rhs) == 0` in Check 8).
   - Verified all 11 checks pass cleanly and archived the complete output in `verification_output.txt`.
