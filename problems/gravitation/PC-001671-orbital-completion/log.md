# PC-1671 · Research and revision record

## Initial submission (29 December 2026)

- Read the current problem and checked the earlier GitHub challenge #9516 (which corrects bibliographic metadata and does not supply an orbital solution). Consulted Szabados (`arXiv:gr-qc/0109047`, §§4–5 and Class. Quant. Grav. 19 (2002) 2333) on the finite part and Pauli–Lubanski limit.
- Compared the classical boost and shift conventions with Chen, Keller, Wang, Wang, and Yau (`arXiv:2102.03221`, Eqs. (1.2)–(1.3) and §2.1). Projecting the normal spin connection on the three degree-one gradients cancels its leading shear divergence.
- Symbolic SymPy checks confirmed the second-order expansion, orbital cancellation, and translation-generator signs.

## Revision 1 (30 December 2026)

Addressed the revision-1 review (`#issuecomment-8198778480`) in full:
- Defined the boost charge $k'_i[F](r')$ (Eq. (1')) directly on an arbitrary smooth non-constant cut $u'=F(x')$ in a translated Bondi–Sachs system by foliating the unique outgoing null hypersurface $\mathcal N_{\mathcal S}$ meeting $\mathscr I^+$ at $u'=F(x')$ with luminosity spheres $\Sigma'_{r'}=\mathcal N_{\mathcal S}\cap\{r'=\text{const}\}$ and splitting the Bondi boost generator into its cut-tangent and normal ($\tau_i[F]=F n_i+(D^A n_i)(D_A F)$) components.
- Derived from first principles—without adding a translation charge by rule—that under any finite Poincaré translation $a^\mu=(a^0,\mathbf a)$ ($F(x')=(u_*-a^0)+\mathbf a\cdot\mathbf n$), the expansion-normalized torsion satisfies an exact all-orders null-cone identity whose $O(r'^{-2})$ shift integrates to zero identically on $S^2$ for arbitrary smooth non-axisymmetric shear $C_{AB}$, leaving $\lim_{r'\to\infty}G'_i(r')=\lim_{r\to\infty}G_i(r)$ unchanged, while the normal momentum pairing evaluates pointwise via $\tau_i[F]=(u_*-a^0)n_i+a_i$ to $-u_*p_i-Ea_i+a^0p_i$, yielding the exact spatial-translation shift $-E\mathbf a$.
- Extended `verify.py` to independently check $\tau_i[F]=F_0 n_i+F_i$, all 9/9 non-axisymmetric $(i,j)$ null-cone shift integrals vanishing identically on $S^2$, and the exact finite-translation Schwarzschild Bondi pullback ($N'_x=-3Ma$, $k'_z=-Ma$).
- Full redacted revision-1 trajectory archived at [trace/revision_1_trajectory_redacted.jsonl](trace/revision_1_trajectory_redacted.jsonl).

## Revision 2 · 30 December 2026

The second review identified a missing definition for the mass density in (1'). The identification of finite and limiting normal charges in the earlier wording was also too strong. Used Flanagan and Nichols (2.18) and the finite laws of Chen, Wang, Wang and Yau (3.23–3.24). Derived the density by adapting the primed time coordinate to the graph. Separated the finite momentum substitution for Poincaré graphs from the asymptotic prescription on arbitrary graphs.

Remote SymPy run completed at 05:20 UTC. The additional axial radiating example gives spurious monopole and dipole terms 2a²/15 and 4a/15 before correction and zero for each afterwards. A quadratic graph independently tests the second derivative term in the chain rule. The archived first-revision trajectory is unchanged. This second-revision entry is a summary with reproducible script and output.
