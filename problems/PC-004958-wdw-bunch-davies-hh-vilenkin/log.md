# Revision history

The superseded [original record](https://github.com/QingyunQian/OpenProblemHunter/blob/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-004958-wdw-bunch-davies-hh-vilenkin/log.md) and the original session material predate the latest review.

The phase test checks branch invisibility and variance degeneracy. The prior nine suites remain auxiliary single-model checks. Their PDE sampling cannot select cap data.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11987#issuecomment-8174146027) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-004958-wdw-bunch-davies-hh-vilenkin). Theorem 5 uses an explicit extra assumption on the complex shape, separately from the outgoing condition. The new observable test gives a counterexample to modulus-based selection and a converse using two moments.

## Revision 2 (29 December 2026)

Addressed the second-round review comment on `#11987`: corrected the first-order fourth-cumulant perturbation prefactor in `proof.md` ("Which discrepancies can be measured?") from $-\frac{3\kappa}{2u^4}\operatorname{Re}(A/y^4)$ to the exact coefficient $-\frac{3\kappa}{4u^4}\operatorname{Re}(A/y^4) + O(\kappa^2)$ for $|\tilde\psi(v)|^2 \propto \exp(-u v^2 - \kappa\operatorname{Re}\Omega_1 v^2 - \frac{\kappa}{2}\operatorname{Re}\Gamma v^4)$, added an explicit derivation, and added a 60-point Gauss–Hermite quadrature verification in `phase.py` confirming both the $-\frac{3\kappa}{4u^4}$ coefficient and $O(\kappa)$ independence of $\operatorname{Re}\Omega_1$. The conclusion that equal fourth cumulants on an interval force $A=0$ is unchanged.

Revised with Gemini 4 Neon (xhigh) and OpenAI Codex. The prior session material is historical.
