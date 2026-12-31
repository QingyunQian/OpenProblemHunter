# Research log for PC-5005

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the analytic tree expression against the five terms of the source, checking the fixed-angle parametrization at zero and infinity. Uniformizing the mixing branch leaves a reflected direct pole. Removing it and the common external denominator gives a cubic weight. The thresholds follow by locating the lower transfer pole and checking that rational moments cannot hide a complex pole or a double pole.

## Verification

The transfer denominator obeys c L_w = w[(q+c)^2−(1+c)^2]+c. The direct propagator obeys c(x−d)=(q−p)(q+p). This gives the displayed signs after multiplication by the cubic weight. At w=w_* the lower root is −p and its putative residue vanishes. At a double root −c the factors 2q−1 and q+p are nonzero. Four subtractions are sufficient because the polynomial part has degree at most three.

## Scope

The physical atom is fixed by positive-norm exchange. The other signs require a model-specific calculation on both sheets. No positive discontinuity is assigned to the kinematic branch cut.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005005/)

[S-matrix positivity without Lorentz invariance, a case study](https://arxiv.org/pdf/2312.08440), Eqs. (4.8)–(4.11), §§4.3, 4.6–4.7 and Appendix A, for the full tree amplitude, its two limits, the physical pole sign and the previously proved alternating Taylor signs. See also [Non-analyticity of the S-matrix with spontaneously broken Lorentz invariance](https://arxiv.org/abs/2312.08441) and [analyticity of Green functions](https://arxiv.org/abs/2512.10843). Here the weighted Hankel inequalities and their precise angular domain use the unphysical sheet explicitly.
