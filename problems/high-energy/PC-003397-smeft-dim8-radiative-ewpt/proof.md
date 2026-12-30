# PC-3397 · A triplet matching counterexample and benchmark-dependent thermal EFT errors

**Partial result.** I withdraw Theorem 1, the tree-level impossibility assertion, the universal washout bounds and the uniform improvement factor. A controlled range for the baryon asymmetry across UV completions remains unresolved.

The triplet counterexample is due to the reviewer and follows the matching dictionary cited below. This revision works out the field redefinition and audits specific failures of the proposed quantitative criteria.

## Tree matching

Use \(X=H^\dagger H\), \(J^a=H^\dagger\sigma^aH\) with Pauli matrices, and a canonically normalized real triplet linearly coupled with strength \(\kappa\). Eliminating the heavy field gives \(\kappa^2(D_\mu J)^2/(2M^4)\) at the derivative order, by expanding the inverse massive kinetic operator and integrating by parts. Pauli completeness gives
\[
(D_\mu J)^2=4X|D_\mu H|^2-4|H^\dagger D_\mu H|^2+(\partial_\mu X)^2 .
\]
Using \(2|DH|^2=\Box X-H^\dagger D^2H-(D^2H)^\dagger H\), the first and last terms give \(X\Box X\) modulo a divergence and Higgs equation-of-motion terms. The latter shift potential and Yukawa coefficients and must be retained in full matching. The derivative coefficients in the Warsaw convention are therefore \(C_{H\Box}=\kappa^2/(2M^4)\) and \(C_{HD}=-2\kappa^2/M^4\), yielding the positive combination \(C_{H\Box}-C_{HD}/4=\kappa^2/M^4\). See [de Blas et al., Appendix D](https://arxiv.org/abs/1711.10391). A pure singlet coupled to X instead gives \((\partial X)^2\), hence a negative box coefficient in that single-source model. The triplet alone has nonzero D coefficient. Its example invalidates the sign argument and does not classify cancellations in general UV theories.

## Benchmark audit

At cutoff 1000 GeV and coefficients \(c_H=-1.16,\ c_{tH,R}=3.20\), the earlier order-six functions return \(x_c=0.0018977>0\), \(v_n/T_n=1.06580\), \(E_{\rm sph}/T_n=36.51756\). Thus even internally the proposed bounds 1.03 and 35.3 fail. A scan at 2.6 cannot replace a scan in both coefficients.

For observable Y use \(|Y_6-Y_{\rm UV}|/|Y_8-Y_{\rm UV}|\) from the rounded triples in the original Section 5.1. Values above one indicate improvement. At 850 GeV the strength triple (1.677, 0.844, 1.196) gives 1.366 and the width triple (6.6, 15.8, 11.1) gives 0.957. At 950 GeV the corresponding factors are 1.995 and 1.828. These are comparisons with a particular reference calculation, with no implication of convergence. In particular any tolerance criterion requiring strict improvement in both quantities rejects the 850 GeV benchmark. The archived solver is used as an internal consistency test only.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003397/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13935#issuecomment-8207969578) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/60004fb3f8f8efa5e37179b5c0b034946a9e6bd2/problems/high-energy/PC-003397-smeft-dim8-radiative-ewpt) · [Sources and checks](README.md)
