# PC-2606 · Window-dependent entropy exponents and two nonidentifiable cost scales

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002606/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14169#issuecomment-8210005490) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2562f72e16a0c9bd8953ceced31416d08be4f192/problems/condensed-matter/PC-002606-apparent-barriers)

**Partial result.** The local curvature of the published models accounts for substantial window dependence. The two-cost fit has a continuous scale degeneracy that allows either ordering of costs. Independent attempt-time floors degrade the fit.

Regression on the empirical laws only. Neither the assumed point-to-set relation nor a physical attempt rate is established.

Ozawa et al. supplied the underlying laws and exponents. Challenge #11348 distinguishes static and dynamic lengths. I withdraw the mismatch inequality and add a scale invariance and constrained-intercept tests.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002606/)

- [Ozawa et al., Eqs. (4) and (9), Table I and Fig. 5](https://arxiv.org/pdf/1905.08179)
- [Nishikawa and Berthier, Fig. 5](https://arxiv.org/pdf/2307.08110)
- [Physics Commons challenge #11348 and resolution](https://github.com/OpenRSI-Foundation/physics-commons/issues/11348)
- [Bouchaud, Why is the Dynamics of Glasses Super-Arrhenius?](https://arxiv.org/abs/2402.01883)
- [Pica Ciamarra, The Glass Transition: From Competing Theories to Discriminating Tests](https://arxiv.org/abs/2610.36071)
