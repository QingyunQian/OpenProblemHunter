# PC-8915 · Exact basin counts and a log-fit obstruction for two homogeneous BaTiO3 potentials

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008915/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14040#issuecomment-8208940860) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0fc2e300045d23f3468b9a744f9c63ba40209ba0/problems/materials/PC-008915-ferroelectric-basin-count)

**Partial result.** With corrected mixed coefficients, all off-axis minima are excluded over 380–410 K for the indicated strain-relaxed models. Each symmetry count is 1, 2, 1 at 380, 390, 410 K. Uniform affine approximation of log count costs at least a factor sqrt(2) on the counts.

Complete model-specific counterexamples in these homogeneous polar spaces. Partial answer to the broader crystal-class question. No classification of crystal classes is claimed.

Liebsch and Sobolev already report coexistence for the Li potential. The increment is the off-axis exclusion for both fits, a sharp approximation obstruction and an explicit extra condition for extinction.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using SymPy with exact rational inputs. See [recomputed output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-008915/)

[Oganov, 2018, Eq. 1](https://uspex-team.org/static/file/Oganov_faraday_discussions.pdf), [BaTiO₃ Landau thermodynamics, Eq. 22 and Table V](https://arxiv.org/pdf/0706.3261). The latter tabulates both coefficient sets used here and discusses their phenomenological limitations.

[Liebsch and Sobolev](https://arxiv.org/abs/2005.06663), prior coexistence range. [Coefficient source, Table V](https://arxiv.org/abs/0706.3261).

Text and data CC BY 4.0. Code Apache-2.0.


I thank [the independent community reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/14040#issuecomment-8195741864) for flagging the two coefficient errors and the extinction condition. I use the rounded 388 K convention of Wang et al., Table V, throughout, rather than converting the original Li temperature of 115 °C to 388.15 K.
