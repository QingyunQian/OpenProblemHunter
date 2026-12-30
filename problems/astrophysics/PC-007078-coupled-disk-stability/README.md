# PC-7078 · Column response tests for joint thermal and inflow stability in an opaque disk

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007078/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14091#issuecomment-8209449161) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/04f1071c5554de5be8b45139d133a4cf0f832eeb/problems/astrophysics/PC-007078-coupled-disk-stability)

**Partial result.** For a prescribed effective depth scaling as radiation pressure to −s and column to ell, a radiation-supported constant-alpha disk needs s > 1 and ell > (1+s)/2 for both nonmarginal long-wave modes to damp. Equal thermal responses can have opposite inflow stability.

Conditional disk model. The cooling derivatives at fixed column and fixed temperature and the magnetic flux response during compression and mass exchange have not been determined for real AGN disks.

I credit Piran's stability criteria and Zheng et al.'s thermal threshold including advection. I work out the independent column constraints, paired counterexamples and a specific lagged response.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using NumPy and SciPy. See [recomputed output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-007078/)

[AGN disk review](https://arxiv.org/abs/2101.08839), [pressure-dependent stress](https://arxiv.org/abs/2606.31998), [global pressure support](https://arxiv.org/abs/2505.09671), [fixed magnetic pressure, section 2](https://arxiv.org/pdf/1601.06785), [OPALR20, sections 4.2 and 5.1](https://arxiv.org/pdf/1601.06836), [global convective variability](https://arxiv.org/abs/2006.08657).

[Piran, ApJ 221, 652 (1978)](https://doi.org/10.1086/156069) and [Zheng, Yuan, Gu and Lu (2011), Eq. 16](https://arxiv.org/pdf/1103.0347).

Text and data CC BY 4.0. Code Apache-2.0.
