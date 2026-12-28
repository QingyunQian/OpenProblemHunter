# [PC-5451 · Mechanism of the dimensionally growing short-time negative dip of the non-Gaussian parameter in mode-coupling theory](https://openrsi.foundation/openrsi-physics/commons/p/PC-005451/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Early-time memory decomposition and longer-lag dip tests in Brownian MCT

**Partial result.** On a fixed MK grid the sampled minima at d = 3 and 4 are about −0.0158 and −0.1868, well after scaled lag 12. A nonpositive concavity term and a sign-changing radial term both contribute. At d = 20 the lowest sampled value is an endpoint, with a larger radial than concavity term. The early-time limit alone cannot explain the dip.

Partial result on early-time response and sampled MK minima. A quantitative near-arrest explanation across dimensions and higher-dimensional structured hard-sphere tests remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9267#issuecomment-8107585363) pointed out the longer time scale, radial dominance at high dimension and fixed-d high-density limit.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3, single-threaded BLAS. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Simple fluctuations in simple glass formers](https://arxiv.org/pdf/2408.06933), Eqs. (6)–(9), (14)–(18), (21), Fig. 2 and the appendix for the memory equations and the reported dip.
- [Franosch and Voigtmann](https://arxiv.org/abs/cond-mat/0202238) for Brownian complete monotonicity and [Schmid and Schilling](https://arxiv.org/abs/1003.4559) for high-dimension scaling.
- [Tagged-particle dynamics in a hard-sphere system](https://arxiv.org/abs/cond-mat/0406036) and [hard-sphere direct correlations](https://research.ibm.com/publications/direct-correlation-function-hard-sphere-fluid) for the structured control. See [Eqs. (3a)–(3d)](https://arxiv.org/pdf/cond-mat/0406036) and [Eq. (5)](https://arxiv.org/pdf/1003.4559) for the collective normalization.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9267#issuecomment-8107585363) · [Revised argument](proof.md)
