# PC-7206 · An attainable noisy PLL floor with a specified lock test and a latency bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7206) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A resonantly averaged PI phase detector including its proportional boundary has exact minimum n = √(2/η) − 1/2 under a 3 dB coherent-to-transverse lock test. The depth is (2h/π)√(η/2) for h backaction quanta per period. A Gaussian invariant density saturates three moment inequalities. Any mandatory delay τ separately gives n+1/2 ≥ Γτ.

Includes phase diffusion and correlated integral gain noise in the optimization. Shows why efficiency and heating per cycle alone do not determine a PLL optimum.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

An exact benchmark for a specified averaged white-noise model. The operational lock test is an explicit choice, and stronger lock criteria or a different loop filter need separate analysis. No optimum for the particular experimental electronics is claimed.

## Sources

[Libration experiment](https://doi.org/10.1103/PhysRevResearch.6.033009), [PLL comparison](https://doi.org/10.1103/PhysRevA.104.023502), [parametric feedback analysis](https://arxiv.org/abs/1708.01203).
