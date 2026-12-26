# PC-13643 · A dense-range theorem for uncertainty transfer under divergence-free stress gauges

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13643) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For generic resolved periodic solenoidal snapshots the L² closure of attainable transfers is the whole hyperplane of the correct mean. With positive snapshot mean both reverse fraction and intensity can tend to zero. The sign mask can also approximate a prescribed recovery set or its complement with unchanged physical covariance and stress divergence.

Gives a statistical gauge result beyond flipping a single event. It includes an explicit local jet certificate, a distributional argument across singular strain surfaces and a genericity theorem. There is no surviving positive-volume negative set in the stated optimization limit.

## Reproduction

Run `python3 -B verify.py` for the [rational rank and minor certificate](trace/check.txt). The proof explains why a single exact nonzero minor yields generic rank.

Unrestricted symmetric divergence-free additions, with no fixed bandwidth, stress penalty or requirement that the new representative be a covariance. No claim about residual correlations under a regularized optimizer, or that an actual invariant flow distribution has a density.

## Sources

[Uncertainty cascade](https://doi.org/10.1017/jfm.2025.10685), [subgrid backscatter optimization](https://doi.org/10.1017/jfm.2022.123).
