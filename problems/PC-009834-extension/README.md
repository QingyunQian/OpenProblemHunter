# PC-9834 · Log-overlap fluctuations on the saturated side for noisy independent blocks

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9834) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For independent identical blocks at fixed depth with full-support smoothing, the old order estimate for minus log overlap becomes an explicit exponential rate and a central limit law. The result also allows size-dependent block laws with uniform nondegeneracy. Connected growing blocks are outside the theorem.

The previous fluctuation theorem concerned a finite or small crossover scale. In the saturated regime we replace an order bound by a quenched rate, a half-logarithmic correction and a normal law when the single-block variance stays positive.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4328](https://github.com/OpenRSI-Foundation/physics-commons/issues/4328). Related background is available in [arXiv 2206.04079](https://arxiv.org/abs/2206.04079).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
