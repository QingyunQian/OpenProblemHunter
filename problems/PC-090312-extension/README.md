# PC-90312 · Two messages suffice for every maximally entangled triple in dimension at least 88

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90312) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Every orthogonal maximally entangled triple admits a perfect two-message, one-copy protocol for d at least 88, down from 104 in #3997. The sufficient cutoffs at relative Hermitian span at most 5, 4 and 3 become 86, 46 and 44. This is a range improvement, with smaller dimensions unresolved here.

Zhang and Cui supplied the Gram cone and protocol. Our #3997 retained the stationary-range trace and reached 104. The tangent rank-one substitution here makes a compression skew-Hermitian and halves the missing-trace loss.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3127](https://github.com/OpenRSI-Foundation/physics-commons/issues/3127) · [#3997](https://github.com/OpenRSI-Foundation/physics-commons/issues/3997). Related background is available in [arXiv 2610.04288](https://arxiv.org/abs/2610.04288).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
