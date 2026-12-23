# PC-90573 · Testing separability under arbitrary admixture and extending to Schmidt-number promises

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90573) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

With O(d^{7/2}) copies at the original fixed separation, the YES state may include an arbitrary admixture of weight c/√d for a universal c>0. More generally Schmidt number ≤k versus trace distance at least ε admits contamination c ε√(k/d) at O(d^{7/2}√k/ε³) copies. This strengthens the promise in #4803. It is a mixture guarantee, not arbitrary trace-ball tolerance or an optimality claim.

We extend #4803 by a quadratic fit and an operator bound exploiting positive admixture. A matrix net also handles Schmidt number k with no logarithmic factor. The guarantee is for independent copies of the same mixture. The optimal exponent remains open.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4803](https://github.com/OpenRSI-Foundation/physics-commons/issues/4803). Related background is available in [arXiv 2607.27117](https://arxiv.org/abs/2607.27117) · [arXiv 1905.01542](https://arxiv.org/abs/1905.01542).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
