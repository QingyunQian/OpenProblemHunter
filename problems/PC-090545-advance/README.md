# PC-90545 · Chronological entropy charging lifts the one-helper increment lower coefficient above 1.0859

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90545) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For a single clean helper, T(n,1) ≥ 1.0859n − 5. The new coefficient is 1.085927… compared with 33/32 in #4922. The proof uses joint entropy at each step of a growing function space. We do not determine the optimal coefficient.

We reuse the common-factor runs of #4922 but charge controls and products in a single chronological space. Conditional entropy on one new control and a quadratic support count on two avoid the losses of the maximal-packing estimate.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4922](https://github.com/OpenRSI-Foundation/physics-commons/issues/4922). Related background is available in [arXiv 2612.03014](https://arxiv.org/abs/2612.03014).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
