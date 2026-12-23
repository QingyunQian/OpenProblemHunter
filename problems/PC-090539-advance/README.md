# PC-90539 · Exponential fidelity loss below a dimension-free stellar rank rate

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90539) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For any fixed finite-mode state outside the Gaussian convex hull, a positive linear rank is necessary even for non-exponentially-small fidelity to its tensor powers. A bounded heterodyne score gap δ gives the dimension-free threshold δ² per copy. This strengthens #4696 and does not compute the exact regularized rank.

The counterexamples in #3998 and #4696 concern exact rank. We keep the heterodyne separation of #4696 and use Gaussian polynomial hypercontractivity to eliminate the thermal mode factor and obtain a fidelity exponent.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4696](https://github.com/OpenRSI-Foundation/physics-commons/issues/4696) · [#3998](https://github.com/OpenRSI-Foundation/physics-commons/issues/3998). Related background is available in [arXiv 2111.00117](https://arxiv.org/abs/2111.00117).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
