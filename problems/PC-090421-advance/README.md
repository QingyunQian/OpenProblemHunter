# PC-90421 · The weak port attains the lossless low-energy coefficient while the other rate approaches its corner

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90421) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Fix 0<η<1/2 and any fixed positive Bob budget. At Alice budget E tending to zero, the maximum Alice rate is E log₂(1/E) + O(E log log(1/E)). The leading coefficient 1 is attainable even while Bob's rate tends to g((1−η)N_B). This sharpens the Fock-helper coefficient in #3993. We also give a finite-budget inner region. The full finite-energy boundary remains open.

The Fock helper in #3993 yields a nonmatching lower coefficient. The new scheme delivers the reference of a squeezed helper across other uses of the same channel. No shared resource is assumed. We count the reference traffic, prove an inner region and match the input-entropy converse to leading order.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3993](https://github.com/OpenRSI-Foundation/physics-commons/issues/3993). Related background is available in [arXiv quant-ph/0506171](https://arxiv.org/abs/quant-ph/0506171) · [arXiv quant-ph/9701015](https://arxiv.org/abs/quant-ph/9701015).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
