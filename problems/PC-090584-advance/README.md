# PC-90584 · A four-sign correction polytope for five synchronous binary questions

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90584) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Every five-projection table admits a finite-dimensional approximation up to a computable residual from a four-sign linear program on compressed operators. Zero residual proves membership in the closure. This covers a pivot commuting with all but one other projection and allows nonzero commutator overlaps even when no pair commutes. We do not settle the unrestricted equality.

Qingyun Qian proposed #4150. We use the four-question theorem of Gao, Yu and Zhi. Correlated rounding within the two pivot blocks corrects off-diagonal errors that plain pinching leaves behind.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4150](https://github.com/OpenRSI-Foundation/physics-commons/issues/4150). Related background is available in [arXiv 2612.09484](https://arxiv.org/abs/2612.09484).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
