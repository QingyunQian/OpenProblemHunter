# PC-90565 · A sharp conditional rank formula for the measured Haar strip

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90565) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For each fixed circuit depth D and L divisible by six with L/3 at least 8D+4, the conditional Schmidt rank is exactly 2^((2D−1)L) almost surely, simultaneously for all records. A quantitative fraction-of-rank tail also holds. The largest Schmidt weight remains uncontrolled on the requested exponential scale.

The construction in #4828 used one Bell chain per row. Routing multiple chains saturates the final bra cut. This does not give the min-entropy law.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4828](https://github.com/OpenRSI-Foundation/physics-commons/issues/4828). Related background is available in [arXiv 2207.14280](https://arxiv.org/abs/2207.14280).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
