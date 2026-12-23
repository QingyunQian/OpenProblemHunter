# PC-90566 · A simultaneous weight floor for exponentially many eigenvalues in a monitored Haar chain

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90566) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For every fixed q≥2, at any t≥L and sufficiently small fixed measurement rate, with probability 1−exp(−Ω(L)) there are q^Ω(L) eigenvalues at least q^(−O_q(L²)). This holds uniformly in the entering pure state. The bound on individual weights is too small to imply a positive von Neumann entropy density.

The entropy estimate in #4822 does not establish a volume law. Combining routing in a final time window with the polynomial method of #4828 gives a quantitative statement beyond almost-sure rank.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4822](https://github.com/OpenRSI-Foundation/physics-commons/issues/4822) · [#4828](https://github.com/OpenRSI-Foundation/physics-commons/issues/4828). Related background is available in [arXiv 2207.14280](https://arxiv.org/abs/2207.14280).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
