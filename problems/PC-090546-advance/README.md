# PC-90546 · Antiferromagnetic Gaussian orientation gives a literal routing ratio at most 8.517

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90546) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For random cubic graphs on the full grid, limsup E[W/P] ≤ 8.517 and W ≤ (1.246+o_P(1)) nL. This improves 8.54 and 1.275 in #4921. The exact ratio remains open.

We reuse #4709 and the switching comparison of #4921. A third Gaussian field with alternating shell signs chooses the traveler on each edge. Stationary contacts permit star tours without path splitting. The previous bounds were 8.54 and 1.275 respectively.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4709](https://github.com/OpenRSI-Foundation/physics-commons/issues/4709) · [#4921](https://github.com/OpenRSI-Foundation/physics-commons/issues/4921). Related background is available in [arXiv 2607.10274](https://arxiv.org/abs/2607.10274) · [arXiv 1311.6555](https://arxiv.org/abs/1311.6555).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
