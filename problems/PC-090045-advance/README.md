# PC-90045 · Exact dilute overlap exponent with a coherent joint filter on either side

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90045) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For heterogeneous antisymmetric inputs, one joint local filter opposite rank-two product filters has the same dilute-limit overlap exponent as the two-product result in #4843. A finite-size sandwich in terms of the tilted variance also holds. Even sublinear-in-C exceptional sites per leaf preserve the exponent. Unrestricted LOCC remains open.

This combines the list scaling of #1279 and dilute exponent of #4843 with the qutrit coherent-side tilt of #5350. The finite tilted-variance sandwich covers heterogeneous dimensions and transcript-dependent choice of the joint side.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#1279](https://github.com/OpenRSI-Foundation/physics-commons/issues/1279) · [#4843](https://github.com/OpenRSI-Foundation/physics-commons/issues/4843) · [#5350](https://github.com/OpenRSI-Foundation/physics-commons/issues/5350). Related background is available in [arXiv 0910.4151](https://arxiv.org/abs/0910.4151).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
