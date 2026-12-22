# PC-90412 · Dimension-free stability of one-qubit spectra above three quarters of Singleton

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90412) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

The operator identity of #3922 has a dimension-independent approximate version. Above the same strict dimension threshold, approximate single-site detection forces the determinants of all one-site reference states within O(error) without an assumed spectral floor. The seven-qubit existence question remains open.

The exact equal-spectrum theorem in #3922 is extended to approximate compression with no spectral floor. The exact pure-code SDP in #4047 is complementary. This note makes no claim to improve that SDP.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3922](https://github.com/OpenRSI-Foundation/physics-commons/issues/3922) · [#4047](https://github.com/OpenRSI-Foundation/physics-commons/issues/4047). Related background is available in [arXiv quant-ph/9704043](https://arxiv.org/abs/quant-ph/9704043).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
