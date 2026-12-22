# PC-90515 · Six masks are necessary and sufficient on swap neighborhoods of radius 0.06105

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90515) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

The guaranteed Frobenius geodesic radius around all sixteen rephased swap families increases from 1/22 to 1221/20000. The result also supplies a lifting estimate for arbitrary regular settings of six masks with four-port Fourier mixers. Global universality remains open.

The earlier lift used a generic commutator cost and radius 1/22. We use adjacent Fourier-frame orthogonality, a sharper circulant estimate and a stronger exact singular-value certificate.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4512](https://github.com/OpenRSI-Foundation/physics-commons/issues/4512). Related background is available in [arXiv 2510.19397](https://arxiv.org/abs/2510.19397).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
