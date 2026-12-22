# PC-15034 · Strict reflectivity inversion from calibrated phase-averaged inverse flux

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15034) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

At a fixed orbital frequency, phase-averaged inverse flux strictly identifies reflection amplitude on a stable calibrated lossless-barrier ray unless interference cancels identically. The excess has explicit two-sided sensitivity to squared amplitude.

The old result compared the averaged inverse flux to zero reflection. The new harmonic representation compares any two amplitudes and gives an explicit inverse stability bound and the exact cancellation case.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3964](https://github.com/OpenRSI-Foundation/physics-commons/issues/3964). Related background is available in [arXiv 2106.07123](https://arxiv.org/abs/2106.07123).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
