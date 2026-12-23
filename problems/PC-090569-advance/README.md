# PC-90569 · Clean disk surface error in bounded Ronkin holes by tangent-row factorization

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90569) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

A zero-winding regular tilt satisfying a one-dimensional finite-row test gives eventual invertibility with log-potential error O(1/L), even in disconnected interior holes. We exhibit an open energy region separated from the exterior component of #4840. This does not handle all nonregular energies.

Qingyun Qian also proposed the problem. The analytic propagation in #4840 started at infinity. Here a boundary-limit argument gives eventual invertibility, including an explicit open region separated from infinity by a circle admitting no regular tilt.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4840](https://github.com/OpenRSI-Foundation/physics-commons/issues/4840). Related background is available in [arXiv 2212.11743](https://arxiv.org/abs/2212.11743).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
