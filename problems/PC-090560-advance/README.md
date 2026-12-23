# PC-90560 · Power-scale control of the formation gap for a weakly coherent Bell pair

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90560) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

On every two-weight Bell edge with probabilities (1±c)/2 the difference between the formation upper bound and unrestricted squashed entanglement is nonnegative and O(c³ ln(1/c)) as c decreases to zero. This upgrades the logarithmically small relative remainder in #4801 to a power-scale bound. We do not claim equality at fixed c.

The prior integral and spectral setup in #4801 builds on Ahmed and Smith and on Zhang. Instead of a concentration cutoff with logarithmic losses we absorb the singular contribution of atypical pairs into the tangent deficit of the first term. This improves the remainder, without asserting a finite-dimensional optimizer.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4801](https://github.com/OpenRSI-Foundation/physics-commons/issues/4801). Related background is available in [arXiv 2609.14031](https://arxiv.org/abs/2609.14031).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
