# PC-90484 · Product-vector exclusion and the singular locus of Werner witness planes at every copy number

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90484) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

A negative rank-two test requires both local Schmidt planes to be completely entangled across the individual copies in the sense of containing no fully factored vector. We prove a quantitative Schur complement bound and characterize exactly when a plane containing a product vector gives a singular compression. This leaves unrestricted planes open.

Qingyun Qian also proposed the problem. The admissible coordinate analysis of Singh and #4327 motivates a different test. No coordinate-support assumption is used for the second vector. We prove positivity, a quantitative gap and a singularity criterion rather than separability in this class.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4327](https://github.com/OpenRSI-Foundation/physics-commons/issues/4327). Related background is available in [arXiv quant-ph/9801069](https://arxiv.org/abs/quant-ph/9801069) · [arXiv quant-ph/9910026](https://arxiv.org/abs/quant-ph/9910026) · [arXiv 2611.34921](https://arxiv.org/abs/2611.34921).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
