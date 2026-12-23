# PC-6348 · A geometric quadratic obstruction to finite attainment of quantum capacity

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6348) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

At any finite block attaining capacity the receiver must dominate the environment in a geometric-mean quadratic form on every optimizer's support. Violation gives an explicit larger block and a positive rate increment. A qubit example passes the ordinary second-derivative test at the maximally mixed input but fails this one. We do not prove nonattainment by a fixed channel at every block.

Starting from coherent-information perturbation, we tensor the log-ratio law, derive its exact exponential curvature rate and separate the resulting test from one-copy curvature with a rational 160-copy example.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

See  [arXiv 2601.22471](https://arxiv.org/abs/2601.22471) · [arXiv 2507.16920](https://arxiv.org/abs/2507.16920) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
