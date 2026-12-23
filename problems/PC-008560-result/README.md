# PC-8560 · Effectwise projective domination with support-dependent factor d/(d+r−1)

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8560) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For local support rank r in ambient dimension d every finite POVM on the support is dominated effect by effect, with factor d/(d+r−1), by a randomized projective measurement on the given space. Thus each nonnegative Bell score of a projective-local state is at most the local value times the product of the two reciprocal factors. No outcomes are discarded. The possibility of strict separation remains open.

We treat arbitrary residual noise with no heralding. Sampling the maximizing frame, completing its polar factor and applying duality gives a simultaneous effectwise guarantee and a comparison for all nonnegative Bell games.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See  [arXiv 1405.7321](https://arxiv.org/abs/1405.7321) · [arXiv 2501.09339](https://arxiv.org/abs/2501.09339) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
