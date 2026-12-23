# PC-90574 · One coarse query on a full-rank state with near-maximal coherent information suffices

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90574) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Uniform computability is equivalent to an oracle returning a rational within sqrt(log₂ d) of the two-way rate on rational full-rank square states of dimension d per party with exactly uniform marginals and coherent information at least log₂ d − (log₂ d)^(2/3). One oracle query suffices at each precision. This reduces the required precision and state class simultaneously. It does not supply the oracle.

In contrast to the lower approximations in #4841, the reduction only needs one two-sided estimate with diverging additive error. Continuity lets us prove exact offset accounting even at zero rate. Both marginals are uniform and the input is rational.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4841](https://github.com/OpenRSI-Foundation/physics-commons/issues/4841). Related background is available in [arXiv 2610.35722](https://arxiv.org/abs/2610.35722) · [arXiv 2610.12454](https://arxiv.org/abs/2610.12454).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
