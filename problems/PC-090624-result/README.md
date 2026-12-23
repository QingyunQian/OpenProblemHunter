# PC-90624 · A contact-current criterion for stationary phase separation at the exact diffusive frequency

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90624) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the fixed-rate generator the proposed positive liminf is equivalent to positivity of a single exponentially averaged autocorrelation of oriented blocked jumps. The error in the stationary second-moment identity is O(1/L). We eliminate free polarization and orientation imbalance with quantitative bounds. We do not establish the sign of the limiting criterion.

The proposal is #5012. A corrected stationary Fourier variable eliminates free polarization and yields the weighted contact autocorrelation with O(1/L) error without applying a weak-asymmetry limit.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See [#5012](https://github.com/OpenRSI-Foundation/physics-commons/issues/5012) [arXiv 2307.11673](https://arxiv.org/abs/2307.11673) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
