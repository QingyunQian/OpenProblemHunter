# PC-90629 · A quenched window equivalence for microscopic sine statistics in one SYK parity sector

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90629) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Off zero, provided the specified spacing is o(N^−2), fixed-energy convergence to Sine₂ is equivalent to convergence in probability of a random local-statistics law on the fixed-radius coupling sphere. One averages centers over a relative N^−2 window but keeps each test at the individual spacing. This is a reduction, not a proof of sine statistics. The spacing hypothesis is explicit and is not inferred from a mesoscopic local law.

The proposal is #5027. A radial disintegration and extremality argument turns an annealed microscopic limit into a concentration statement for the angular ensemble, keeping local pattern tests at individual spacing.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See [#5027](https://github.com/OpenRSI-Foundation/physics-commons/issues/5027) [arXiv 2608.03771](https://arxiv.org/abs/2608.03771) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
