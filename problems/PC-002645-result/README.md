# PC-2645 · Short-time Coulomb encounters rule out γ above 7/5 for the uniform moment

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2645) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For independent initial phase points from a smooth compactly supported probability density, for every 7/5 < γ < 2 and fixed T > 0 the supremum of the stated moment diverges in probability. This already happens on shrinking time intervals, for the exact repulsive evolution. It leaves 1 < γ ≤ 7/5 open.

Our challenge #2919 concerned the distinction between tightness and a fixed cutoff. Here the exact unregularized dynamics defeats both in this range. We work with the moment in the question and [Kiessling's conditional result](https://doi.org/10.1007/s10955-014-0934-x).

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See [#2919](https://github.com/OpenRSI-Foundation/physics-commons/issues/2919)  for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
