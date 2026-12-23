# PC-90571 · A necessary active-interval percolation condition for period doubling

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90571) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

At any positive tolerance cut the almost noninteracting bonds and freeze the almost diagonal sites as defined below. A necessary condition is that at least half the mass survives in arbitrarily long active intervals. In particular stationary ergodic local limits with a positive density of such barriers at every tolerance are excluded. The transverse angles can be far from perfect flips.

Qingyun Qian also proposed the problem. In contrast with the near-flip condition in #4847, this excludes arrays with enough finite active components at arbitrarily small tolerances by a sector-wise spectral argument.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4847](https://github.com/OpenRSI-Foundation/physics-commons/issues/4847). Related background is available in [arXiv 2309.05641](https://arxiv.org/abs/2309.05641).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
