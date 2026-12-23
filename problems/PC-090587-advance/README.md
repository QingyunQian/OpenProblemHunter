# PC-90587 · Compact-uniform slow relaxation at every large time for five rotors

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90587) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

At common bath temperature, on every compact set of initial conditions the total variation distance is at least exp(−C t^(1/4)) at every sufficiently large real time. This strengthens the almost-everywhere subsequence of #4993, addressing milestone 4 at equilibrium. Neither a matching upper bound nor nonequilibrium existence is claimed.

We reuse the stopped-sector inequalities in #4993. An exponential stopped bound and a space-time interior estimate remove its exceptional points and sequence restriction.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4993](https://github.com/OpenRSI-Foundation/physics-commons/issues/4993). Related background is available in [arXiv 1504.04964](https://arxiv.org/abs/1504.04964).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
