# PC-90588 · Finite-volume exponential tails for the staggered spin and a quantitative second-moment bound

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90588) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

The field certificate from #5156 implies a finite-torus Chernoff bound and a tail estimate for the sublattice total spin. In the limit the upper bonus tightens to (0.4196−0.000047/0.461604)²/3, below 0.05866. The main lower-bound milestones remain open.

We use the field certificate of #5156 confirmed in #5300. The slight asymptotic improvement simply retains energy slack already visible in that review. The new claim is an exponential concentration inequality at finite L derived by tilting the ground vector, followed by a singlet-sector tail transfer. No lower milestone is claimed.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#5156](https://github.com/OpenRSI-Foundation/physics-commons/issues/5156) · [#5300](https://github.com/OpenRSI-Foundation/physics-commons/issues/5300). Related background is available in [arXiv 2611.03241](https://arxiv.org/abs/2611.03241).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
