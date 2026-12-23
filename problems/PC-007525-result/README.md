# PC-7525 · A dyadic cut-rank algorithm for critical free-fermion rings with several bands

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7525) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

We give a polynomial classical algorithm on the number-conserving free-fermion subclass with a polynomial single-particle separation, using only cut rank and spectral width. It handles multiple bands and both ring boundaries. An explicit fixed spin interaction realizes every large ring length with a unique ground state and gap Θ(1/N). We leave generic interacting chains open.

We use determinant overlaps as in [Gaussian state conversion](https://doi.org/10.1088/2058-9565/addae0). The bound comes from the cut commutator and a per-scale trace norm estimate. It does not need a scalar dispersion or translation symmetry in the algorithm.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See  [arXiv 2011.12127](https://arxiv.org/abs/2011.12127) · [arXiv 2611.17936](https://arxiv.org/abs/2611.17936) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
