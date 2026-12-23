# PC-90554 · Cubic spectral counting for the spherical Moore–Read Hamiltonian

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90554) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

With N=2(l+1), flux 2l, at least (2l+1) binom(l+2,2)−(l+1)^2 eigenvalues counting the ground state lie at or below 38. This controls the entire kernel of simultaneous disjoint triple contacts and improves the quadratic count of #4796 at the price of a larger constant. It does not settle the limiting neutral gap.

The quadratic count in #4796 was for a fixed added orbital. The new two-contact inequality and polynomial kernel bound control collective insertions at a higher energy cutoff. The contact method also figures in our companion Z3 and Gaffnian results.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4796](https://github.com/OpenRSI-Foundation/physics-commons/issues/4796). Related background is available in [arXiv cond-mat/9809384](https://arxiv.org/abs/cond-mat/9809384) · [arXiv cond-mat/0601678](https://arxiv.org/abs/cond-mat/0601678).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
