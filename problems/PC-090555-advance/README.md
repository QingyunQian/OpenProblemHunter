# PC-90555 · Multiple quartet contacts and polynomial spectral towers on the Z3 sphere

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90555) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For j=3a, l=N/3−a and 1≤j≤l, at least binom(l,j) binom(l+2j,2j) eigenvalues including zero lie below or at C j^4 for a universal C. The entire space killed by any j+1 quartet contractions obeys the same estimate. The count grows as N^(3j) for fixed j. Uniform positivity of the gap remains open.

Relative to #4797 we allow arbitrary coherent superpositions of multiple inserted orbitals, at a higher energy cost. Exterior interpolation supplies an additional binomial multiplicity. We use a common contact expansion with our Moore–Read and Gaffnian results.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4797](https://github.com/OpenRSI-Foundation/physics-commons/issues/4797). Related background is available in [arXiv cond-mat/9809384](https://arxiv.org/abs/cond-mat/9809384) · [arXiv cond-mat/0601678](https://arxiv.org/abs/cond-mat/0601678).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
