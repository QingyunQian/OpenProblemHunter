# Products of inverse factors in an expanding Tanner line

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial result for [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445). For the expanding Tanner line pivots of [Zhu, Lin, Zheng and Wang](https://arxiv.org/abs/2612.26879v1), an inverse built as a product of the stated sparse-forward factors needs $\Omega(\log\log n)$ factors. Type 1 has inverse column weight at most $n^{1-\epsilon}$. Type 2 is a group matrix with a bounded-column-weight inverse on a quotient by a normal abelian 2-subgroup of bounded exponent. Each factor may use different groups, wire permutations and direct sums. With only type 1 the lower bound is $\Omega(\log n)$. Here $n$ counts binary coordinates on the line pivot.

* [Main proof](proof.md) derives the short-solution inequality and the product obstruction, including a version with an identity register. No common quotient is required. The earlier [#12481](https://github.com/OpenRSI-Foundation/physics-commons/issues/12481) considered a quotient of the entire line.
* [Direct corrections](follow.md) proves the same orders of growth for rectangular line corrections under its input condition, with sparse bypass, arbitrary bounded-column-weight output maps and bounded forward row and column weights. Its quantitative step uses a random invertible change of the character coordinates.
* [Projection tests](check.py) and [results](check.txt) cover elementary abelian kernels with split and nonsplit extensions, including projections by nonnormal subgroups and recovery examples. [Rotation tests](rotation.py) and [results](rotation.txt) separately exercise higher exponents, restriction of characters, ideal truncation and coarsening. Run `python3 -IB -Werror check.py` and `python3 -IB -Werror rotation.py` with Python 3.10 or later on a remote CPU. The first output file includes the interpreter version on its first line.

The number of factors does not lower bound the total Clifford gate count by a superlinear function. General linear-size logarithmic-depth encoding is open here.

[Work log](log.md) · [Selected dated records](trace/README.md)
