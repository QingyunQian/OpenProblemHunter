# Verification record for local tensors and center complexes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Proof dependencies

The comparison with [Li et al., arXiv:2612.39619](https://arxiv.org/pdf/2612.39619) on 29 December 2026 used the following items, first checked at approximately 09:05–09:27 UTC.

* The tree quotient, type-preserving action, injectivity radius argument and walking-place field sizes are in §4.1, pages 17–19.
* The fiber motion and the jet spaces are in (4.12)–(4.13). The one-axis evaluation maps and tensor decomposition are in (4.16)–(4.24) and Proposition 4.5. In particular at $d=s=1$ the opposite-label function in (4.20), (4.22) and (4.23) is free.
* The physical cochain complex and pushforward are in (5.53)–(5.55). The local coordinate argument on page 50 gives the form of the available projective evaluation slots. The interpolation and separation bounds needed here are derived in [Section 2](../README.md).

The [multilinear proof](../README.md) was developed at approximately 09:30–09:40 UTC, including the treatment of branching hulls and the choice to increase the span when filling the middle tensor. The [center-complex proof](../box.md) followed at approximately 09:40–09:45 UTC. The latter uses the former for local single-slot acyclicity and the positive-degree vanishing under separation. The case exceeding the dimension of the base uses only single-slot acyclicity.

## Small examples

One CPU process ran the standard-library [checker](../check_multilinear.py) from 09:49:25 to 09:49:32 UTC on 29 December 2026 and produced [this output](../multilinear.txt). To reproduce from the directory containing the checker, use Python 3.10 or later.

~~~sh
python3 -IB check_multilinear.py
~~~

The graph example uses the Petersen graph with one binary edge coordinate and two binary vertex coordinates. The three evaluation directions at a vertex are $10,01,11$. The checker forms the full matrices on ordered cell tuples, including branching hulls at span two, checks that each composite differential vanishes and computes homology by binary elimination. With three slots, the degree-zero dimension at span two is 845, matching the Euler characteristic of the radius-one center calculation. Both spans have zero homology in positive degrees. Replacing all three directions by the same one violates joint independence and gives first homology of dimension six. A four-slot calculation at span one with independent tensor images also gives vanishing in positive degrees.

The center example uses the product of two five-cycles with constant binary coefficients. On the radius-one boxes, square boundaries freely span the local degree-two cocycle duals inside degree-one chains. The checker computes the center homology and the rank of the map to global one-chain tensors directly. With one factor the augmentation kernel has dimension one. With two and three factors it is already zero at radius one.

These examples check selected algebraic steps at illustrative parameters. They do not instantiate the arithmetic tower or test an asymptotic code family. The filtration, descent, dimension shifts and radius bounds are proved in the two notes.

OpenAI Codex assisted with research, proof development and verification.
