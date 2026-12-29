# PC-90445 · Linear-size inverse adders with noncommuting branches

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** In the group-algebra approach to [the encoding problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445), the intermediate spaces can depend on the entire walk in a sparse matrix. The result supplies fast inverse subroutines and a restriction on how to use them. The existence of a linear-size, logarithmic-depth encoder on the block qubits of a good CSS LDPC family remains open.

1. [Walk theorem](walks.md). For $G=A\rtimes H$ with $A$ elementary abelian of dimension $d$, let $T$ have a bounded number of translated subspace sums on fixed register labels. Each nonvanishing word $w$ uses a table of $|G|2^{-k(w)}$ bits, where $k$ sums the dimensions of its edge subspaces. Writing $L=\sum_w2^{-k(w)}$, inverse adders for $I+T$ have size and restored workspace $O(|G|L)$ and depth $O(d+1)$. Linear size follows if $L$ is bounded, for example for two rank-one directions when one quotient step has bounded order. The quotient steps can be noncommuting.
2. [Dense example](dense.md). A five-term scalar group-algebra matrix on a dihedral extension has inverse columns of weight at least $|G|/96$ and a linear-size, logarithmic-depth inverse adder. A four-site vector is fixed by the same inverse.
3. [Distance obstruction](distance.md). A quotient solution of binary weight $l$ for the free and pivot variables lifts to weight at most $l2^{\min(d,\lfloor sl/2\rfloor)}$ for column term bound $s$. In the Tanner line formulas of [#4694](https://github.com/OpenRSI-Foundation/physics-commons/issues/4694) a whole pivot with bounded inverse column weights in the quotient forces bounded code distance. This includes the full pivot $I+T$ above. Other factorizations with substantial quotient action remain possible.

See the [log](log.md) and [dated records](trace/README.md). The results concern a restricted matrix class and its use in the specified encoder. No full encoding circuit is claimed.

## Finite checks

Run with Python 3.10 or newer and assertions enabled.

    python3 -IB -Werror check.py
    python3 -IB -Werror lift.py

[Walk output](checked.txt) checks both directions of the table computation on an impulse and a fixed seeded binary vector in parallel. It verifies that applying the original matrix recovers the inputs and tests the leading minors in the example up to dimension 256 of the polynomial module. [Lifting output](lift.txt) checks 720 small quotient solutions with changing representatives and pairings. These tests exercise the algebraic identities. They do not synthesize the CNOT schedule, measure circuit depth or certify the asymptotic proof.
