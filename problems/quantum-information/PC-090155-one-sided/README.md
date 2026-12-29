# PC-90155 · A one-sided overlap condition for square-root distance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A qubit CSS code with $k>0$ and X and Z check weights at most four satisfies $d^2=O(n)$ if any two distinct X rows intersect in at most one position. The Z rows may overlap arbitrarily. Interchange X and Z if desired. The condition applies to a generating list and does not impose an input column weight bound.

* [Theorems and main proof](proof.md) also give $d^2=O(n+\sum_j b_j^2)$ with $b_j$ the cluster sizes of exceptional sites, at a fixed absolute graph radius. This covers $O(\sqrt n)$ exceptional sites and arbitrarily many well-separated bounded clusters. A Pauli corollary allows exceptions for three axes and repeated nonidentity agreements.
* [Shortest paths](paths.md) establishes the new structural lemma. Closing the Z list under minimal short dependencies makes extra intersections on consecutive path rows impossible. A connected family of rows at a site can be shortened using a single pivot. This rules out additional rows in a long interval even if they overlap path rows. The argument also treats distant repetitions.
* [Projection](projection.md) gives the remaining low-column expressions. It checks the assumptions for the projection in [#12259](https://github.com/OpenRSI-Foundation/physics-commons/issues/12259). The final block bound is [Zhang and Cui, Theorem 1](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md).
* [Connected examples](family.md) have $n=8L^2+(L-1)^2$, $k=1$, $d=L$, and linearly many sites of incidence $(3,3)$ in the specified independent list. No weight-at-most-four pure Z generating list of the same Z space can satisfy the old linearity condition.
* [Work log](log.md) and [selected records](trace/README.md) describe development and checks.

The general [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155) allows arbitrary Pauli generators of weight at most four. This proof gives no uniform square-root conclusion for unrestricted large clusters of overlaps on both CSS sides, or for unrestricted Pauli axes.

## Reproducing the diagnostics

Run from this directory with Python 3.10 or newer, assertions enabled and no third-party modules.

    python3 -IB -Werror check.py
    python3 -EB -Werror family.py

The second command allows the local import from check.py. Compare [the window and cycle output](checked.txt) and [the family output](family.txt).

The first script enumerates the short Z stabilizers and maximum linear subfamilies on two periodic samples of distance two. It also enumerates all choices of the two matchings on six neighboring rows and decorations by K labels with at most two occurrences, filtering for local X linearity and the candidate row in §4 of the path proof. At the specified extra site the three labels are saturated, so every incident row is found by testing triples of partners. The local windows need not extend to global codes.

The second script checks the ranks, commutation, connectedness, X linearity, incidence counts, and disjoint pairs of logical families for eight sizes. Through $L=9$ it also enumerates short Z supports by equal X syndromes of subsets of size at most two. Since $d\ge5$ there, these are exactly the nonempty Z stabilizers of weight at most four. The scripts test finite claims. They do not formally verify the distance theorem.
