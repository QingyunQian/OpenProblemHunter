# Counting exceptions in an arbitrary Pauli presentation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Let a commuting qubit Pauli list of weights at most four generate a code with $k>0$. Call a site exceptional if it uses all three nonidentity labels or if at least two distinct labels each occur at least three times. If $e$ is the number of these sites, then
$$
                          d^2=O\big(n(1+e)\big).
$$
Only the number of exceptional sites occurs in this estimate, regardless of the number of original rows touching them. This bound can be weaker than [the earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/12131) on lists with many three-label sites. It removes the restrictions on the incidence and arrangement of the two-label sites with at most two uses of the minority label.

## A version with heavier rows near designated sites

We first extend the [CSS theorem with exceptions](exceptions.md). Designate $h$ sites of a CSS presentation. Suppose that each check has cost at most four when sites outside this set have cost one and designated sites have cost one half. At each undesignated site require the smaller incidence to be at most two. Then again $d^2=O(n(1+h))$. These check costs are used only to constrain the presentation. They are independent of the logical lifting costs in the proof.

Here are all the changes.

**Incidence.** Take $d>8$, clear one-site factors, and minimize total ordinary row weight among bases satisfying the hypotheses. No row has more than eight sites. Every nonempty proper subset of a Z row has nonzero X syndrome. Otherwise it and its complement in that row give pure Z stabilizers, by distance. One of them can replace the row, lowering total weight without increasing any incidence or check cost. The analogous fact holds for X rows.

At a fixed site $p$, every Z basis row through it can therefore be generated as follows. Start with $p$. While the X syndrome is nonzero, take the first unsatisfied X check in a fixed order and include some new member of it. Along a path inside the target row there is always such a member. There are at most seven choices since an unsatisfied check contains an already selected site. A path stops when its syndrome vanishes or its size reaches eight. Each target is reached, so there are at most $M=\sum_{j=0}^7 7^j$ possible rows. This bounds both incidences by symmetry. The bound is independent of the starting incidence and of $h$.

All pair replacements used in normalization remain admissible whenever the previous incidence conditions for the replacement hold. They either use a subset of the old row or insert a row of ordinary weight two. In particular an X row on a disjoint union of two equal-B pairs is excluded by the proper-subset argument.

**Clean rows for the local count.** There are at most $Mh$ Z rows of weight above four, since every such row meets a designated site. Use $H$ for the sites with both incidences at least three as in [exceptions.md](exceptions.md). Form a set of X labels consisting of those touching any designated site and those touching any site on a Z row of weight above four. There are $O(h)$ such labels by bounded incidence. For a component on $V$, let $g_V$ count these labels occurring in its support. As before, the sum over disjoint $V$ is $O(h)$. Include these labels among the boundary vertices, besides at most $Mb$ labels on crossing heavy edges. Thus every nonboundary X row has weight at most four and meets only Z rows of weight at most four, including outside $V$.

For clarity, the following checks track each use of the weight bound in [the local proof](motion.md).

* Write $z_V$ for the number of Z rows of weight above four in $V$. The low-site incidence budget increases by at most $4z_V$. The total score lower bound becomes $12(\rho-1)+3b-12z_V$. Each of these Z rows meets a boundary label counted in $g_V$, since there are no empty A sets. One X label meets at most $8M$ Z rows, so $z_V\le8M g_V$.
* In a retained piece $D$ containing $c_D$ boundary labels, the upper bound (1) becomes $R_D\le10-2l-8u-2a+8c_D$, allowing four extra slots for each such row. Allocate $16c_D$ to this junction when $c_D>0$. The loss is nonnegative, and its size is bounded by a constant times $c_D$ plus the loss. The total boundary allocation is $O(b+g_V)$.
* The strings have nonboundary letters only. Every exterior Z row used in their proof touches a step at a nonboundary letter. The alternating argument can require a slightly longer interval. If an X label belongs to the common symmetric difference on ten consecutive intervening sites, it occurs on at least nine distinct sites, impossible even for a boundary X row. Thus one may use alternating segments of 27 letters instead of 17. Positive components disjoint from boundary labels consist of weight-at-most-four rows. In the external-pair argument the two exterior Z rows meet the low pair site of a nonboundary label and have weight at most four. The sites $q,q'$ on those nonboundary X rows are undesignated. This is exactly what the argument needs.

The score gap between twelve and eight per independent cycle is unchanged. The exception count is $O(1+b+g_V)$ as before, with the path and size constants enlarged. All remaining arguments use only bounded incidence, bounded row weights and this local conclusion. In particular neither the forest estimates nor the final graph estimate requires weight four. Thus the proof of (1) in [exceptions.md](exceptions.md) and its large-block elimination apply verbatim with these fixed constants.

## Applying the symplectic double

At an unexceptional site choose axes so that only X and Z are used. At exceptional sites choose any Pauli axes. Write $(P\mid Q)$ for the binary X and Z parts of the generators, so Y contributes to both parts. As in the [two-label case](exceptions.md#a-consequence-for-pauli-checks-using-two-labels-per-site), the CSS matrices $[P\mid Q]$ and $[Q\mid P]$ define a code of length $2n$ and dimension $2k$ in logical qubits, with both distances at least the original distance.

Designate both copies of each exceptional site. An original nonidentity factor contributes cost at most one to each doubled row, even when the original factor is Y. At every other doubled site the two incidences are the original multiplicities in one order or the other. The generalized CSS estimate with $h=2e$ proves the claim.
