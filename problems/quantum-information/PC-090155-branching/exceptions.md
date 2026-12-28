# A bound in terms of the number of sites with two high incidences

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** In any given pure CSS presentation of check weights at most four, let $h$ count the sites meeting at least three X rows and at least three Z rows. For $k\ge1$,
$$
                       d^2=O(n(1+h)).
$$
There is no degree hypothesis, and the constant is absolute. The result for $h=0$ is proved separately in [the main argument](layers.md). We explain the additional steps because multiplying a distance loss at every level of the shortening forest would not give this bound.

## Normalization with designated exceptions

Designate the $h$ sites in the given presentation. Only the other sites must retain the smaller-incidence condition. As in [normalization](normalization.md), remove one-site factors and choose a basis of least total weight subject to those requirements and the row bound. A sublist forming a basis is an admissible starting point. We assume distance above a sufficiently large absolute constant throughout. The original $n,h$ serve as upper bounds after removal of fixed sites.

Both incidences are at most 39 even at the designated sites. In fact a Z basis row of size greater than two can never contain two sites with the same A set. The corresponding pair is a Z stabilizer by distance. The row is the sum of that pair and the row with the pair cleared. One of the two summands can replace the basis row, and either replacement uses strictly fewer positions, all from the old row. This contradicts minimality. The counting proof with a first X row and a distinguishing X row in [normalization](normalization.md) now applies at every site. The same argument with X and Z exchanged gives the second incidence bound.

Let $H$ be the current sites with both incidences at least three, so $|H|\le h$. All weight-two exchange arguments at sites with B sets of size at most two remain valid. For B sets of size three or more, a site outside $H$ has X incidence at most two, including if it was designated.

## The local estimate

Define heavy edges only for $|A|\ge3, |B|=2$, as before. Keep the definition of low sites. For a connected set $V$ of vertices of this heavy graph avoiding Z incidence one, use the notation of [motion.md](motion.md). Exclude $H$ from the low set $U$. Mark as boundary labels all X rows touching a crossing heavy edge **or** meeting $H$ anywhere, including outside $R$. Write $g_V$ for the number of X labels occurring in $R$ that meet $H$ anywhere. Then the estimate has the same form with
$$
                 |E_V|=O(1+b+g_V)
$$
and the same absolute bounds on path lengths, row and column weights. Include $H\cap R$ in $E_V$.

Here are the changes to the counting proof.

* The lower bound uses $\sum_{e\in U}m_e\le4v-2w-b$, still true on dropping the incidences at $H$. Only the number of boundary labels changes, to at most $39b+g_V$. The piece estimate still holds since omitted sites can only use up slots.
* A nonboundary X row meets no site of $H$. In particular the string arguments and parity are unchanged. In a positive piece with a residual pair $q,q'$ outside $R$, both sites belong to nonboundary rows. If their common B set has size at least three, both A sets have size at most two. The [external pair proof](normalization.md#external-pairs-in-the-local-count) therefore applies unchanged. In replacing a Z row by a sum there, the only possible increase occurs where the A set has size at most two.
* The charge for boundary pieces is at most $8(39b+g_V)$. The cycle-rank and loss estimates and the construction of short paths follow. Every site in $H\cap R$ is incident to a boundary label.

For any disjoint collection of sets $V$, the sum of $g_V$ is $O(h)$. Indeed at most $39h$ X rows meet $H$. Each has at most four sites and each of these has at most 39 Z incidences. This observation also applies to the collection of components at a fixed level of the forest.

## Truncating the cost estimate

Make the *entire* pivot deletion in [layers.md](layers.md), reaching all vertices at finite height. Every low site still survives. Write $E_r$ for the sum of exceptional counts over components at level $r\ge1$, and $b_r$ for their total number of crossing edges. Then
$$
 E_r=O(b_r+h),\qquad \sum_{r\ge1} b_r\le n.
$$
The first assertion uses at least one crossing edge per component, and the second uses the fact that adjacent finite heights differ by at most one.

Set $t=1+h$ and $L=\lceil\sqrt{n/t}\rceil$. Among levels $L,\ldots,2L-1$ choose $r_0$ with $b_{r_0}\le n/L$. Empty levels are allowed. Thus $E_{r_0}=O(\sqrt{nt})$. For any shortened X normalizer $c$ and its original lift $y$, at most
$$
                       E_{r_0}+O(|c|)
$$
nonzero pivot entries occur at heights **at least** $r_0$. This is the fixed-level estimate of [the short-support argument](layers.md#a-uniform-bound-for-lifts-with-small-support), which holds for arbitrary $|c|$. In detail, every such pivot belongs to the support of the level-$r_0$ component of its vertex. If nonexceptional, its value is given by the low-site formula in that component. Each nonzero coordinate of $c$ enters only boundedly many such formulas, by incidence and the fixed path radius.

At smaller heights use the subtree charges of [layers.md](layers.md#charging-the-lifting-cost-only-once). The sum of their coefficients is $O(n+Lh)=O(n)$. The coefficient paid by any one coordinate in any *single* level is $O(1)$. For direct terms this follows from bounded incidence. A term routed by a row of the correction matrix involves only sites within bounded distance in the original incidence graph. Each such site meets at most 39 of the components of that level. This also bounds the charges for the difference between the cleared and original pivots. We obtain costs $c_i^*\ge1$, independent of $c$, with
$$
 \sum_i c_i^*=O(n),\qquad
 \max_i c_i^*=O(L),\qquad
 |y|\le O(\sqrt{nt})+\sum_i c_i^*|c_i|.                     \tag{1}
$$
Here the $O(|c|)$ charge at level $r_0$ has been incorporated into the individual costs. The additive term pays once for the deep exceptional entries, regardless of the height of the entire forest.

## One additional large block

Perform the same bounded shear in each unreached heavy component, using its new exceptional set. A component with $g_V=0$ still has a bounded block of exceptional heavy sites. All components with $g_V>0$ together have $O(h)$ exceptional sites because $\sum_V g_V=O(h)$. Put their exceptional heavy sites and all surviving $H$ sites in **one** block. Any remaining Z row meeting $H$ belongs to a component with $g_V>0$, since each such site has a nonempty A set. The Z columns of marked sites are unchanged by the shear. Thus every remaining Z row meets at most one block. Other high X sites outside Z support form singleton blocks as before. The bounded shear preserves the two cost bounds in (1) up to constants, and it changes ordinary Z weights by a bounded factor.

Apply the elimination in [weighted.md](weighted.md) with small blocks of bounded size and one block of size $O(t)$. We give the needed accounting explicitly.

1. A nontrivial X relation supported in a block has cost $O(tL)=O(\sqrt{nt})$, proving the result by (1). Otherwise clear the dependent marked columns and eliminate all basis columns as there. Z logicals still lift by zero on marked sites. Each Z row has final weight $w'=O(t)$, since clearing it adds a combination of at most the block size in **original** bounded-weight pivot rows.
2. For X lifts charge the small blocks as in the weighted argument. The cost sum stays $O(n)$. For the single large block simply pay its entire cost, at most $O(tL)$, once for the lift. There is no multiplication by the number of pivots meeting a given low site.
3. The graph argument with no marked columns gives a minimum of the two distances, weighted for X and ordinary for Z, of order at most $O(w'+\sqrt{w'n})$. Indeed if the minimum exceeds $16(w'+1)$, the disjoint shells in that proof give a total cost at least a constant times its square divided by $w'$. As $w'=O(t)$ and $t\le n+1$, this gives $O(\sqrt{nt})$.

Either logical now lifts with ordinary weight $O(\sqrt{nt})$ in the original code, proving the theorem.

## A consequence for Pauli checks using two labels per site

Suppose a general commuting Pauli generating list of weight at most four uses at most two distinct nonidentity labels at each site. Let $h$ count sites where each of the two occurs at least three times. By single-site Clifford changes make all labels X or Z. Write $(P\mid Q)$ for the binary X and Z parts of the rows. Use the symplectic double with CSS check matrices
$$
                       H_X=[P\mid Q],\qquad H_Z=[Q\mid P].
$$
They commute by the original symplectic equations. Every row still has weight at most four. The ranks are both $n-k$, giving $2k$ encoded qubits. An X normalizer vector is a commuting original Pauli in binary form. It is nontrivial if it is not in the original stabilizer row span. Its Hamming weight is at least the physical Pauli weight. Exchanging halves gives the same conclusion for Z. Thus both CSS distances are at least $d$. The double has $2h$ sites counted by the CSS theorem and length $2n$, proving $d^2=O(n(1+h))$ in this setting as well. This doubling argument follows [Zhang and Cui](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md) and the [earlier incidence-four proof](https://github.com/QingyunQian/OpenProblemHunter/blob/5de2c0c8e883f296477c5bd0f10bda098b618f41/problems/quantum-information/PC-090155-incidence-four/proof.md).
