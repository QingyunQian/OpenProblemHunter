# A linear inverse adder and a support obstruction for the line encoder

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Choosing the intermediate spaces for a given matrix

Let $G=A\rtimes H$, with $A=\mathbb F_2^m$ and $h\in H$. Write $g=|G|$, $u\in A$ and
$$
                T=(1+[u])[h],\qquad U=1+T
$$
acting by left multiplication. For **every** such choice there is a CNOT adder for $U^{-1}$ of size $O(g)$, depth $O(m+1)$ and $O(g)$ clean workspace. The same holds for the transpose. In particular this applies to each member of the family in [equation (3)](proof.md). The spaces used now depend on $u$.

Let $A_j=\operatorname{span}\{u,hu,\ldots,h^{j-1}u\}$ starting with $A_0=0$. Let $d$ be the first $j$ for which $h^j u\in A_j$. Then $0\le d\le m$. In the product for $T^j$ the multiplier before $[h]^j$ is the sum of the elements of $A_j$ for $0\le j\le d$ and vanishes at $j=d+1$. This follows by expanding the product, since at the first dependence each subset sum occurs evenly. Thus $U^{-1}=\sum_{j=0}^d T^j$.

Let $D_j$ consist of vectors constant on sets $A_j x$ for $x\in G$. They have dimension $g/2^j$ for $0\le j\le d$. The operator $T$ maps $D_j$ into $D_{j+1}$ for $j<d$. In fact at $x$ the new entry is the XOR of the entries at $h^{-1}x$ and $h^{-1}[u]x$, interpreting these as group addresses. The image under left multiplication by $h^{-1}$ of $A_{j+1}x$ consists of exactly two sets of the form $A_j y$ because $A_{j+1}=hA_j\oplus\langle u\rangle$. Thus in compressed coordinates this is one XOR of a disjoint pair per output. Inclusion $D_{j+1}\to D_j$ just copies a value twice.

Starting with $x$, compute compressed copies of $T^j x$ in successive fresh banks by these pair sums. From the deepest bank upward, add the partial sum into the bank one level above using inclusion. At level zero add the answer into the desired target and uncompute. One may start with a fresh copy of $x$ to leave the source untouched. Each level takes constant matching depth in each direction and the total number of bits in the banks is below $2g$. The case $d=0$ is direct. Reversing the gate order and swapping CNOT controls and targets transposes the full linear map. To extract a transpose with clean scratch, inject into the selected output coordinates, apply that transposed circuit, add the desired input coordinates to the destination and undo. This has the same asymptotic bounds.

This also gives a shear using an $O(g)$ bank in arbitrary initial state. For the full linear circuit $F$ of the clean construction write $U^{-1}=P F J$ with input injection $J$ and output selection $P$. Use the bank twice, once with $Jx$ added and once without. Add the selected output of $F$ each time and restore the bank each time. The terms due to its initial contents cancel. This equality of reversible linear maps also holds for superpositions entangled with the bank.

## Why these fast inverses cannot by themselves supply the dense line maps

Consider the last extension in the tower of [Yu and Qian, §§4–6](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-90445/proof.md). Now write $h_0=|H|=\Theta(m)$, $g=2^m h_0$. The Cayley graphs of $H$ have bounded degree and a uniform spectral gap with the specified lazy generating lists. In particular their diameter is $O(\log h_0)$, since a power reducing the nonconstant operator norm below $1/h_0$ has all entries positive.

We bound the number of factors in the following class of factorizations. All maps have a bounded number of address registers per layer, each of length $g$. Allow factors of the following kinds.

* An arbitrary bounded-column-weight matrix, or a lifted quotient map with column weight $O(h_0)$.
* The regular action of an invertible matrix of bounded block size over the binary group algebra, or its inverse, using at most a fixed number $s$ of group elements in the **original** matrix, whose projections to $H$ all belong to one abelian subgroup. Either translation direction is allowed. The subgroup may depend on the factor.

Allow also transposes of the group matrices and their inverses, and permutations of the address wires. Each $U^{-1}$ above is of the second kind. The bound applies equally to layers of a bounded number of parallel or added such maps by column subadditivity. These are restrictions on a decomposition of the binary map.

**Claim.** Any product with a column of weight $\Omega(g)$ needs $\Omega(\log h_0)=\Omega(\log\log g)$ factors. In particular no bounded number of these factors realizes the dense pivot inverse required for the line construction.

**Size of an abelian subgroup.** Let $J\le H$ be abelian, of index $q$. Choose representatives for the cosets $Jx$, including the identity. For each representative $x$ and each generator $s'$ write $xs'=a_{x,s'}x'$ with $a_{x,s'}\in J$. Along a length-$L$ word this accumulates a product in $J$ followed by one representative. For words of length at most $L$ there are at most $q\binom{L+Dq}{Dq}$ outcomes, where $D$ bounds the generating list size, by counting multiplicities of the at most $Dq$ possible increments. With $L=O(\log h_0)$ the diameter bound makes this at least $h_0$. Thus $q=\Omega(\log h_0)$. Otherwise along a subsequence $q=o(\log h_0)$, the logarithm of the upper bound is at most $\log q+Dq\log(e(1+L/(Dq)))=o(\log h_0)$. This argument does not require $J$ to be normal.

**Support.** For the second kind of factor, let $A'$ be the span of all $J$ translates of the at most $s$ elementary abelian components of its group elements. Then $\dim A'\le s|J|$. The entries lie in the group algebra of $A'\rtimes J$, of order at most $|J|2^{s|J|}$. The regular binary matrix preserves the partition into the corresponding cosets with all block labels included. Invertibility preserves the same partition for the inverse. Thus a column of any allowed factor has weight at most
$$
                     2^{O(\log h_0+h_0/\log h_0)} .
$$
This bound covers the first kind as well. Column weights multiply as upper bounds under composition. Reaching $\Omega(g)$ thus needs $\Omega(\log h_0)$ factors because $m=\Theta(h_0)$.

For the application, [Zhu, Lin, Zheng and Wang, §4](https://arxiv.org/abs/2612.26879v1) identify the dense square pivot inverse. One can see the required column weight directly from [the line formulas of #4694, §6.1](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-90445/proof.md). On a free input column of a line, $Q=(C\otimes I)S$ applies the completion $M^{-1}W_f$ followed by a local matrix. On a free column $Q^{-T}$ has bounded weight since $S^{-T}$ fixes that column. Thus in $E=Q_A^{-T}\boxtimes Q_B$ a free logical X input has weight at most a constant times one plus the maximum column weight of $M_B^{-1}$, because $W_f$ is sparse and the block products are compositions. The logical Z input gives the same assertion for $M_A^{-1}$ by applying $E^{-T}$. These inputs must reach weight $\Omega(g)$ when distance is linear and the label sizes are fixed. The two inverses must therefore each have a column of weight $\Omega(g)$.

This proves a restriction on a proposed use of the fast inverse construction. A nonabelian projected support, other factor types or a growing number of factors are still possible. A count of factors is not a lower bound on the size of general Clifford circuits.
