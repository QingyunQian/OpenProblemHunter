# A one-sided weighted bound for bounded sets of exceptional CSS columns

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Consider a pure CSS presentation $H_X,H_Z$ with positive logical dimension. The Z checks have weight at most $w$. All X columns have weight at most two except for a marked subset partitioned into blocks of at most $B$ columns each. Each Z check meets at most one such block. Assign each coordinate a cost $c_i\ge1$ and set $C=\sum_i c_i$, $L=\max_i c_i$. Write $D_X$ for the minimum **cost** of a nontrivial X logical and $d_Z$ for the minimum **ordinary weight** of a nontrivial Z logical. Then
$$
\min(D_X,d_Z)=O_{B,w}(\sqrt C+L).
$$
No X row weight bound or Z column weight bound is needed. For no marked columns, the term $L$ can be dropped. The useful case is $C=O(n)$ and $L=O(\sqrt n)$.

The weighted graph method and the marked-column criterion are due to [Zhang and Cui, equation (5) and Theorem 1](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md), building on [Hastings, Section III](https://arxiv.org/abs/2308.10264). Here block cardinality is bounded, and the argument below keeps track of an arbitrarily uneven cost on one logical type. We give the details to specify how these costs pass through the block elimination.

## No marked columns

Adjoin one X row equal to the sum of all the others. Use checks as vertices and coordinates as edges. Each column now has two endpoints or is zero. A zero column alone is a Z normalizer and, if $d_Z>1$, is a Z stabilizer. Such columns may be dropped. Thus the resulting graph may have parallel edges. Its cycle space is the Z normalizer and its cut space is the X stabilizer space. Write $D=\min(D_X,d_Z)$ and assume $D>16(w+1)$, since otherwise the conclusion already holds.

Each Z check is a disjoint union in edge support of simple cycles of length at most $w$. Each of these cycles is itself a Z stabilizer by $d_Z>w$. Thus we may replace the Z generating list by the individual cycles.

Choose a nontrivial X logical $A$ of minimum cost. Its edges form a connected set under the adjacency of lying in one of these cycles. Otherwise each connected part separately has even intersection with every cycle of the list. Some part must be a nontrivial X logical, contradicting minimal cost. This reasoning includes an isolated edge as a connected set of size one.

Center graph balls at an endpoint of an edge of $A$. For an integer $r\ge1$ let $I_r$ consist of the edges with both ends at distance at most $r$ from the center, and let $J_r$ consist of edges joining distances $r$ and $r+1$. If $2r+1<d_Z$, then
$$
c(J_r)\ge c(A\cap I_r).
$$
Indeed, use a breadth-first tree of the ball. The restriction of $A$ to $I_r$ is a cut since every fundamental cycle has length at most $2r+1$ and hence is a Z stabilizer. Adding the corresponding sum of X rows of this ball clears every edge of $I_r$ and changes only $J_r$ outside it. Minimal cost proves the inequality.

For $D/8\le r\le D/4$, if $A$ is contained in $I_r$ the right-hand side is at least $D$. Otherwise take a simple chain of adjacent edges of $A$ from the center edge to the first one outside $I_r$. The maximum endpoint distance starts at one and increases by at most $w$ in each step since consecutive edges lie on a cycle of length at most $w$. Thus $I_r$ contains at least $r/w$ distinct edges of the chain, each of cost at least one. We may take $w\ge2$ throughout. Summing over these integer radii, the $J_r$ are disjoint, giving $C=\Omega_w(D^2)$.

## Elimination of bounded marked blocks

Within each marked block choose a basis $P$ of the restricted Z columns. Each remaining column of that block is the sum of a subset of $P$. The corresponding relation supported on this column and the subset is an X normalizer of cost at most $BL$. If any is nontrivial the bound follows at once. Assume all are X stabilizers. They give identity pivots on the nonbasis marked columns. Use these pivots to clear the other X rows there, then delete the pivot rows and the nonbasis columns, restricting Z checks. In particular no unmarked X column has changed. This step preserves logical dimension, since a Z stabilizer supported on deleted columns would pair nontrivially with an X pivot. Any X logical after this step lifts by zero there, and clearing the pivots would witness triviality in the shorter code if the lift were trivial. A Z logical extends uniquely to satisfy the X pivots, with triviality of a lift implying triviality by restriction.

For each block choose as many original Z rows as there are columns in $P$, with invertible restriction to $P$. Choices in different blocks are disjoint by hypothesis. Invert each submatrix by combinations of the chosen rows. The resulting Z pivots have weight at most $Bw$ and are the identity on all remaining marked columns. Use them to clear the other Z rows on these columns. Each resulting row has weight at most $(1+B^2)w$. Now delete the pivot rows and their columns, restricting all X rows. The same identity argument with X and Z exchanged preserves dimension. The combined lift of a Z logical is by zero at the basis columns followed by extension to satisfy the first X pivots. Since those X pivots involved marked columns only, this second extension is also zero. Thus the final ordinary Z distance is at least $d_Z$.

An X logical lifts by correcting at each marked basis column whose Z pivot it violates and then by zero on the nonbasis marked columns. Charge each remaining unmarked coordinate $i$ its original cost plus the costs of all basis columns with Z pivots meeting $i$. These charges dominate the cost of every lift. Their sum is at most $(1+Bw)C$ because each pivot meets at most $Bw$ unmarked coordinates. The X distance in these new costs is therefore at least $D_X$. The graph proof applies with the new Z row bound and proves the claim.
