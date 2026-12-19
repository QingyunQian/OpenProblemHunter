# A two-pass rate obstruction for qubit check weight at most eight

For [PC-90427](https://github.com/OpenRSI-Foundation/physics-commons/issues/3513) we prove that a family with check weight at most 8 and linear distance has
$$\limsup k/n\le79/159<1/2.$$
In particular any positive example must allow weight at least **nine**. No column bound, CSS hypothesis or purity assumption is needed. This is an obstruction for fixed small weights, leaving arbitrary larger constants open. Background on small weights includes [Wang et al.](https://arxiv.org/abs/2601.15446) and the weight-four graph argument in [#2425](https://github.com/OpenRSI-Foundation/physics-commons/issues/2425).

Work over binary Pauli space with its symplectic pairing. We may restrict to a subsequence with rate bounded away from zero. Split off all one-site stabilizer factors, which fixes those qubits and leaves the same logical dimension and distance, without increasing any check weight. Indeed every other stabilizer uses identity or the fixed axis there and can be cleared. Logical representatives can be cleared in the same way. Use $n$ for the remaining length, tending to infinity. This removal can only increase the rate.

Let $S$ be the stabilizer space, $m=n-k$, and $r$ the rank spanned by all weight-two stabilizers. Choose a basis of $S$ starting with $r$ such checks and complete it from the given presentation. Total row weight is at most $8m-6r$. At every site the syndrome map on its two-dimensional Pauli space is injective since there is no weight-one normalizer.

### Counting lemma

Restrict allowed Pauli directions at each site to a subspace of dimension 0, 1 or 2, with direct sum $W$. Take a subset of the basis rows spanning the syndrome tests on $W$, independent as functionals there. Write $b$ for their count. At each site take the span of the allowed directions with restricted syndrome of weight one or two. Their total dimension is $x$, and the total number of weight-one directions is $y$. Let $D$ be the sum of the local costs, each cost counting rows acting nontrivially as a functional on that site's allowed subspace. Then
$$2D\ge5\dim W-2x-y,\qquad y\le b+r,\qquad x\le b+\dim(S\cap W)+o(n).$$

For one allowed axis the scalar inequality follows by cost 1, 2 or higher. With two axes, local multiplicities $a_1,a_2,a_3$ sum to the cost $c$, and the three syndrome weights are $c-a_i$. At least two labels occur. For $c=2$ there are two independent singletons, for $c=3$ the light directions span both axes, and for $c=4$ at least one is light. Above four the claim is automatic. The weight-one directions are independent as input vectors since at a site at most two are possible and they are distinct. Repeated singleton syndromes give independent differences to one representative per syndrome. Each difference has full syndrome zero and weight two, hence belongs to $S$ once distance exceeds two. This proves the second bound.

For the third bound choose independent light directions locally, using each as an edge on $b$ check vertices plus a common extra vertex for singletons. The columns of this graph incidence matrix after deleting the extra row are precisely the selected syndromes. Each cycle of length below distance gives a stabilizer in $W$, as the sum has zero full syndrome and physical weight at most the cycle length. Parallel edges allow two-cycles. Repeatedly remove one edge from such a cycle until none remain. The removed cycles are independent by the deletion order and remain so in Pauli space by the local selections.

The remaining graph has at most $b+o(n)$ edges. Otherwise on a subsequence it has excess at least $\epsilon n$ over vertices. Prune degree zero and one, preserving this excess lower bound, to obtain a simple graph with minimum degree two and average degree at least $2+\epsilon$ for large $n$. Start a nonbacktracking walk on a uniform directed edge, choosing uniformly among forward edges. Directed edges remain uniform. The mean conditional entropy in nats of $l$ further steps given the first edge is $l\sum_v d_v\log(d_v-1)/\sum_v d_v\ge l\log(1+\epsilon)$ by convexity of $d\log(d-1)$ on $[2,\infty)$. If the girth exceeds $2l+2$, such walks from a fixed edge have distinct endpoints, bounding entropy by $\log(n+1)$. Take $l$ just above $\log(n+1)/\log(1+\epsilon)$, possible since distance is linear. This contradiction proves the lemma.

### Second pass through the symplectic complement

First use the whole space and let $U$ be the direct sum of the selected light spans with $u=\dim U$. The lemma with $b=m$ gives
$$2u\ge 10n-17m+11r,\qquad \dim(S\cap U)\ge u-m-o(n).$$
Now take $W=U^\perp$ in the symplectic sense. It is again sitewise, of dimension $2n-u$. The rank of restricted tests is exactly
$$h=m-\dim(S\cap U)\le2m-u+o(n)$$
by nondegeneracy. Use an independent subset of the original basis on this restriction. In this second pass the local cost sum is at most $8h$, even when both axes are allowed. Applying all three inequalities gives
$$16h\ge 5(2n-u)-2(h+m)-(h+r)-o(n).$$
Combining yields $159m\ge80n+76r-o(n)$, proving the rate bound. In particular stabilizers generated by short cycles were counted rather than assumed absent.

Run **python3 -IB check.py** to verify the local tables and final nonnegative combination exactly. The asymptotic argument is analytic.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
