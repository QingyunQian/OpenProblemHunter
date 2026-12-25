# No shared XOR facet with one ternary party and two unrestricted parties

Three parties with at most three inputs at one site and no bound on the other two input counts, also allowing any number of additional one- or two-input parties.

Every nontrivial classical full-correlation facet in these formats is strictly violated using equatorial qubit measurements on a GHZ state. The ternary step uses the unique dependence of four deterministic response classes. It forces a joint bipartite support graph of incidence rank at most four, on which rigidity excludes even phase-optimal facets.

## The phase relaxation and the span test

Write the bias functional as a nonzero real tensor $`T`$. Normalize its maximum over products of sign vectors to 1. The classical full-correlation body is full dimensional and centrally symmetric since sign vectors span each coordinate space and one party can reverse all signs. Thus a supporting inequality is a facet exactly when the maximizing sign tensors **linearly span** the entire tensor space. Indeed all have value 1, so the affine dimension is their linear dimension minus one. Projecting away unused input settings preserves this span property.

Let the phase norm be the maximum modulus of the multilinear form over independent unit complex entries in each vector. It is attained as a quantum bias. Absorb the overall phase into one party and use observables with off-diagonals $`e^{i\theta}`$ and $`e^{-i\theta}`$ on the state $`(|0\ldots0\rangle+|1\ldots1\rangle)/\sqrt2`$. The correlation is the cosine of the sum of the local angles. Thus it suffices to prove that a facet with phase norm 1 is a signed coordinate. Such a coordinate allows perfect classical success.

## A two-party rigidity lemma

Let $`M`$ be a matrix with phase norm at most 1 and a sign pair $`(x,y)`$ of value 1. Set $`W_{ij}=M_{ij}x_i y_j`$. The real part at phases $`x_i e^{is u_i}, y_j e^{-is v_j}`$ has a maximum at $`s=0`$. Its second derivative yields

```math
Q(u,v)=\sum W_{ij}(u_i-v_j)^2\ge0 .
```

For any other maximizing sign pair $`(x',y')`$, take $`u_i=x_i x'_i`$, $`v_j=y_j y'_j`$. Then $`Q=2-2=0`$, so the vector lies in the kernel of this positive semidefinite form. At each row we get $`\sum_j W_{ij}(1-u_i v_j)=0`$ by multiplying the kernel equation by $`u_i`$. Hence **every signed row total is constant on maximizers**, and so is every column total.

If the maximizing products span all matrices, the matrix supported on a single row of $`M`$ equals its signed row total times $`M`$, by evaluation on the spanning products. The same holds for columns. Only one entry is possible. This proves the bipartite base case using phases alone. A one-party case follows directly by maximizing each nonzero coefficient.

## Removing binary parties

For a two-input party the two sign representatives modulo negation are $`(1,1),(1,-1)`$. Their slices $`S_+,S_-`$ are obtained by contraction with $`T`$. The full span requires the maximizing products in **each** slice at value 1 to span the remaining tensor space, since the two representatives form a basis. A simultaneous reversal at another party absorbs the choice of representative. Each slice has phase norm at most 1.

If the smaller format has the signed-coordinate result, the two slices are signed coordinates. If different, phases at a site where the two coordinates differ can make their evaluations 1 and $`i`$ (using a common phase too). The two original entries in the first party's linear form then have absolute values $`|1\pm i|/2`$ and their phases can be aligned to reach $`\sqrt2`$. If identical in support, inverting the two slices gives just one signed coordinate. A one-input party can simply be removed. We may apply this argument after proving the three-party core, and also within it whenever one of the three sites has at most two used settings.

## The four ternary slices

It remains to deal with format $`3\times b\times c`$, with $`b,c\ge3`$ and unused input settings deleted. Choose the four representatives

```math
h_1=(1,1,1),\quad h_2=(1,-1,-1),\quad h_3=(-1,1,-1),\quad h_4=(-1,-1,1).
```

Let $`M_s=T(h_s,\cdot,\cdot)`$. Their sum is zero. Write $`S_s`$ for the linear span of sign products giving value 1 on $`M_s`$, or zero if none exist, and $`N_s=S_s^\perp`$ in matrix space.

**Directness.** If $`Z_s\in N_s`$ and $`\sum_s Z_s=0`$, all $`Z_s`$ vanish. Indeed there is a tensor $`Z`$ with these four slices, since the sole dependence of the $`h_s`$ is their sum (explicitly take $`\sum_s h_s\otimes Z_s/4`$). This tensor vanishes on every maximizing product of $`T`$, so is zero.

Let $`G`$ be the union of the four bipartite supports, with $`e`$ edges and $`c_0`$ connected components. Consider the vector space of edge arrays

```math
\mathcal D=\{(u_i+v_j)_{ij\in G}\}.
```

Its dimension is $`b+c-c_0`$, by the one constant shift freedom in each component. For every saturated slice, the value of $`D\circ M_s`$ on its maximizing products is one linear functional of $`D\in\mathcal D`$, by the row and column lemma. Here $`\circ`$ denotes entrywise multiplication, with zero entries outside the support. If these functionals all vanish for some $`D`$, then $`D\circ M_s\in N_s`$ even on unsaturated slices. They sum to zero. Directness forces every product matrix to vanish, hence $`D=0`$. Consequently

```math
b+c-c_0\le \#\{\text{saturated slices}\}\le4. \tag{1}
```


## Eliminating the small supports

If $`G`$ is a forest, signs on edges are freely assignable as products of vertex signs. Phases are equally free, by propagation from one root per tree. Merge the two sites into one party indexed by the edges. This gives a bipartite form with the same classical and phase maxima, and the maximizing products span by projection onto the edge coordinates. The bipartite lemma finishes this case.

If there is a cycle, its component consumes at least three units of (1), as each component on $`v`$ vertices costs $`v-1`$. A single component containing all used inputs would cost at least five. Thus the only remaining case is a four-cycle plus a disjoint edge, $`b=c=3`$, $`e=5`$. Equality in (1) implies all four slices are saturated.

In any such slice, every active edge product is fixed on maximizers. This is immediate on a tree since all edge signs can be aligned. On a full four-cycle the four edge signs can be chosen subject only to product one. If the coefficient signs are compatible, all terms align. Otherwise a maximizing assignment loses exactly one minimum-weight edge, since weights are nonzero absolute values. A tie between two different lost edges is impossible. Compare two such optima in the kernel identity of the lemma. They differ on just two cycle edges, and some vertex is incident to exactly one of them. At that vertex the kernel identity would have one nonzero summand. The disjoint edge is independently aligned throughout.

If slice $`s`$ uses $`e_s`$ edges, its annihilator thus contains an $`(e_s-1)`$-dimensional space supported on these edges, by taking all coefficients orthogonal to the fixed product pattern. Every edge occurs at least twice since $`\sum_s M_s=0`$. Directness inside the five-dimensional edge space would require

```math
5\ \ge\ \sum_s(e_s-1)\ \ge\ 2\cdot5-4=6.
```

This contradiction finishes the ternary case and hence the theorem. It already excludes a classical facet at equal bias, without making assumptions on the dimension of a quantum exposed face.

## Independent checks

The finite script uses the incidence budget to limit the sizes, enumerates the remaining labeled cyclic supports, and checks the kernel obstruction by testing all sign assignments for small integral four-cycle weights. The dimension argument holds for arbitrary real weights.

## Context and sources

The bipartite conclusion is known from arXiv:1908.06669, and the all-binary framework goes back to quant-ph/0102024. I give a self-contained phase argument extending these regimes to the mixed ternary family. The facet-optimization work arXiv:2511.07523 provides further context.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6977) · [arXiv 1908.06669](https://arxiv.org/abs/1908.06669) · [arXiv quant-ph/0102024](https://arxiv.org/abs/quant-ph/0102024) · [arXiv 2511.07523](https://arxiv.org/abs/2511.07523)
