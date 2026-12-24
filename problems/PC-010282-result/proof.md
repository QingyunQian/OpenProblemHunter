# Syndrome extraction on cycles has a gap approaching two, with a logarithmic universal ceiling

Exact feasibility and optimal total budgets for a family of stabilizers on every connected graph with data at every vertex. General upper bound for arbitrary placements.

For two independent global parity checks on the $`n`$-cycle, the cut minimum is $`n`$ and the operational minimum is $`2(n-1)`$. More generally the worst allocation property for the all-terminal parity family is characterized exactly. Every stabilizer instance has operational cost at most $`O(\log |V|)`$ times its cut minimum.

## An exactly classifiable family

Take a connected simple graph with $`n\ge3`$ vertices. Put $`h`$ data qubits at every vertex and use the $`h`$ independent checks $`\prod_v X_{v,j}`$, $`1\le j\le h`$. This is an $`[[hn,h(n-1)]]`$ code. Every nontrivial cut needs $`h`$ ebits. In local vectorized Pauli coordinates the resource is exactly $`h`$ GHZ states. Indeed the projector is the uniform sum of tensor products with the same binary label $`a\in\{0,1\}^h`$ at every vertex, and the local vectors for the different $`X^a`$ are orthogonal of equal norm.

By the integer Bell-supply theorem of 2611.37558, exact preparation is equivalent to

```math
\sum_{e\ {\rm crossing}\ \mathcal P} b_e\ge h(|\mathcal P|-1)
```

for **every partition** of the vertices. Here each crossing edge counts once. Equivalently the supply multigraph packs $`h`$ spanning trees, which directly suffice by local fusion. The singleton partition and the repeated-tree construction give exact minimum $`h(n-1)`$.

All cut-feasible allocations work if $`h=1`$ by connectivity, or on a tree by edge cuts. Conversely suppose $`h\ge2`$ and retain any simple cycle of length $`l`$, attaching all remaining vertices by a forest rooted on it. Assign zero elsewhere, $`h`$ to each forest edge, $`\lceil h/2\rceil`$ to each cycle edge except one with $`\lfloor h/2\rfloor`$. Every cut either crosses a forest edge or at least two cycle edges. But contracting the forest gives a partition with only

```math
\lfloor h/2\rfloor+(l-1)\lceil h/2\rceil<h(l-1)
```

crossing capacity, including when $`l=3`$ and $`h`$ is odd. This proves the classification for this family.

The singleton cuts give cut minimum at least $`nh/2`$. For even $`h`$ any Hamiltonian cycle attains this by uniform allocation, so $`2-2/n`$ is the sharp worst ratio in the family. On a cycle with odd $`h`$, any two edges bound a cut. At most one can be below $`\lceil h/2\rceil`$ and lowering it by a further unit forces all others up by one. Thus the preceding allocation is again cut-optimal. In particular $`h=2`$ already gives difference $`n-2`$.

## An upper bound for completely general checks

Start with any cut-feasible supply $`b`$ on a graph of $`n`$ processors, using its unweighted shortest-path metric. Use the FRT hierarchical tree embedding of this metric. We recall the properties used. Leaves correspond to processors, distances dominate the input distances, expected tree distance of endpoints of any graph edge is $`O(\log n)`$, and edge lengths on root-to-leaf paths decrease geometrically (retain levels, including unary levels). Map an internal node to any descendant processor. For a parent-child tree edge of length $`l`$, both representatives are descendant leaves of that parent and their graph distance is at most $`4l`$ by geometric summation.

Use internal nodes as virtual processors without data. For each tree edge use exactly the log Schmidt rank $`\chi`$ of its descendant cut in Bell pairs. This suffices by the tree result, or recursively expanding a parent's Schmidt support into the tensor product of child supports and teleporting the child indices. Realize each virtual pair by entanglement swapping on a shortest physical path, allocating new physical pairs additively. Co-located nodes cost zero. The total is bounded by

```math
4\sum_{a\in T} l_a\chi_a\ \le\ 4\sum_{uv\in E} b_{uv}\,d_T(u,v),
```

since the cuts charging $`uv`$ are precisely edges on its tree path. Taking expectations and then a realization no worse than the mean proves the universal bound. This is a budget comparison allowing reallocation, not a routing assertion for the original $`b`$. It works even starting at a fractional cut optimum since the actual tree ranks are integral.

## Context and sources

Chu (2609.39705) gives the resource equivalence and tree criterion. The GHZ distillation theorem in 2611.37558 already gives optimal Bell-network yields. I apply it to explicit syndrome resources and derive the budget comparison, then use the Fakcharoenphol-Rao-Talwar tree embedding for general stabilizers.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10282) · [arXiv 2609.39705](https://arxiv.org/abs/2609.39705) · [arXiv 2611.37558](https://arxiv.org/abs/2611.37558) · [Source 3](https://www.microsoft.com/en-us/research/wp-content/uploads/2004/01/06-journal.pdf)
