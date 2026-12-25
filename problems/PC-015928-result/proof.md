# A dimension-independent Brownian spectral light cone by short-time swap propagation

Spectral-norm commutator bounds in every fixed lattice dimension for bounded-range independent centered gates and their local Brownian limit. The speed is linear in the local variance budget per unit time times $`1+\log D`$.

A single high-probability event controls all end probes and all input states, including a supremum over times up to the stated horizon. The proof first bounds a one-block influence matrix by following the support of a swap, then composes the matrices in time. Its constants do not depend on the number of sites.

## The bound

Work first on a finite graph of maximum degree $`\Delta`$ with site dimensions at most $`D\ge2`$. Gates $`e^{-ih_j}`$ have prescribed supports $`e_j`$ of size at most $`b`$ and diameter at most $`R`$ (take $`b,R\ge2`$ as upper bounds). In chronological order assume


```math
\mathbb E_{j-1}h_j=0,\qquad \mathbb E_{j-1}\|h_j\|_\infty^2\le v_j .
```


The budgets are deterministic. Independent local draws, serialized within each disjoint layer, suffice. Let $`U(t)`$ be the chronological product. For a horizon of $`T`$ layers, disjoint within each layer and $`v_j\le\eta^2`$, and any fixed $`\mu>0`$, there are constants depending only on $`\mu,\Delta,R,b`$ such that for each site $`x`$,


```math
\mathbb E\sup_{t\le T}\ \sup_{O_x,A_y}
\|[U(t)^\dagger O_x U(t),A_y]\|_\infty
\le C\exp(C(1+\log D)\eta^2 T-\mu\,{\rm dist}(x,y)).
```


The probes range over operator-norm unit balls. In fact the bound allows the supremum over all $`y`$ at distance at least the stated distance. Thus except with probability $`\delta`$ the right side divided by $`\delta`$ bounds the commutator for all these choices. One can cap at two. A bounded number of overlapping sublayers only changes constants. In Brownian time replace $`\eta^2 T`$ by integrated local variance intensity, as detailed below. All arguments are uniform in volume.

## Short blocks

Write $`p`$ for an even integer between $`\max(2,\log D)`$ and $`\max(2,\log D)+2`$, and $`\|\cdot\|_p`$ for the Schatten norm with normalized trace. A block is short if


```math
p\max_i\sum_{j:e_j\ni i}v_j\le u
```


for a sufficiently small constant $`u>0`$. Use one spectator of the dimension at $`i`$ and evolve the swap $`S_i`$ **forward** to $`U S_i U^\dagger`$ inside the block. Group the result as $`\sum_{S\ni i}Y_S`$ with support in $`S`$ plus the spectator. Initially only $`Y_{\{i\}}=S_i`$ is present. At a gate of support $`e`$ write $`\mathcal G`$ for its forward conjugation. For $`e\subseteq S`$ the update is


```math
Y'_S=Y_S+(\mathcal G-1) B_S,\qquad
B_S=Y_S+\sum_{T\subsetneq S,\ T\cup e=S,\ T\cap e\ne\varnothing}Y_T .
```


Other $`Y_S`$ stay unchanged. This follows by retaining the old contribution and assigning its difference to the enlarged set. There are at most $`2^b`$ terms in $`B_S`$. Only connected $`S`$ occur in the graph joining sites at distance at most $`R`$. Crucially a site stays in the label even if the operator there has reverted to identity.

Here is the moment estimate with details to fix dimension factors. For Hermitian $`A,Z`$ the squared tracial norm $`f(A)=\|A\|_p^2`$ obeys


```math
f(A+Z)\le f(A)+df_A(Z)+(p-1)\|Z\|_p^2,\qquad |df_A(Z)|\le2\|A\|_p\|Z\|_p.
```


Indeed on the line with direction $`Z`$ the second derivative of the trace of the $`p`$-th power is a sum of $`p(p-1)`$ terms bounded by $`\|A\|_p^{p-2}\|Z\|_p^2`$ at $`A`$ by trace Hölder. Differentiating the outer power $`2/p`$ discards a nonpositive term for an upper bound. A passage through zero follows by continuity of the first derivative. All components above remain Hermitian.

In the increment $`(\mathcal G-1)B`$ the term $`-i[h_j,B]`$ has zero conditional mean. Integration along the unitary conjugation gives a remainder of norm at most $`2\|h_j\|_\infty^2\|B\|_p`$ and total increment at most $`2\|h_j\|_\infty\|B\|_p`$. Thus for $`x_S=\mathbb E_{\rm start}\|Y_S\|_p^2`$ the scalar update is bounded above by


```math
x'_S\le (1+C_b p v_j)x_S+C_b p v_j
\sum_{T\ {\rm proper\ predecessor}}x_T
```


when $`e_j\subseteq S`$, with the other rows unchanged. This uses the elementary square bound for the sum in $`B_S`$. For instance $`C_b=12\cdot2^b`$ suffices. It also works with all later gates disabled at a stopping time.

## Counting only growth events

For $`s=|S|`$ unroll this positive scalar recursion backward from $`S`$. The diagonal factors together cost at most $`\exp(C_b s u)`$ because all participating gates are contained in $`S`$. Each proper predecessor removes at least one and at most $`b-1`$ sites. For $`s>1`$ at least $`k_0=\lceil(s-1)/(b-1)\rceil`$ growth events are needed. For a specified set of $`k`$ gate indices their order is fixed, with at most $`2^{bk}`$ choices of predecessor. The sum of products of $`p v_j`$ for such subsets is bounded by $`(s u)^k/k!`$ by expanding a power. Consequently


```math
x_S\le e^{C_b s u}\sum_{k=k_0}^{s-1}
(2^b C_b s u)^k/k!\ \le e^{C_b s u}\,2(C'_b u)^{k_0}.
```


Use $`s/k_0\le2(b-1)`$ and $`k!\ge(k/e)^k`$, then choose $`C'_b u\le1/2`$. At $`s=1`$ the diagonal bound suffices. Call these deterministic upper bounds $`M_s`$. The same bounds at first passage above a threshold $`a`$ give probability at most $`\min(1,M_s/a^2)`$ for $`\max_t\|Y_S(t)\|_p\ge a`$. Integrating gives expected maximum at most $`2\sqrt{M_s}`$. Conversion to spectral norm costs only $`D^{(s+1)/p}\le e^{s+1}`$ including the spectator.

The number of connected rooted sets of size $`s`$ is at most $`K^{s-1}`$ for a degree-dependent constant in the enlarged graph. Encode a canonical spanning tree by a depth-first walk of length $`2(s-1)`$. Distances within such a set are at most $`R(s-1)`$. Taking $`u`$ sufficiently small therefore gives a uniform conditional bound $`B`$ on


```math
\mathbb E_{\rm start}\sum_{S\ni i}2s e^{\mu R(s-1)}
\max_{t\ {\rm in\ block}}\|Y_S(t)\|_\infty .
```


This step pays for the number of touched sites, not for the volume of a ball enclosing them.

## Composition and probability

Define $`\delta_i(X)=\|[X\otimes1,S_i]\|_\infty`$. If $`E_i`$ replaces site $`i`$ by the normalized partial trace times identity, then $`\|X-E_iX\|_\infty\le\delta_i(X)`$ by conjugating with the swap and tracing the spectator. By telescoping commuting contractions, the error on erasing $`S`$ is at most $`\sum_{j\in S}\delta_j(X)`$. The erased operator commutes with $`Y_S`$, so pathwise for every prefix $`W`$ of a block,


```math
\delta_i(W^\dagger X W)\le\sum_j K_{ij}\delta_j(X),
\quad K_{ij}=2\sum_{S\ni i,j}\max_t\|Y_S(t)\|_\infty .
```


These nonnegative matrices have conditional expected exponentially weighted row sums at most $`B`$. Add identity to each to allow omitted blocks. For the full product the matrices occur in chronological order from left to right. The expected weighted row sum of their product is at most $`(1+B)^m`$ for $`m`$ blocks, by conditioning on the last block successively and using the triangle inequality for distance. This argument requires no independence of an observable from the sampled gates.

Since $`\delta_j(O_x)\le2\,1_{j=x}`$, the commutator at $`y`$ is bounded by four times the $`(y,x)`$ entry of this product. For simultaneous distant $`y`$ use the sum of these entry bounds with a larger weight exponent, say $`\mu+\log(\Delta+2)`$, to absorb sphere growth. This gives the claimed bound. Group $`\lfloor u/(p\eta^2)\rfloor`$ layers per block when this is at least one, giving $`m\le 1+2Tp\eta^2/u`$. For larger gates the deterministic one-layer range $`R`$ proves the result by increasing $`C`$.

## Brownian interpretation

For independent standard real Brownian drivers on local supports, with bounded Hermitian matrices $`H_{e,a}`$, take the unitary Stratonovich flow generated by $`-i H_{e,a}\circ dB_{e,a}`$. On a time mesh serialize the gates $`h=H_{e,a}\Delta B_{e,a}`$. The local budget per unit time is bounded by $`\max_i\sum_{e\ni i,a}\|H_{e,a}\|_\infty^2`$. One may instead group independent Gaussian increments on each support and use $`\mathbb E\|\sum_a H_{e,a}g_a\|_\infty^2`$ there for standard normals $`g_a`$. The proof only needs the second moment. Partition by integrated intensity so there are at most one plus a constant times $`p`$ times the total budget in blocks.

For clarity, convergence at fixed finite volume follows by expanding one mesh step. The first order is the Brownian Euler increment, the mean second order is $`-\tfrac12\sum H_{e,a}^2\,dt`$ times the current unitary. Centered quadratic terms have conditional second moment $`O(dt^2)`$ and the remaining terms have conditional mean norm $`O(dt^{3/2})`$ and second moment $`O(dt^3)`$ by Gaussian moments and the unitary Taylor remainder. Over a bounded horizon the centered defects vanish in mean square by martingale orthogonality and the drift errors vanish in mean norm. Equivalently comparison with the linear Itô Euler scheme gives a squared-error recursion bounded by $`(1+Cdt)`$ times the previous error plus $`O(dt^2)`$ using conditional Cauchy-Schwarz for the mixed terms. The Euler scheme converges by the Itô isometry and Lipschitz coefficients. Constants in this convergence step may depend on finite volume. Apply the uniform bound first on any finite time grid, refine the mesh containing it, then take a countable dense grid by continuity. The resulting light cone has no mesh or volume factor.

The supplied test checks the swap recursion at every prefix of a signed plaquette circuit by integer arithmetic, independently multiplying the full conjugations. The dimension-free estimate is analytical.

## Context and sources

Chen's arXiv:2103.09186 provides the uniform-smoothness method and the one-dimensional spectral-norm results. The new steps here are the ever-touched support recursion, a counting bound in terms of its growth events, and a swap norm that composes deterministically without a net over input states.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15928) · [arXiv 2103.09186](https://arxiv.org/abs/2103.09186) · [arXiv 2303.07386](https://arxiv.org/abs/2303.07386)
