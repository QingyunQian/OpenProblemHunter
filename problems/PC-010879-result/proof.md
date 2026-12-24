# Discrete finite-quotient analogue of off-line order with free boundaries

Discrete-symmetry analogue only. The continuous U(1) and SU(2) cases in Garban–Spencer Question 1 remain open.

I obtain a low-temperature, weak-disorder quadrant of finite-quotient order for finite groups and certain disconnected compact extensions. The estimate concerns quotient disagreement with free boundaries, including nonabelian labels. It does not prove order for a connected symmetry.

## Hypotheses and estimate

Write $`D`$ for matrix size and $`t(g)=\operatorname{ReTr}(g)/D`$. Suppose the compact unitary group admits a continuous quotient $`\pi:G\to F`$ onto a nontrivial finite group with kernel $`K`$, with

```math
a=\min_K t>0,\qquad g=a-\max_{G\setminus K}t>0.
```

For finite groups use the identity quotient. An infinite example with no invariant vector is $`\operatorname{diag}(\sigma I_m,z)`$ with $`\sigma=\pm1`$, $`z\in U(1)`$ and $`m>1`$, projected onto the sign. More generally the same gap persists with sufficiently many copies of any faithful finite representation and a bounded-dimensional extra representation.

Let $`p(u)`$ be the probability that $`\|\Omega-I\|_{\rm op}>g/4`$. It tends exponentially to zero. Indeed on this bad set $`t\le1-g^2/(32D)`$ by the Frobenius identity, and a neighborhood with half that deficit has positive Haar mass. Put $`\epsilon=g/[4(g+4)]`$, $`b=6(d-1)`$ and

```math
L=b^2(2p(u)^\epsilon+|F|e^{-\beta Dg/4}).
```

There is an explicit dimension constant $`A_d=4d\,15^d`$ such that when $`L<1`$,

```math
C(x,y)\ \ge\ a-(1+a)A_d\sum_{m\ge1}m^d L^m.
```

In particular the lower bound is positive in an open quadrant. The two terms controlling $`L`$ require no matching of temperatures.

## Ordered contours and erasure

Write $`f_i=\pi(U_i)`$. Mark edges with $`f_i^{-1}f_j\ne1`$. Form connected components of marked edges by joining any two in a common elementary square. For a component $`B`$ keep the oriented labels $`f_i^{-1}f_j`$ on $`B`$ and set all other labels to the identity. Products around squares are still one, since a square meets at most one component of marked edges. Consequently the truncated labels are $`v_i^{-1}v_j`$ for a unique $`F`$-valued field with a specified base value one. One can integrate along paths because squares generate path homotopies in a rectangular box, by coordinate interchanges and backtrack cancellation. This uses ordered multiplication throughout.

Fix $`B`$ and these labels, and lift each $`v_i`$ by a fixed section to $`V_i\in G`$. On the event of this labeled component use $`U'_i=U_i V_i^{-1}`$. This is injective and preserves product Haar volume, since the multipliers are fixed on the event. Off $`B`$ the multipliers agree at the two ends, so cyclicity leaves the bond trace exactly unchanged, even for noncentral rotations. On $`B`$, $`f_i v_i^{-1}=f_j v_j^{-1}`$, hence the new relative element is in $`K`$. The old one was outside. For a good edge inserting the disorder changes each normalized trace by at most $`g/4`$, giving net gain at least $`g/2`$. For a bad edge the gain is at least $`-2`$.

For $`m=|B|`$ and at most $`\epsilon m`$ bad edges the total normalized gain is at least $`mg/4`$. Comparing to the entire partition function bounds the conditional Gibbs probability of this labeled component by $`\exp(-\beta Dmg/4)`$. The complementary disorder event has probability at most $`2^m p(u)^{\epsilon m}`$ by independence. After summing labels, the disorder-averaged probability of this component is at most

```math
(2p(u)^\epsilon)^m+(|F|\exp(-\beta Dg/4))^m.
```


## Localization of the contour count for free boxes

If $`f_x\ne f_y`$, take the connected component $`S`$ of $`x`$ in the graph of unmarked edges. In the full box with $`S`$ removed take the connected component $`T`$ containing $`y`$. Both $`T`$ and its complement are connected, as every other component touches $`S`$. The edge cut between them consists entirely of marked edges incident to $`S`$. It is square-connected. Indeed if split into square-components, each individual component has even parity around every square, hence is itself a cut by integration over $`\mathbb Z_2`$. The original cut is minimal by connectivity of both sides. Thus **one marked component meets every path**, which suffices without a claim about its truncated endpoint values.

Here is an explicit anchor estimate for any such separator. Write $`r=|x-y|_2`$, and use the coordinate path between the points, which stays within $`r/2`$ of their midpoint. If $`r<3m`$, some vertex of the component is within sup distance $`3m`$ of $`x`$. Otherwise choose an edge vertex $`z`$ of the component on the path. All its vertices are within sup distance $`m`$ of $`z`$ by square connectivity. If neither endpoint is within sup distance $`6m`$ of $`z`$, we can run from $`x`$ to $`y`$ through the plane of constant $`j`$ coordinate $`z_j+2m`$, first changing only $`j`$ at $`x`$, then matching all other coordinates, then changing $`j`$ at $`y`$. For this to ensure both end segments miss the component, choose $`j`$ so each endpoint has a different coordinate from $`j`$ at distance greater than $`m`$ from $`z`$. Such a choice is automatic for $`d\ge3`$. All vertices stay within distance $`r/2+2m`$ of the midpoint. In dimension two, if the two far coordinates are different, use the corner of the rectangle that keeps the far coordinate of $`x`$ and the other far coordinate of $`y`$, giving a two-segment path missing the component. Thus in all cases there is an anchor within sup distance $`6m`$ of an endpoint.

There are at most $`4d(12m+1)^d`$ anchored edges. Each has at most $`b`$ square neighbors. A rooted spanning tree traversal of length $`2(m-1)`$ bounds the number of connected sets per anchor by $`b^{2(m-1)}`$. The union bound and $`t\ge-1`$ on disagreement now give the estimate.

## Context and sources

[Garban and Spencer](https://arxiv.org/abs/2109.01617) address continuous symmetry on the Nishimori line. I use a Peierls argument. The ingredients here are an ordered quotient contour, a Haar-preserving erase map that does not conjugate the external disorder, and a free-box anchor estimate. The discrete Ising mechanism itself is classical.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10879) · [arXiv 2109.01617](https://arxiv.org/abs/2109.01617)

## What orders in this argument

The low-temperature, weak-disorder Peierls mechanism is classical. In the random-sign Ising case, rare bad bonds can support atypically cheap contours while the remaining edges cost energy. The finite cyclic and Potts gauge analogues have more labels but the same energy versus contour-count competition. See [Random-bond square-lattice Ising ferromagnetism](https://doi.org/10.1088/0305-4470/15/2/005) · [Potts gauge glass](https://arxiv.org/abs/cond-mat/0105587). The second reference gives context on the phase diagram. I do not use its numerical estimates as a theorem. The additions here are an ordered erasure for nonabelian quotients, a bound that tolerates individual noncentral bond rotations and a separator count for free boundaries independent of the endpoint separation. The Haar tilt by the real trace is itself a class function.

The block example $\operatorname{diag}(\sigma I_m,z)$ splits into a sign Hamiltonian and an independent XY gauge glass since its trace is additive and its product Haar law factorizes. Its quotient order is precisely Ising order.

For a coupled example, take $Q\in O(2)$ in the representation
$$R(Q)=\operatorname{diag}((\det Q)I_m,Q),\qquad m\ge3,$$
with quotient determinant. In the kernel the normalized trace is at least $(m-2)/(m+2)>0$. A reflection has two-dimensional trace zero, so the outside trace is $-m/(m+2)$. Thus the gap is $(2m-2)/(m+2)$. The angular contribution on a bond vanishes when the relative element including its disorder is a reflection, whereas on a rotation it is twice a cosine. Consequently the angular interaction depends on the determinant pattern even for identity disorder. This is not a product of independent sign and angle models. The lower bound still comes from the discrete quotient. It proves no ordering within the connected rotation group.
