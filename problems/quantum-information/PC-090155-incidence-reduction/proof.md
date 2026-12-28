# Statements and proof dependencies

Let $n,k,d$ denote block length, number of encoded qubits and distance. Throughout $k>0$. The hypothesis is the existence of a commuting generating list of support size at most four per row. For a given list sort the local multiplicities of $X,Y,Z$ at each site as $a\ge b\ge c$. Multiplicities include all listed rows. The following results give separate routes to the distance question.

## I. A bounded-incidence reduction for the full problem

[The basis construction](incidence.md) factors out one-body stabilizers, takes a path basis on the two-body components and counts the remaining checks modulo the two-body subspace. It proves the bound of 18 and the intermediate CSS estimate of 12. [The CSS equality cases](css11.md) lower the second estimate to 11. These are upper bounds on the incidence required for some weight-four basis, with no assertion of optimality.

For $d\ge3$ this proves that a general square-root bound at incidence 18 suffices for the original problem. The reverse implication is immediate and $d\le2$ needs no such reduction. The reduced basis may still have many sites outside the hypotheses of part II.

[Simultaneous CSS shortening](incidence.md#simultaneous-css-shortening) uses the per-type bound of nine. It independently gives the stated rate-distance inequality by removing all sites of degree at most three in one round. The inequality holds for every CSS input in the distance range, including when its given generating list is mixed. This extends the setting of [Hsieh, Li and Lin, Appendix A.2](https://arxiv.org/pdf/2510.09601v2).

## II. Square-root distance on specified presentations

The [main path argument](all311.md) proves
$$
 d=O(\sqrt n+E)
$$
when $E$ counts **all incidences** at sites outside
$$
 a+b+c\le4,\qquad\text{or}\qquad b+c\le1,\qquad\text{or}\qquad(a,b,c)=(3,1,1).
$$
A site need satisfy only one condition. There is no bound on the number of $(3,1,1)$ sites or on their overlaps. The proof shortens exceptional columns in the symplectic double by bounded binary operations. To see why the remaining marked blocks have bounded rank away from excluded rows, follow a putative long path. The row-weight budget restricts the changes of its repeated labels. The remaining exchanges introduce new labels and build a forest. Commutation forces too many incidences at its leaves.

The external estimate used after these steps is [Zhang and Cui, Theorem 1, equation (1)](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md). For a CSS list of bounded row weight, mark columns leaving X column weights at most two on the rest. Group marked columns so that each Z row meets at most one group. If the corresponding Z restrictions have ranks $r_i$, their theorem gives $d_{\rm CSS}^2=O(N+\sum_i r_i^2)$ for length $N$. See [the earlier incidence-four proof](https://github.com/QingyunQian/OpenProblemHunter/blob/5de2c0c8e883f296477c5bd0f10bda098b618f41/problems/quantum-information/PC-090155-incidence-four/proof.md) for the original path argument. The [new example](example311.md) distinguishes the present criterion on a specified independent presentation.

## III. Further sufficient conditions

The following extensions are independent of part I. No claim here covers all incidence-five presentations.

* [Two elementary reductions](extensions.md) remove matched rows with single-row syndromes or encode some $(3,2,0)$ sites as repetition pairs when the minority rows have room. The matching criterion can also cover some $(2,2,1)$ sites.
* [The chain argument](seams.md) and [its extension to repeated visits](revisits.md) additionally allow $(3,2,0)$ sites. Join the two minority rows at every such included site. Require maximum degree two in this graph and no occurrence of its nonisolated vertices at an included three-label site. At an included $(2,2,0)$ site, rows belonging to the same component must have the same label. At an included $(3,2,0)$ site, none of the three majority rows may belong to the component of its endpoints. The latter two conditions replace the stronger separation assumptions used in the first proof. The argument permits paths of unbounded length in the original graph. For pure CSS lists the local label and component conditions are automatic and only the degree test remains.
* [A one-sided CSS consequence](css-inclusion.md) permits arbitrary Z incidence when X incidence is at most two. A higher X incidence requires Z incidence at most one, or the pair $(3,2)$, and each Z row may contain at most two of those pairs. The conclusion is $d=O(\sqrt n)$. The two check types can be interchanged globally.

A [shorter independent CSS proof](css-path.md) is available when every X column above weight two has weight three, any two such columns overlap in at most one row, each has Z incidence at most two and each Z row meets at most two of them. It uses direct normalization of the low X columns and a three-walk argument. The more general one-sided theorem above does not require the overlap assumption.

Thus general branching at $(3,2,0)$ sites and unrestricted $(2,2,1)$ sites still need treatment. A general distance theorem would also have to handle higher incidence up through the bounds of part I.
