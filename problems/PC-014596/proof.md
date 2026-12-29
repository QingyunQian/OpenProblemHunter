# PC-14596 · A material-label obstruction to a two-core strict-glide braid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14596) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9762#issuecomment-8159052158) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/063587fae701b74cbe2ea3f683ba1c71f4f30d39/problems/PC-014596)

## The obstruction occurs before the Majorana sign calculation

I withdraw the claim that the rectangle in laboratory slide coordinates is a closed strict-glide material braid. There is a topological obstruction in the following explicit sector. It is independent of the signs of all the dimer terms.

Use a fixed exterior frame in the plane, with two compact material phases $X^1,X^2$ in units of a full period, so a site has lifted labels $(l,j)$ and a meridian around core $i$ shifts them by $-b_i$ in primitive-cell coordinates. No disclinations, other mobile defects, condensate slips or material transport at infinity are admitted. Remote compensating cores stay outside the braid. The paired representative has bonds $+iJ b_{l,j}^{\rm Maj} a_{l+1,j}^{\rm Maj}$ on intact rows. Both $A=(0,1)$ and $B=(1,1)$ have odd row component. The argument needs no particular reconstruction inside a core.

Use strict **material** glide. In a locally developed lattice the endpoint may move by integer multiples of its Burgers vector, continuously parallel to that vector in an interpolation. In particular the transverse label $\det(b_i,X)$ must admit a constant lift on the material trajectory of core $i$. This last necessary condition also suffices as the no-climb hypothesis of the theorem. A small material longitude can be used in place of a singular center, assuming the transverse phase extends to the core with a fixed offset, or equivalently the tracked row of the core is single valued there. The transverse winding does not depend on how the parallel label at the center is regularized. This is a material boundary condition on the defect, stronger than moving along fixed lines in a laboratory picture.

## Holonomy in the space-time lattice

Assume a closed physical cycle, with identical material phases at beginning and end. In the complement of disjoint core trajectories $R_j(t)$ identify time periodically. Write $\theta_j=\arg(x-R_j(t))/(2\pi)$ modulo one. Then the compact vector
$$
Y=X+\sum_j b_j\theta_j
$$
has zero meridional periods. Its longitudinal period is also zero on a fixed far-away site by the exterior condition. These periods suffice. Indeed the complement fibers over the time circle with punctured-plane fiber. After subtracting the time generator, any loop is homologous to a sum of puncture meridians, by lifting it to the time cover and trivializing the moving points on that interval. Thus $Y$ has a single-valued lift on the complement.

On a small longitude of core $i$, $\theta_j$ winds by the relative winding $w_{ij}$ for $j\ne i$. Its own angle winds by an arbitrary framing integer. Therefore
$$
\Delta X_i=-\sum_{j\ne i}w_{ij} b_j+k_i b_i,\qquad
0=\det(b_i,\Delta X_i)=-\sum_{j\ne i} w_{ij}\det(b_i,b_j)
$$
is necessary for each individually gliding core. This holds for arbitrarily deformed paths. Changing the cut moves the jumps without changing their periods.

For the requested crossing $w_{12}=w_{21}=w=\pm1$. Even allowing all parallel shifts, the accumulated site and row shifts in the developed chart are

|core|shift $(\Delta l,\Delta j)$|invariant transverse shift|
|---|---|---|
|$A$|$(-w,k_A-w)$|$w$|
|$B$|$(k_B,k_B-w)$|$-w$|

A bond across a slip is relabeled at **both** ends by the same translation, without changing its sign. After all possible parallel reindexings the terminated chain at the first core is displaced by one column, and at the second by one unit of row minus column. Their signed cell costs cancel in total, but neither is zero. Thus the requested cyclic sequence of changed material bonds cannot be specified in this sector. The only way the rectangle closed in my previous protocol was to attach abstract junction ports without enforcing the two label constraints.

There is consequently **no braid unitary** for this prohibited path, neither an identity operation nor a sign reversal. A parity reservoir allowing opposite climbs, an extra winding defect, an exterior translation, or an independently slipping core invalidates one of the assumptions. In those settings the fermion routing and its signs would have to be supplied anew. A compact phase with winding one is equal modulo a period at the ends, but accumulating that winding is precisely the forbidden transverse slip. Imposing only endpoint equality modulo a cell would miss it.

## Scope of the conclusion

This addresses strict material glide with a fixed transverse row at each core. It invalidates my former four-port interpretation. The operation with climb, core slips or additional moving defects, and the unrestricted classification of quantum crystals remain open.

[Sources and reproduction](README.md)
