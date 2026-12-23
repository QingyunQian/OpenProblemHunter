# The arctic circle and bulk Gibbs laws for fully symmetric lozenge tilings

Qingyun Qian · [PC-13173](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13173)

## Result

Let $N=2n$. Choose uniformly among the lozenge tilings of the side-$`N`$ regular hexagon invariant under its entire dihedral group. Scale lengths by $N^{-1}$ and denote by $D$ the open inscribed disk.

1. The scaled height converges uniformly in probability to the **ordinary** hexagon profile. Fixed positive deviations have probability at most $`\exp(-cN^2)`$ for sufficiently large $N$.
2. With probability tending to one the tiling is exactly frozen on each specified compact subset of an open corner facet outside $\overline D$. This holds simultaneously for all the tiles there.
3. At any sequence of lattice locations tending in scaled coordinates to a point in $D$ off the symmetry axes, the local law is the ordinary extremal Gibbs law at the slope of that profile. In particular all three orientations have positive limiting frequency at the point. For finitely many such limiting points in distinct dihedral orbits the joint local limit is the product.

Thus the answer is **yes** in the bulk sense asked. We do not address microscopic statistics on the symmetry axes or fluctuations at a generic curved edge.

The candidate circle is old. Di Francesco and Reshetikhin discuss the free-boundary symmetry principle in [Section 5.2.4](https://arxiv.org/abs/0908.1630). See also [Pak, Section 3 and footnote 8](https://arxiv.org/abs/1803.06636), [Ayyer and Chhita](https://arxiv.org/abs/2012.12623), and [Akyazi's workshop abstract, p. 2](https://sfbrandom.univie.ac.at/fileadmin/user_upload/p_randomdiscrete/Abstracts_fin3.2.2026.pdf) announcing work on a limit shape and the free edge. We give an independent proof with simultaneous freezing and local Gibbs limits. The main step for freezing is to use a single free-edge statistic to order the *whole* boundary of a sector against a translated random hexagon.

## 1. Coordinates and the sector

Take unit basis vectors meeting at $120^\circ$, so the squared norm of $`(x,y)`$ is $x^2-xy+y^2$. The vertices of the hexagon in order are

$$
(0,0),\ (N,0),\ (2N,N),\ (2N,2N),\ (N,2N),\ (0,N).
$$

Use the height convention of [Aggarwal, Section 1.2](https://arxiv.org/abs/1907.09991). The height $h$ is zero at the origin and increments in the directions $`(1,0),(0,1),(1,1)`$ are in $\{0,1\}$. An edge in either of the first two directions is internal to a lozenge exactly at increment 1. A diagonal edge is internal exactly at increment 0. These rules are also a direct bijection: on every elementary triangle exactly one of its edges is marked internal, and both incident triangles agree on a shared edge. The prescribed outer boundary excludes crossing there. In particular $`h(x,0)=h(0,x)=0`$ for $0\le x\le N$.

Use the sector of vertices

$$
W_N=\{(x,y)\in\mathbb Z^2:0\le y\le x,\quad 2x-y\le N\}.
$$

The two generating reflection rules on the symmetric height are

$$
h(y,x)=h(x,y),\qquad h(N-x+y,y)=y-h(x,y).
\tag{1}
$$

They follow from the edge rule: the first interchanges the two axial directions, the second reverses the first and interchanges the other two. The additive constants follow on $y=0$. Thus on the staircase $`x=r_y=\lfloor(N+y)/2\rfloor`$ the height is $\lfloor y/2\rfloor$. For even $y$ this is a fixed point of the second reflection. For odd $y$ its image is the next vertex on the row, so the difference $y-2h$ is 0 or 1.

Given the diagonal data $`h(j,j)`$, the remaining sector is uniform over admissible height fillings with these three boundary values (bottom, diagonal, staircase). Indeed each such replacement extends by reflection. The diagonal is a line of lattice edges. The only edges cut in their interiors by the other mirror go from the end of an odd row to its reflected neighbor, with increment 1 already fixed. The other edges meet the mirror at vertices or stay on their side. Copies therefore fit, and distinct fillings give distinct symmetric tilings. Equivalently one may keep the fixed axis data of a reference tiling and reflect the changes into the twelve sectors. The one-edge tip at the center has both endpoint values prescribed.

Write $H$ for the unit-side ordinary limiting height in this convention. We use the following ordinary-hexagon facts.

* [Cohn, Larsen and Propp, Theorems 1.1–1.2](https://nyjm.albany.edu/j/1998/4-10.pdf) give the profile, with uniform height deviations of fixed positive scaled size exponentially unlikely in $N^2$. Their height differs by a fixed affine convention. In the regular case the arctic ellipse is the inscribed circle. In our coordinates the liquid set is

$$
D=\{(x,y):(x-1)^2-(x-1)(y-1)+(y-1)^2<3/4\}.
$$

On the facet at $`(0,0)`$, $H=0$. In $D$ the slope is interior, $`H_x,H_y>0`$, $`H_x+H_y<1`$. The limit satisfies (1) at scale one by invariance of the ordinary law and uniqueness of the limit.
* On compact subsets of the zero facet the ordinary height is **identically zero** with probability tending to one. This is the frozen part of [Aggarwal and Huang, Theorem 3.10(2)](https://arxiv.org/abs/2108.12874), after changing the affine height convention if necessary. Their Assumption 2.8 holds for the regular hexagon: no cusps or tacnodes, only side tangencies, and continuous limiting slope across the non-tangent arcs. The frozen value is pinned by the exterior boundary.

The second fact is stronger than scaled height convergence. A microscopic string of defects would be invisible at height scale $N$.

## 2. A twelve-sector counting bound

Let $`A_n`$ be the fully symmetric count and $`M_N`$ the unrestricted count. By the [Andrews product as recalled by Ayyer and Chhita, Eq. (2.1) and Theorem 2.1](https://arxiv.org/abs/2012.12623) and MacMahon's boxed product (also in [Cohn, Larsen and Propp](https://nyjm.albany.edu/j/1998/4-10.pdf)),

$$
A_n=\prod_{i=0}^{n-1}\frac{(3i+1)!}{(n+i)!},
\qquad M_N=\prod_{i=0}^{N-1}\frac{i!(2N+i)!}{(N+i)!^2}.
$$

In particular $`\log M_{2n}=12\log A_n+o(n^2)`$. For example Stirling summation gives $`n^{-2}\log A_n\to\tfrac32\log3-2\log2`$ and $`N^{-2}\log M_N\to\tfrac92\log3-6\log2`$.

Fix $`\varepsilon>0`$ and call a tiling bad if at some vertex its height differs from $`NH(\cdot/N)`$ by more than $\varepsilon N$. In a bad symmetric tiling a witness exists in our chosen sector, since reflections preserve the absolute error. Sort all bad symmetric tilings by their height values on a fixed-width lattice strip around all the sector cuts, including every vertex within two lattice steps of a cut. There are at most $`\exp(O(N\log N))`$ records as the strip has $`O(N)`$ vertices of height $`O(N)`$.

If a record has $b$ bad symmetric completions, make an ordinary tiling by independently choosing one of the $b$ completions for each of the twelve sectors, retaining only that sector. Common strip data ensure all nearest-neighbor constraints and the common normalization. The map is injective on the ordered twelve choices, since any one sector determines its symmetric parent. The output is bad: the chosen sector at the origin still has a witness, including if that witness lies on the common strip. Thus $b^{12}$ is bounded by the number of bad ordinary tilings. Summing the bound over records yields

$$
\mathbb P_{\rm sym}(\mathrm{bad})
\le \exp(O(N\log N))\,\frac{M_N^{1/12}}{A_n}
  \mathbb P_{\rm ord}(\mathrm{bad})^{1/12}
\le \exp(-c_\varepsilon N^2).
\tag{2}
$$

This transfers the uniform law while avoiding a division by the exponentially small probability of global symmetry.

## 3. Pinning the free side exactly

Let $J$ be the first $j\ge1$ such that $`h(j,j)>0`$. Put $c=1-\sqrt3/2$. We claim

$$
J/N\longrightarrow c\quad\text{in probability}.
\tag{3}
$$

Here the needed input is [Ayyer, Chhita and Johansson (ACJ), Eq. (2.18), Eq. (3.7), Figure 8 and Theorem 3.10](https://arxiv.org/abs/2109.02422). We spell out the indexing because the matching graph and the hexagon have different size parameters.

Use ACJ's graph $`G^m_{n-1}`$ for order $n$, by their Proposition 3.1. Its first missing red edge is the first $i$ for which $`((i-1,i),(i-1,i+1))`$ is absent from the matching. This edge is the pendant edge for the diagonal segment $`(i,i)`$ to $`(i+1,i+1)`$, $1\le i\le N-2$. Presence means that this segment is covered across the axis, hence has height increment zero.

To check the identification directly, write $`R_{x,y}`$ for the triangle on $`(x,y),(x+1,y),(x+1,y+1)`$ and $`U_{x,y}`$ for its partner across the diagonal of the unit cell. The bottom row is forced: $`h(x,1)=0`$ throughout the sector row by monotonicity and its rightmost value. Omit this row. For $y\ge1$ label the dual vertices of the triangles inside the staircase sector by

$$
R_{x,y}\mapsto (y-1,2x-y+1),\qquad
U_{x,y}\mapsto (y-1,2x-y).
$$

Include the across-axis $`U_{i,i}`$ as pendant vertices. The neighbors of $`R_{x,y}`$ are the available $`U_{x,y},U_{x+1,y},U_{x,y-1}`$, giving the vertical and alternating horizontal edges of the triangular graph. The diagonal completion vertices are added as in [Ayyer–Chhita, Figures 1–5 and Proposition 2.2](https://arxiv.org/abs/2012.12623). This is precisely the pendant convention above. The initial diagonal step is zero and the final step is one by (1). Among the $N-2$ tested steps there are $n-1$ ones. Hence for $n\ge2$,

$$
J=1+X^m_{n-1}.
$$

ACJ gives tight fluctuations on the $`(n-1)^{1/3}`$ scale about $`(2-\sqrt3)(n-1)`$. Dividing by $N=2n$ proves (3). In particular for every fixed $`\eta>0`$ the entire initial diagonal through $`(c-\eta)N`$ has exactly zero height with probability tending to one.

## 4. A translated ordinary tiling dominates the sector

Let $K$ be compact in the open zero facet, restricted to the closed sector. Choose $`d>0`$ so small that translating $K$ by $`(d,d)`$ leaves it, with a neighborhood, inside this facet. Also require $`d<c/2`$. With $k=\lfloor dN\rfloor$, restrict the following height of an independent ordinary hexagon to the sector:

$$
g(x,y)=h_{\rm ord}(x+k,y+k).
$$

The translated sector fits in the hexagon. Keep the original additive normalization of the ordinary height. We will compare **boundary values first**, then resample the interiors. With probability tending to one $g\ge h$ on all three sector sides:

* On the bottom this follows from nonnegativity.
* On the staircase let $`Y=(y+k)/N`$. For $k\ge1$, $`(r_y+k)/N\ge(1+Y)/2`$. By (1) for the continuum profile and horizontal monotonicity,

$$
H((r_y+k)/N,Y)\ge H((1+Y)/2,Y)=Y/2.
$$

This gives a margin of at least $k/2$ in unscaled height over $\lfloor y/2\rfloor$ before the $`o_{\mathbb P}(N)`$ ordinary height error.
* On the diagonal put $`F(t)=H(t,t)`$. For $0\le t\le c-d/2$ the symmetric height is exactly zero with high probability by (3). On the remaining interval $`[c-d/2,1]`$,

$$
\min_t \big(F(t+d)-F(t)\big)>0.
$$

Indeed $F$ is continuous and nondecreasing and every such interval of length $d$ meets the interior of the liquid diagonal in positive length, where $`H_x+H_y>0`$. The rounding of $k$ changes the scaled height by $`O(1/N)`$. The uniform height laws, including (2), now give the order simultaneously over this part of the diagonal.

Conditional on these two boundaries, both interior laws are uniform admissible height fillings. For $h$ this is Section 1. For $g$ the ordinary exterior imposes no further constraints, since the boundary separates the interior in the nearest-neighbor height graph. In particular the vertical, horizontal and diagonal edges of the staircase enclose all the unfixed sites. Any isolated tip edge is fixed at both ends and can be omitted from the comparison.

On the event of ordered boundaries use [Aggarwal, Lemma 2.3](https://arxiv.org/abs/1907.09991) to couple the conditional interiors in the same order. On the complement use any coupling of the conditionals. This preserves both marginals, since the good event is determined by the boundaries alone. In particular the resampled $g$ retains its ordinary marginal. By exact ordinary freezing it is identically zero on the vertices over $K$ and in a small neighborhood with probability tending to one. Hence $0\le h\le g=0$ there with probability tending to one. All elementary triangles there have their diagonal edge paired. A finite union over the reflected sectors gives statement 2.

The use of (3) is essential to this comparison: a sublinear error on the initial diagonal would not justify an order against an exactly flat height. The shift incurs no additive slack in the frozen conclusion.

## 5. Local statistics inside the circle

Fix one or finitely many limiting points as in statement 3. By dihedral symmetry put each in the open reference sector, transforming its test pattern accordingly. Choose small regular hexagons around these points with disjoint closures in this sector and strictly inside $D$. Approximate each by a lattice hexagon with integer side length of order $N$, with a bounded rounding error. Their dihedral copies are disjoint. Condition on all heights outside their open interiors and the open interiors of all copies, including the heights on their boundaries. In the representative hexagons the conditional laws are independent uniform height fillings. Changes can be copied by reflection, and each tuple of admissible fillings has exactly one extension with this exterior.

We detail why the ordinary **tileable-domain** bulk theorem applies despite possible crossing lozenges along the artificial cuts. On the straight sides the boundary height differences specify exactly which boundary edges are crossed. Add to each little hexagon the single outer unit triangle at each such edge. Each added triangle has only its base adjacent by an edge to the original domain, and no two added triangles share an edge. On a straight side consecutive teeth meet only at the old vertex. At a $120^\circ$ corner the exterior angle available is $240^\circ$, so the two possible additions there also stay separate. The resulting simply connected polygon is tileable and all added triangles force their crossing partners. Its tilings therefore correspond bijectively to the original conditional fillings. Its boundary stays within one lattice step of the cut, the extended heights change there by at most one step, and the scaled domains converge also in the intrinsic metric: added triangles can be exited in one step and the inner convex hexagon remains intact.

By (2) the normalized boundary heights converge in probability to $H$ on the limiting cuts. The variational maximizer in each cut is the restriction of $H$. Indeed any improvement with the same trace could be pasted into the full hexagon, and the maximizer is unique by the variational principle recalled in [Aggarwal, Section 1.4 and Proposition 2.1](https://arxiv.org/abs/1907.09991). Admissibility is preserved by the matching boundary values and the almost-everywhere slope constraint.

Apply [Aggarwal, Theorem 1.5](https://arxiv.org/abs/1907.09991) to each deterministic convergent sequence of these domains and boundary data. The theorem gives, at the specified moving location, the translation-invariant extremal Gibbs law of slope $\nabla H$ there. To pass to the random exteriors, any subsequence has a further subsequence along which all the scaled boundary errors tend to zero almost surely. Conditional probabilities of fixed local patterns then converge to deterministic limits. Conditional independence and bounded convergence give the product limit on that subsequence, hence along the full sequence.

In these coordinates the three orientation probabilities are $`H_x,H_y,1-H_x-H_y`$ up to labeling. They are strictly positive at every such liquid point. Together with exact freezing outside, this locates the entire bulk interface at the circle of radius $\sqrt3/2$ about $`(1,1)`$ in the triangular-lattice metric. Points exchanged by a symmetry are deliberately excluded from the independence statement, since their microscopic patterns can be locked together.
