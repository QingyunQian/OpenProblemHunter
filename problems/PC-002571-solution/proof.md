# Thermal spin-interface comparison at curved and tilted Dobrushin marks

## Result and mesh convention

Write $`P_h`$ for the interface law at $`\beta_c+h`$ and $`t=-m/n`$. For each fixed $`u>1`$ or $`u<0`$,

```math
 \sup_n E_0[(dP_t/dP_0)^u]<\infty .
 \tag{1}
```

Both relative entropies are bounded. The laws on oriented curves modulo increasing reparametrization are tight, and every subsequential limit is equivalent to chordal $`\mathrm{SLE}_3`$ in the indicated domain, with both densities in every finite $`L^p`$, $`p\ge1`$.

Here is the precise discretization. Use lattice units, with $`D`$ enlarged by $`n`$. Take the usual simply connected mesh approximation, a disk of unit square cells with fluctuating spins at their centers. Each side has a primal interaction across it. On perimeter sides the outside spin is prescribed. Equivalent descriptions use the interior of a discrete Dobrushin domain and split the exterior spins into occurrences carrying the same prescribed values. Edges solely between fixed spins can be dropped. The graph $`G`$ made of the cell sides is the free dual graph. Mark two perimeter vertices $`x,y`$ where the outside signs switch. Use the usual local exploration with either fixed resolution of alternating faces. One may move a mark by a bounded number of steps to avoid changing sign between two occurrences of one outside spin.

To spell out the approximation used in (1), take inner lattice approximations of the rectilinear, smooth or piecewise smooth Jordan domain, with boundary steps following the smooth arcs. The following are the precise geometric requirements, allowing variations of the rounding.

* The marked disks converge to the indicated marked Jordan domain, with compact subsets of its interior eventually inside. Their diameters are $`O(n)`$. In a box of radius $`R`$, the number of edges within $`B`$ of the perimeter is at most $`C R B`$ for $`1\le B\le R`$.
* In fixed neighborhoods of the two marks, in coordinates parallel to the axes, the perimeter follows a graph $`v=f(u)`$ of slope bounded by 2, interior above, within bounded lattice error in position and order. More precisely the steps can be parametrized in order within bounded distance of the graph traversed in increasing $`u`$, allowing pauses. Coordinates can be interchanged and reflected, and centered at the discrete mark, so $`|f(0)|=O(1)`$.

These conditions apply to the standard digitizations. Indeed each regular smooth arc splits into finitely many such graph pieces by compactness, interchanging axes when necessary. For the counting bound, the part of each graph in an enlarged box can be covered by $`O(R/B)`$ boxes of radius $`O(B)`$ by dividing its horizontal projection into intervals of length $`B`$. A bounded-error lattice collar has the same estimate. In particular one can take the main connected component of cells inside the domain, rounding the boundary locally to a disk. For the inner construction with closed cells contained in the open domain, every exposed side adjoins an omitted cell meeting the complement and so lies within a bounded distance of the true boundary. Discarding other components creates no additional exposed sides. Filling holes deletes perimeter. The usual one-cell resolution of boundary contacts may be used. Equivalently, take a generic translate and the inside-center rule, removing corner contacts locally. In each smooth mark patch a column is filled above the rounded graph height up to the top of the patch, with the adjacent heights differing by a bounded amount. Compact interior paths ensure that these columns belong to the main component in a slightly smaller patch. One can take the mark nearest the prescribed point on this staircase. This also explains why no lower bound on the angles away from the marks is used. As usual, “approximate” means discretizing the given domain and its arcs. Bare kernel convergence without any control of the lattice boundary is a different hypothesis.

References to F below are to [Feng](https://arxiv.org/pdf/2610.32860). We retain the bulk results and variance reduction from F. We replace the estimates near the wired boundary in Section 6 and the strip argument in Section 7.

## 1. Free-boundary influence estimates

Use FK with cluster weight 2, edge parameter $`p`$ in $`|p-p_c|\le L/n`$, on a free subgraph of the square lattice of diameter $`O(n)`$. All constants may depend on the fixed window and geometry. Take $`n`$ large so $`p`$ stays in a compact subinterval of $`(0,1)`$. All boxes below are in sup norm. Enlarge the ambient scale in F to $`N=C_D n`$ and its window constant correspondingly. We use the following inputs uniformly up to this scale.

1. The range of the mean of an edge caused by arbitrary boundary conditions on a full box of radius $`b`$ about it is at most $`C/b`$ (F, Lemma 2.6(iii)).
2. A full annulus of fixed ratio has probability bounded below of a closed dual circuit, even with exterior and interior specified (F, (Ra), using separated dyadic annuli).
3. Four alternating arms across a bulk annulus from $`s`$ to $`b`$ have probability at most $`C(s/b)^{1+\epsilon}`$ in a full box containing the annulus and a fixed multiplicative buffer, uniformly in outside conditions (F, (Mix) and Theorem 5.1).

For an edge $`e`$ center boxes at one endpoint. Write $`a\ge1`$ for its depth, one plus the distance to the graph boundary, with $`a`$ capped at the working radius $`r`$ when estimating at scale $`r`$. In particular a box of radius a sufficiently small multiple of $`a`$ is full when $`a`$ is large. Lattice roundings and bounded scales below only change constants.

**Oscillation.** Let $`J_e(r)`$ be the interval of possible means when only the artificial cut of the graph by the box of radius $`r`$ can be wired. The original boundary stays free. For some $`0<c<1`$,

```math
 |J_e(r)|\le C a^{-1}(a/r)^c .
 \tag{2}
```

For $`r`$ comparable to $`a`$ use input 1 or the trivial bound. Otherwise couple the two extreme conditions on the cut by exploring the open cluster from the cut in the upper configuration, monotonically as in F, Lemma 2.2. Stop on completion or as soon as the exploration approaches the box of radius $`2a`$. On completion the unexplored laws coincide, since every edge from the explored cluster to its complement is closed in both and all variable boundary identifications were on the cut. On approach, the conditional means still differ by at most $`C/a`$ by the untouched bulk box or the trivial bound. The probability of approach is at most $`C(a/r)^c`$. Indeed the upper law is dominated, for actual open paths, by a **full** box with wired outer boundary, by adding missing edges, or equivalently undoing their conditioning to be closed. A path to the cut precludes a closed dual circuit at every intervening separated dyadic scale. Input 2 proves the asserted power. This argument needs no half-circuit on the graph boundary.

**Event influence.** Let $`B`$ be increasing. At the working radius $`r`$ consider either of these events.

* A threshold on the connectivity partition of the artificial cut of the radius $`r`$ box, induced using only edges in that box.
* An open crossing between two boundary arcs at distance at least $`4r`$.

Then, for some $`d>0`$,

```math
 |\operatorname{Cov}(\omega_e,1_B)|\le C w_e(r),\qquad
 w_e(r)=a^{-1}(a/r)^d .
 \tag{3}
```

Here a threshold means any increasing event of the partition. The artificial cut in the first case excludes vertices where the graph simply ends before the cut.

To prove this, let $`U_s`$ denote nondetermination of $`B`$ given the states outside the edge set cut out by the box of dyadic radius $`s`$ about $`e`$. Use F, Lemma 5.5 with boxes intersected with our graph, just as in its Section 6.3. Up to constants the covariance is bounded by

```math
 |J_e(r')|\,\phi(B)+
 C\sum_{1\le s\le r'} |J_e(s/2)|\,\phi(B\cap U_s),
 \tag{4}
```

where $`r'`$ is dyadic comparable to $`r/8`$ and we use 1 as the bound at the first scale. Indeed telescope the conditional probabilities of $`B`$ with respect to the decreasing exterior sigma-fields, starting with all edges. The increment has conditional mean zero given the next field, vanishes off nondetermination and has absolute mean there bounded in integral by twice $`\phi(B\cap U_s)`$. The conditional mean of $`\omega_e`$ on the preceding field ranges over the indicated interval. The free original boundary is essential for using (2).

On $`B\cap U_s`$, closing the small box destroys a connection. A witnessing open path passes through that box and goes to distance at least $`r`$ in at least one direction. In the first case use two cut vertices connected before but disconnected after closure. In the second, the arc separation suffices. Thus a one-arm bound from $`C\max(a,s)`$ to order $`r`$ gives a factor $`C(\max(a,s)/r)^c`$, by full-box domination as above. Furthermore for $`s\ll a`$ there are four alternating arms from order $`s`$ to a small multiple of $`a`$. Indeed the two ends of the destroyed connection are outside that bulk box, and its initial and terminal pieces belong to distinct open clusters in the annulus, forcing the two separating dual arms (F, proof of Lemma 5.6). For a crossing, both ends are on the graph boundary. Condition outside a buffered bulk box and apply input 3. The one-arm event used above is exterior to this buffer, so the factors multiply. We have proved

```math
 \phi(B\cap U_s)\le
 C\min(1,(s/a)^{1+\epsilon})(\max(a,s)/r)^c .
```

Using (2) in (4), scales below $`a`$ sum to $`C a^{-1}(a/r)^c`$ by the strictly positive $`\epsilon`$. Larger scales contribute at most that much each. Absorb $`1+\log(r/a)`$ by taking $`d=c/2`$. This proves (3).

## 2. Connecting the marks without a strip identity

We need two consequences of these estimates. For separated arc crossings of a free quad of diameter $`O(h)`$ with arc distance $`\gtrsim h`$ and at most $`ChB`$ edges of depth below $`B\le h`$, (3) gives

```math
 \left|\frac{d}{dp}\phi_p(B_{\rm cross})\right|
 =\frac{\sum_e\operatorname{Cov}_p(\omega_e,1_{B_{\rm cross}})}{p(1-p)}
 \le Ch .
 \tag{5}
```

Indeed take $`r`$ a small fixed multiple of $`h`$. A dyadic depth $`b\le r`$ contributes at most $`Ch(b/r)^d`$ and the deeper edges contribute $`O(h)`$. The identity follows by differentiating the FK weights.

**Local separators.** In the coordinates at a mark $`x`$, for every large enough $`h\le\eta n`$ there is an increasing event of probability bounded below producing an open connected set in

```math
 \{h/2\le \|z-x\|_\infty\le12h\}
```

separating the mark from outside that box in the disk. It contains a left-right crossing of $`[-5h/2,5h/2]\times[6h,8h]`$. Here and below $`\eta>0`$ can be decreased by any fixed factor.

For clarity take the horizontal rectangle **with sides at $`\pm(5/2)h`$**, so its entire bottom is strictly above the graph, and use this width for the stated crossing. On each of the two vertical strips $`h\le \pm u\le2h`$, take a top-to-bottom crossing from height $`10h`$ to the actual free perimeter. To construct each quad, descend on its two side columns until the first contact with the perimeter, joining those contacts by the perimeter subarc in this patch. The arc lies in the strip enlarged by $`O(1)`$ by the order assumption. These cuts and the top close a topological rectangle. All columns in the middle half supply disjoint paths of length $`O(h)`$ down to the bottom arc, by stopping at the first hit. Thus its discrete extremal length is bounded, by a unit current divided between these paths, or Cauchy–Schwarz in the extremal-length definition. The counting condition for (5) follows from the graph and the three straight cuts. At criticality the crossing probability is bounded below under free boundary by [Chelkak, Duminil-Copin and Hongler, Theorem 1.1(i)](https://arxiv.org/pdf/1312.7785). By (5) this persists in our window if $`\eta`$ is small enough, since the loss is at most $`CLh/n`$. In the full domain the probability is at least the free-quad value. The horizontal crossing has the usual near-critical rectangle bound (F, Theorem 2.B). FKG and planarity join the three crossings. A subpath is a crosscut between perimeter pieces on opposite sides of the mark. Together with the intervening perimeter it encloses the mark side inside the stated box. In particular every path from the mark to the exterior meets the connected set. This argument concerns paths inside the closed disk, so running along the perimeter cannot bypass a crosscut endpoint.

The same separation holds from every vertex within $`h/10`$ of the mark. A downward segment to its first perimeter hit stays within $`h/2`$ by the slope bound, and lands on the intervening perimeter arc. Two such separators at fixed-ratio scales can be required to be connected with probability bounded below. Include a vertical crossing of a central rectangle of half-width $`h_{\rm small}/4`$, from height $`5h_{\rm small}`$ to $`9h_{\rm large}`$. It lies inside and meets the horizontal crossings of both. FKG applies throughout.

**A comparable exterior event.** Let $`A=\{x\leftrightarrow y\}`$ in $`G`$. For an edge $`e`$ put $`R`$ equal to the smaller distance to the two marks, capped at $`\kappa n`$. Choose $`\kappa`$ so small that the two mark patches out to $`1000\kappa n`$ are disjoint and all separator scales used there are admissible. For $`R`$ above a fixed constant we claim there is an increasing event $`A^+`$ with

```math
 A\subset A^+,\qquad
 \phi(A^+)\le C\phi(A),\qquad
 A^+\text{ determined outside the box of radius }R/4\text{ at }e .
 \tag{6}
```

If the distance is uncapped and $`x`$ is nearer, require just an arm from $`x`$ to the boundary of its radius $`R/4`$ box and one from $`y`$ to the boundary of the radius $`4R`$ box about $`x`$, stopped at first hit. This is exterior as required. Separators about $`x`$ at scales $`R/100`$ and $`50R`$ together with their connecting crossing join the arms. By FKG this proves (6). At the cap require arms to radius $`R/4`$ about each of their own marks. Use two separators of scale $`R/100`$ and join their horizontal crossings through the interior. To justify the latter uniform probability, from each horizontal crossing use the central vertical rectangle up to height $`10R/100`$. Their upper parts now have fixed positive width and distance to the boundary after rescaling. A compact polygonal path in $`D`$ joins the two interior locations. A fixed finite chain of overlapping rectangles inside the domain, with longitudinal crossings and transverse crossings in the overlaps, supplies the joining event by F, Theorem 2.B and FKG. The patches may use axes fixed at the continuum marks. For large $`n`$ the same chain works by compact containment, using overlaps of positive width. This proves (6) at the cap.

**Relative influence.** Take $`r`$ comparable to $`R/16`$. For the marked connection we obtain

```math
 0\le\operatorname{Cov}(\omega_e,1_A)\le C\,\phi(A)\, w_e(r).
 \tag{7}
```

To see the extra factor, use (4) for $`A`$. For $`s\ll a`$ the same pivotal four arms are necessary as in (3), as both marks are far away. They are in a buffered box well inside radius $`R/4`$. Conditional on the exterior in (6), input 3 remains uniform by the domain Markov property. Hence

```math
 \phi(A\cap U_s)\le C\phi(A^+)\min(1,(s/a)^{1+\epsilon}).
```

One also needs the large-scale decay in (3). The open path witnessing $`A\cap U_s`$ reaches from the small box to distance $`r`$ before leaving the unconditioned region. Even conditional on the exterior in (6) its one-arm bound still follows by dominating with a full box wired at radius $`R/4`$. The graph's perimeter inside that box remains free. For the product with the four-arm bound, condition further outside the smaller bulk buffer as before. Thus the estimate just displayed gains the factor $`C(\max(a,s)/r)^c`$, and the same summation proves (7). At bounded $`R`$ just use the bound $`\phi(A)`$.

In a dyadic shell $`R\asymp H`$ about a mark the sum of $`w_e(r)`$ is $`O(H)`$. Indeed at depth $`b<r`$ there are $`O(Hb)`$ edges in a dyadic band, and there are $`O(H^2)`$ deeper edges. Sum in $`H`$ and count the capped part once using the global boundary bound. Consequently

```math
 \left|\frac{d}{dp}\log\phi_p(A)\right|
 = \frac{\sum_e\operatorname{Cov}_p(\omega_e,1_A)}
 {p(1-p)\phi_p(A)}\le Cn .
 \tag{8}
```

No estimate of the endpoint one-arm exponent was used.

## 3. Returning to the spin graph

Write $`H=\sum_e\sigma_i\sigma_j`$ over the interactions and $`Z^+,Z^{\rm Dob}`$ for the two partition functions. Put $`p_0=1-e^{-2\beta}`$ and $`p^*/(1-p^*)=2(1-p_0)/p_0`$. Both parameters lie in windows of the required type whenever $`|\beta-\beta_c|\le M/n`$, for fixed $`M`$. We have

```math
 \ell(\beta)=\log (Z^{\rm Dob}/Z^+)=\log\phi^{\rm free}_{G,p^*}(A).
 \tag{9}
```

Indeed the disagreeing interactions form a subgraph of the cell sides with odd vertices precisely $`x,y`$, or none for all plus. Conversely the parity conditions integrate to spins, uniquely since the outside signs are fixed. For example take one vertex for the exterior of the cell disk in the plane dual of $`G`$, use the prescribed sign on each edge into this vertex, and integrate products along paths. The adjusted products around all faces are one by parity, which gives path independence. The weights apart from a common factor are $`(e^{-2\beta})^{\#\text{disagreements}}`$. Taking the ratio gives the high-temperature expansion for the free dual two-spin function at $`\tanh\beta^*=e^{-2\beta}`$, equal to the free FK connection. This proves (9) even when two fixed neighbors coincide. By (8) and bounded $`dp^*/d\beta`$,

```math
 \sup_{|\beta-\beta_c|\le M/n}|\ell(\beta)-\ell(\beta_c)|\le C_M .
 \tag{10}
```

For distinct interactions all-plus energy covariance is $`4/p_0^2`$ times wired primal FK bond covariance (F, Lemma 2.1). Wiring the exterior gives exactly the plane dual of $`G`$, allowing parallel edges. Complementation of dual bonds converts this covariance into the free bond covariance on $`G`$ at $`p^*`$ by planar FK duality. Thus it suffices to sum far pairs on a free graph.

For $`e,f`$ with distance $`\rho`$ large, take disjoint radius $`r=\lfloor\rho/4\rfloor`$ boxes. Expose the edges in the first. The conditional mean of $`\omega_f`$ is an increasing function of the connectivity partition on the first artificial cut, and by (2) on the second box its range is at most $`C w_f(r)`$. Integrate its level sets using (3), as in F, Proposition 6.4. This proves

```math
 0\le\operatorname{Cov}(\omega_e,\omega_f)\le C w_e(r)w_f(r).
 \tag{11}
```

No wiring of the perimeter of $`G`$ enters either factor.

Set $`d_e`$ equal to the distance from the primal edge midpoint to the fixed spins, $`r_e=\lfloor d_e/3\rfloor`$. Depth on $`G`$ agrees with $`1+d_e`$ within fixed factors. At each dyadic separation $`\rho\asymp S`$ and fixed $`e`$, $`\sum_f w_f(r)\le CS`$ by the local counting bound as after (7). Far pairs $`|f-e|>r_e`$ have $`1+d_e\le CS`$. Summing $`w_e(r)`$ over this range costs $`O(n)`$ by the global counting bound, again summing dyadic depths. Hence summation of (11) for far pairs costs $`O(\sum_S nS)=O(n^2)`$, including bounded separations by the trivial bound.

Write $`\chi_\beta(e;r)`$ for the sum of infinite-volume spin energy covariances with $`e`$ up to Euclidean midpoint distance $`r`$, including itself. Put $`X=\sum_e\chi_\beta(e;r_e)`$. For near pairs use F, Theorem 5.11 in the original all-plus spin graph. When $`r_e`$ is large its required disk of radius $`2r_e`$ is inside by definition, and bounded radii cost $`O(1)`$ per edge. This and the far-pair sum prove

```math
 \operatorname{Var}^+_\beta H\le X+Cn^2.
 \tag{12}
```

## 4. Cancellation, likelihoods and limits

Here are details of applying the remaining results of F to this geometry. For the explored path $`g`$ set

```math
 \Pi(g)=1+n^{-2}\sum_e \log^+
 \frac{d_e}{1\vee\operatorname{dist}(\operatorname{mid}(e),g)} .
```

Use lattice coordinates for the path.

* For either turning rule the explored spin values are read off from the path, with pins on its two sides of opposite signs. In the ambiguous case inspect first the forward corner corresponding to the preferred turn as in F Section 1.2, interchanging the two signs and sides for the reverse rule. Boundary corners supply prescribed values. Resolve a double visit by the two disjoint local strands. In the disk this yields a crosscut with one constant boundary sign on each side, including the original perimeter there. An uninspected component cannot cross it, since every crossed edge has both its endpoints pinned. All pins inspected by the exploration lie within bounded distance of the path. Thus conditional on the path each remaining component has constant boundary condition, with independent components, exactly the property used in F Section 2.3.
* F, Proposition 5.12 now gives $`\operatorname{Var}_\beta(H\mid g)\ge X-Cn^2\Pi(g)`$. Explicitly retain only pairs within one third of the distance to the nearest pin in the slit components, dropping bounded radii and using nonnegative covariances after spin flip. The local comparison of F, Theorem 5.11 costs $`O(1)`$ per retained central edge. F, Corollary 5.8 bounds the missing infinite-volume shells by a constant times one plus the displayed positive logarithm per edge. The proof uses no shape assumption on the slit components.
* For each fixed $`\lambda>0`$, $`E_\beta e^{\lambda\Pi}\le C_{\lambda,M}`$ uniformly in this window by the proof of F, Proposition 4.1. In detail, Lemma 4.2 uses disjoint interior annuli up to a small multiple of the minimum of distance to the boundary and to the other selected edges. A monochromatic nearest-neighbor circuit there excludes the interface from its interior. The conditional lower bound via RSW in those annuli is unchanged. In the binomial-moment summation in Lemma 4.3 the edges lie in a box of side $`Cn`$, $`d_e\le Cn`$, and there are $`O(b^2)`$ lattice edges in a radius $`b\ge1`$ disk. These are the same counting bounds up to constants. Equivalently enlarge the containing square and use its side in the numerical upper bounds of that proof, keeping the actual $`d_e`$ in the annulus estimate. This gives the bound $`(C2^{-k\epsilon_0} n^2)^j`$ for the expected binomial moment of order $`j`$ at level $`k`$ of F (19), with some $`\epsilon_0>0`$. The exponential-moment summation there only changes by fixed factors since the levels vanish for $`2^{k-1}>Cn`$ and their normalized counts are bounded.

For completeness put $`f_g(h)=\log P_h(g)`$. Its second derivative is the conditional variance of $`H`$ minus the full Dobrushin variance. By (9), (12) and the preceding conditional bound,

```math
 (f_g(h)+\ell(\beta_c+h))''\ge -Cn^2\Pi(g).
```

Take $`M>|m|\max(1,|u|)`$. Adding $`Cn^2\Pi(g)h^2/2`$ gives a convex function, whose value at $`ut`$ is at least the extrapolation through $`0,t`$ when $`u>1`$ or $`u<0`$. Using (10) yields

```math
 u f_g(t)+(1-u) f_g(0)-f_g(ut)
 \le C_u+C u(u-1)m^2\Pi(g)/2.
```

Exponentiate and average under $`P_{ut}`$ to get (1). The finitely many small meshes have common finite support, so they do not affect boundedness. Jensen under $`P_t`$ with $`u>1`$ and under $`P_0`$ with $`u<0`$ gives the two relative entropy bounds.

By [Chelkak et al., Theorem 1](https://arxiv.org/pdf/1312.0533), the critical laws converge to chordal $`\mathrm{SLE}_3`$ in the marked domain. The equivalent local drawings change the uniform metric modulo increasing reparametrization by $`O(1/n)`$. Hölder with (1) transfers tightness. For any $`q>1`$ the reverse moment under $`P_t`$ is precisely the moment of order $`1-q`$ under $`P_0`$. Pass both Hölder bounds for bounded continuous test functions to a subsequence and apply $`L^q`$ duality as in F, Lemma 3.5. This proves both absolute continuities and the claimed integrability, without identifying a unique massive law.

The [finite check](check.py) tests (9), its differentiated form, and the variance conversion including diagonal terms by exact enumeration. No asymptotic estimate relies on enumeration.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
