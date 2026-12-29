# A compact transversal criterion for three-control sphere bifurcations

## 1. The classification

Let $S$ and $S'$ be the two spheres with any compatible metrics. Write $D\subset S$ and $D'\subset S'$ for the required **central** continuity sets. Use the entire marked sets of PC-14978, including the boundaries of the prescribed accumulation sets of nearby periodic and separatrix trajectories. There is no assumption that these boundaries reduce to the central orbits.

We give the equivalent-criterion version of the classification requested in the question. A feature is that the gluing obstruction lives at **one control value**, even when there are infinitely many bifurcation surfaces accumulating there. It is a compact transversal problem in a fixed compact metric space. Here a transversal of a family of subsets means a set meeting each member.

Let $\mathcal K(Z)$ denote the nonempty compact subsets of a compact metric space with the Hausdorff metric. Use the two compact metric spaces
$$
 X=\mathcal K(S\times S'),\qquad Y=\mathcal K(X).
$$
Their compactness follows by taking finite nets at decreasing scales and a diagonal subsequence, or by compactness of the Hausdorff hyperspace. Section 2 gives single-portrait tests using the vector fields at just one pair of parameters. They define a subset $\mathcal A(a,b)$ of $X$ and its closure $C(a,b)$. Use the empty set as a failure indicator, separate from $Y$.

Test each pointed homeomorphism germ $b=h(a)$ of the three-dimensional control spaces as follows.

1. **Single-portrait obstruction.** Require $\mathcal A(0,0)\ne\varnothing$ and $C(a,h(a))\ne\varnothing$ for every nonzero sufficiently small $a$. Otherwise this control change fails even weak equivalence.
2. Form the following compact family of compact subsets of $X$:
$$
 \mathcal L_h=
 \bigcap_{\epsilon>0}\overline{
 \{C(a,h(a)):0<|a|<\epsilon\}}^{\,Y}.
 \tag{1}
$$
Use sufficiently small $\epsilon$ throughout. In particular the closure here is taken **after** forming the set of possibilities for each parameter. The members $L$ of $\mathcal L_h$ are Hausdorff limits of whole compact sets of possibilities.
3. **Central obstruction.** Require a pair $(G_0,K)\in X\times Y$ satisfying the following tests:
$$
 G_0\in\mathcal A(0,0),\qquad K\cap L\ne\varnothing\quad(L\in\mathcal L_h).
 \tag{2}
$$
For every $G\in K$ impose
$$
 G[p]=G_0[p]\quad(p\in D),\qquad
 G^{-1}[q]=G_0^{-1}[q]\quad(q\in D').
 \tag{3}
$$
Here brackets are relation sections, so $G[p]=\{y:(p,y)\in G\}$. We require both projections of every $G\in K$ to be full. The central sections in (3) are singletons. Members of $K$ may be multivalued elsewhere.

**Theorem.** Two germs are moderately equivalent if and only if some control change passes both obstructions. This distinguishes failure of weak matching, weak matches with no acceptable joint limit selection, and successful moderate matching. The criterion is independent of the metrics. When the marked sets are countable unions of compact sets the entire central obstruction, including the unknown $G_0$, can be tested by a single countable tree as in Section 4. The main criterion does not require this extra regularity.

The inputs in (1) use unlinked individual fields. The test never assumes a choice of matching maps varying with the controls. In particular it imposes no joint continuity at unmarked parts of the central portrait. The control homeomorphism in the criterion may also be given by nested boxes. On dyadic closed subcubes of a small cube about zero give nested closed rational target boxes of uniformly vanishing mesh, intersecting for incident source cubes at each level, with the central address sent to zero. Require that for each $n$ some depth with source mesh less than $1/n$ separates by disjoint target boxes all source cubes at distance at least $1/n$. Limits define a continuous injection by incidence and separation. Invariance of domain gives the pointed homeomorphism germ. Conversely enclose the compact images under a control change in successively smaller rational boxes with an arbitrarily small slack, using uniform continuity and uniform separation on a compact source cube. Thus the test can be phrased with control coordinates alone.

## 2. The individual tests

For fields $v_a,w_b$ put a compact relation $G$ in $\mathcal A(a,b)$ by the following explicit tests.

* Its two projections are full, and every section and inverse section is a singleton. These are compact relation tests. For example forbid two points with the same first coordinate and second coordinates at distance at least $1/n$, for each $n$.
* Forbid any pair in $G$ for which exactly one entry is an equilibrium.
* Choose a countable cover of the regular target by oriented flow boxes. In each there are transverse and longitudinal coordinates, the latter increasing in forward time. Choose once a dense countable set of source positions. From each regular position on this list take the compact positive orbit segments of all positive rational durations. For each such segment $I$ and each target box $U$, whenever $G[I]\subset U$, require the two related target endpoints to have the same transverse coordinate and the terminal longitudinal coordinate to be at least the initial one.

Only ordinary flow segments and charts of individual fields enter. The first test makes the relation the graph of a homeomorphism $f$, by compactness and the Hausdorff property. We claim the remaining tests are equivalent to matching oriented orbits.

For necessity, an image arc contained in a flow box is on a single plaque. A given orbit has at most countably many plaques in a box, by the countable number of components of the inverse image of the box in its time line. The connected arc has constant transverse coordinate. Its direction gives the required order. For sufficiency, take an arbitrary short regular source segment whose image stays in one target box. It can be approximated by the sampled segments from regular positions and positive rational times, with images still inside that box. This follows from continuous dependence over a compact interval, continuity of $f$, and compact containment in the open box. Passing to the limit gives the transverse equality and the longitudinal order. For distinct endpoints the order is strict by injectivity. Thus sufficiently short arcs at every regular point map to positive arcs, and open subarcs map to relative orbit neighborhoods. Each complete target regular orbit is partitioned into disjoint relatively open images of source orbits. Its intrinsic orbit topology is connected, so there is just one such image. This proves the claim.

The set $\mathcal A(a,b)$ is a countable intersection of open sets in $X$. Full projections are closed conditions. For each $n$ the forbidden double sections constitute a closed set by compactness. The equilibrium mismatch is a countable union of closed failures by testing distance at least $1/n$ from the closed zero set on the other side (the empty-set case is immediate). On the space of homeomorphism graphs, Hausdorff convergence to another homeomorphism graph implies uniform convergence of the functions, by compactness and uniqueness of the limiting sections. For a fixed segment the antecedent of the box rule is therefore open, and violation of the endpoint tests within that box is also open. Thus the rule is relatively closed on this space. This proves the countable-intersection assertion. Section 4 explains how to determine $C(a,b)$ from these tests, without treating a closure of nonempty approximations as a true orbit match.

## 3. Reduction of the entire gluing problem to (2)–(3)

Suppose first that an equivalence exists. Use its control change and write $G_a$ for the graph of the phase map at $a$. Let $K$ be the set of all limits of $G_{a_i}$ for $a_i\ne0$ tending to zero. This is compact and nonempty, with both projections full for each member. If $G_{a_i}\to G$ and $(p,y)\in G$ with $p\in D$, take graph points $(p_i,y_i)\to(p,y)$. Joint continuity at $(0,p)$ forces $y$ to be the central image of $p$. The inverse argument gives the other equality in (3). Now take any $L\in\mathcal L_h$ and a sequence along which $C(a_i,h(a_i))\to L$. Extract a convergent subsequence of $G_{a_i}$ in $X$. Its limit lies in $K\cap L$ since $G_{a_i}\in C(a_i,h(a_i))$. This proves necessity.

Conversely let (2)–(3) hold. For nonzero sufficiently small controls put
$$
 e(a)=\min_{G\in C(a,h(a)),\,H\in K}d_X(G,H).
$$
Then $e(a)\to0$. Otherwise a sequence with $e(a)$ bounded below by a positive constant has a subsequence on which the compact sets $C(a,h(a))$ converge in $Y$. Their limit belongs to (1) and is disjoint from $K$, contrary to (2). The minimum distance to a fixed compact set is continuous under Hausdorff convergence, giving the last inference.

Choose **independently at each $a$** an actual $G_a\in\mathcal A(a,h(a))$ within $e(a)+|a|$ of $K$, possible by the definition of closure. Use $G_0$ at zero. Every cluster relation of these graphs as $a\to0$ lies in $K$. For $p_i\to p\in D$ and $a_i\to0$, any subsequential limit of the images must belong to $G_0[p]$. Indeed on the nonzero subsequence extract a convergent graph subsequence and use (3), and at zero use continuity of the central homeomorphism. Since this section is a singleton, the entire image sequence converges to it. The same argument on inverse sections uses $h^{-1}(b_i)\to0$ whenever $b_i\to0$. This is precisely the two joint continuity requirements. The criterion follows.

## 4. Testing the compact conditions

A useful general rule applies to any compact metric space $Z$ with a chosen countable basis of balls. Given open conditions $O_i$ in $Z$, form a countable tree of finite strings of closed balls with centers in a fixed countable dense subset and positive rational radii. At depth $n$ require diameter less than $2^{-n}$, containment in $O_1\cap\cdots\cap O_n$, and containment in the interior of the preceding ball when present. One may use relative balls. Delete terminal nodes, intersecting at limits, until no further deletion occurs. This takes a countable ordinal because the tree is countable. Survival of the empty root is equivalent to nonemptiness of $\bigcap_iO_i$. An infinite branch gives a point by compactness. Around any such point one may choose nested balls in the indicated opens, with the point in their interiors. Survival is equivalent to a branch by transfinite induction and successive child choices. Closed tests may be included as countable intersections of distance neighborhoods.

Apply this first to Section 2, adding the condition of membership in each desired basic open ball of $X$. This determines which balls meet the true single-portrait set and hence its closure $C$. No uniform modulus of continuity of all portrait changes is needed.

For the central test take $Z=X\times Y$. Full projections for all $G\in K$ are closed conditions. The requirement of meeting every $L$ in the compact family (1) is closed, for example by testing that the maximum over $L$ of the minimum distance between $K$ and $L$ is zero. For each compact part $D_i\subset D$ forbid the following closed failures for every $n$:
$$
 G\in K,\quad p\in D_i,\quad(p,y)\in G,\quad(p,y_0)\in G_0,
 \quad d(y,y_0)\ge1/n
$$
with existential quantifiers on all displayed witnesses. Closedness follows by compactness and closed membership for Hausdorff limits. Use the same tests with coordinates reversed on compact parts of $D'$. Together with the central single-portrait tests these are precisely (2)–(3) if those parts exhaust the marks. Thus one tree tests both the compact transversal and central graph. For instance closed boundaries, compact equilibria and countably many cycles and separatrix trajectories fit this version, since each trajectory is exhausted by compact time intervals.

## 5. Why uniform compatibility enters the answer

Testing each limiting family member separately for a good graph can overlook a compactness obstruction. In an abstract compact metric example take
$$
 L_n=\{1/n,2+1/n\},\quad L_\infty=\{0,2\},
 \qquad \text{allowed points } \{1/n:n\ge1\}\cup\{2\}.
$$
Every $L$ contains an allowed point. Every transversal using only allowed points contains all $1/n$ and thus cannot be compact. This illustrates the compact requirement in the proof, without asserting the example is itself a bifurcation. The attached finite checks give the forced hits on truncations. The theorem handles the entire germ via the two compact hyperspaces, including situations with varying numerical moduli and nonhyperbolic central fields.
