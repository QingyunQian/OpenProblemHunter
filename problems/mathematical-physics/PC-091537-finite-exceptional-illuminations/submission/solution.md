# PC-91537 · Only finitely many bad second illuminations for each first pattern, including in three dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do two nonparallel incident plane waves determine a sound-soft obstacle with any number of components?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091537/)

**Partial result**

For every realizable first complex far field, all but finitely many second directions separate every pair of its candidate obstacles simultaneously. This holds for the stated $C^2$ class in both dimensions. With $m$ the Dirichlet count through $k^2$ of a containing ball determined by the first data, there are at most $L=2^{\lfloor m/3\rfloor}$ candidates and at most $\binom L2\max(0,\lfloor(m-1)/2\rfloor-1)$ exceptional nonparallel direction axes.

This gives a two-illumination protocol with probability one for every target even in 3D, after any fixed first illumination. Whether the finite exceptional set is empty for every pattern remains open.

## Quantifiers

Fix $k$, a first direction $e$ and a realizable first pattern. We prove a uniform statement over *all* targets giving that pattern, even without specifying their number of components. It implies that a second direction drawn from any atomless distribution works with probability one for each fixed first data set. This order of quantifiers is important.

We use the subdivision of Yin, §8.1, who treats analytic Jordan components in the plane. The step needing care for smooth surfaces in three dimensions is the continuation of exposed coincidence. We first give that step independently.

## Exposed coincidence cannot stop

For two targets with equal first data the fields agree on the unbounded common exterior $G$ by Rellich's lemma and unique continuation. Suppose two component walls agree on a relatively open patch exposed on the same side to $G$. Their entire boundary components agree. In our class a connected obstacle component has connected boundary: a second closed boundary sheet would enclose a cavity by separation, and its exterior collar cannot be filled by any other component because the closures are disjoint. This contradicts connected exterior. A shared complete wall therefore identifies the entire bounded component.

To prove continuation, take the set of points of the first wall with local exposed coincidence on the second. It is open in the first wall. At a limit point the normals still agree. Use graph coordinates $(y,t)$ with domains below $t=f_i(y)$, $i=1,2$. No other walls of either obstacle enter the chart. The connected region above both graphs in a small cylinder intersects $G$, hence is in $G$. We show the graphs coincide in a neighborhood.

Let $K$ be the closure of the interior of $\{f_1=f_2\}$ in the horizontal chart. Take a horizontal ball in the complement of $K$ tangent at $y_0$ to $K$, contained in the chart. Such a ball is obtained by taking a center outside $K$ close to the given boundary point and using its distance to $K$. Disagreement is dense in this ball. The real parts $v_i$ of the two total fields are nontrivial by the incident cosine at infinity. If the original limit point is in $K$ but not in the interior of the coincidence set, such balls exist arbitrarily nearby. The two first derivatives agree at $y_0$ by continuity. For each field lift its real part to a harmonic function
$$
 v_i(y,t)\exp(ks)
$$
in one additional real variable $s$, with zero Dirichlet data on the product wall. Kenig–Zhao Theorem 1.1 applies locally since the boundary is $C^2$ and thus $C^1$-Dini. The finite frequency bound at a fixed small radius can be taken separately for each nontrivial local function (choose a radius with positive height integral). At the contact point it gives a nonzero homogeneous harmonic polynomial $P_i$ of degree $m_i\ge1$ with remainder $o(r^{m_i})$ and gradient remainder $o(r^{m_i-1})$. The polynomial is independent of $s$ because under dilation the additional exponential tends to one. It vanishes on the tangent plane by the Dirichlet condition. Its vertical derivative there is a nonzero polynomial of the tangent variables. Otherwise both Cauchy data would vanish identically since the vertical direction is transverse, forcing the harmonic polynomial to vanish by the Laplace recurrence.

Choose an inward horizontal vector $h$ at the tangent ball point avoiding the zero sets of both derivative polynomials evaluated at $(h,Df_i(y_0)h)$. This is possible because the inward cone is open. For a sequence $r\downarrow0$ choose disagreement points $y=y_0+rh+o(r)$ inside the ball using density, passing to a subsequence with one fixed lower graph. At those points both heights have the same first-order expansion. The vertical derivative of the lower field vanishes somewhere between them by Rolle's theorem, by agreement of the fields above both. Divide by $r^{m_i-1}$ and use the gradient remainder. This contradicts the choice of $h$.

Thus the exposed coincidence set is closed as well, and connectedness proves the assertion. The use of the closure of open coincidence is essential in dimension three because a section of the normal derivative may have zeros in tangential directions.

## Finiteness without a bound on components

The first pattern gives the outgoing scattered field near infinity by the outgoing spherical or circular harmonic expansion. Choose a radius $R$ outside which this expansion converges locally smoothly and has modulus strictly below one. Such radii exist by realizability and decay. Every candidate lies inside the closed ball: otherwise approach a farthest point of that obstacle along the outward ray. In the exterior of the ball of that farthest radius the total field agrees with the plane wave plus this continuation by uniqueness. The limiting modulus cannot vanish. Thus one can fix the enclosing ball from the first data alone. Write $m=N(B_R)$ for its Dirichlet count at most $k^2$, with multiplicities.

Here are details of spectral subdivision to make clear the smooth-wall hypotheses. For any nonempty finite list $S$ of distinct candidates let $G_S$ be the unbounded exterior of their closed union, $X_S$ the interior of its filled hull $\mathbb R^d\setminus G_S$, and
$$
 Y_S=X_S\setminus\bigcap_{D\in S}\bar D.
$$
There is one common field on $G_S$ for each common illumination. Its boundary trace is zero, since at every such point at least one of the obstacles has a wall. For $A\subset S$ nonempty we have $Y_A\subseteq Y_S$. If $G_A$ strictly increases, take any connected component $Q$ of $G_A\cap X_S$, which is nonempty since the filled hull is the closure of its interior. Then $Q\subset Y_S$ is disjoint from $Y_A$. For the common field on $G_A$, the trace on $\partial Q$ is zero, either directly on $\partial G_A$ or by agreement from $G_S$ on $\partial G_S$ inside $G_A$. The real phases restricted to $Q$ belong to $H^1_0(Q)$: they have finite local energy up to the individual smooth walls and the truncations $\operatorname{sgn}(v)(|v|-\epsilon)_+$ are compactly supported in $Q$ and converge in $H^1$. This step imposes no regularity on intersections of walls.

If $|S|>1$ choose a noncommon component $C$ with a small exposed wall patch disjoint from every other distinct closed component of the family. To see this, first avoid the closed components common to $S$ and move from infinity to an interior point of a noncommon component. The complement of the discarded common components is connected, since each has connected exterior and a connected exterior collar disjoint from the others, so a path can detour around each. First contact gives a patch of $\partial G_S$ away from the common components. Some wall contains a relatively open subpatch by the finite closed cover and Baire's theorem. This yields a smooth exposed piece: in a local cylinder with boundary of $G_S$ confined to that wall, the connected exterior side must lie in $G_S$. Every different wall meets the piece in a closed set without relative interior by exposed continuation for that pair. Shrink to avoid all of them.

Split the list according to presence or absence of $C$. For the absence child the common exterior strictly increases. If the presence child has unchanged exterior, a thin connected exterior collar of $C$ lies in the original exterior since it avoids the other walls of that child and meets $G_S$. Use the comparison domain $Q$ of the absence child meeting the interior side of the exposed piece. The collar confines this domain inside $C$, so $Q$ is disjoint also from the presence child's $Y$. Thus each branch loses a comparison domain.

For one common illumination the two real phases on $Q$ are independent, as shown below. The first Dirichlet eigenvalue is simple on a connected bounded open set, so $N(Q)\ge3$. Zero extension and the min-max principle give a drop of at least three in $N(Y)$ on either branch. The splitting depth is at most $\lfloor m/3\rfloor$, hence there are at most $L$ leaves. Applying this to every finite sublist proves finiteness for the entire class.

## Exceptional directions

For a pair of distinct candidates take one comparison domain just constructed. It depends only on the two obstacles. For **each** common incident direction the corresponding real and imaginary fields on that domain are eigenfunctions for $k^2$. For $r$ directions no two equal up to sign, these $2r$ real functions are independent. Any relation would continue on the connected exterior used for the comparison. At infinity it would force a sum of plane waves of distinct wave vectors $\pm k e_j$ to decay. Restrict to a ray with all projected frequencies distinct. The long-interval mean square tends to the sum of squares of the absolute coefficients, forcing all to vanish. Thus $m\ge N(Q)\ge 2r+1$. One axis is already used by the first data. Union over unordered pairs gives the asserted finite bound, simultaneous over all candidates. In particular $m<5$ rules out any ambiguity for two nonparallel illuminations.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091537/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15273)

[Wu and Yang, §7](https://arxiv.org/pdf/2612.38266) for the question and the planar arc argument. [Yin, Proposition 2 and §8.1](https://arxiv.org/pdf/2612.35174) for the subdivision of analytic planar families. [Kenig and Zhao, Theorem 1.1](https://arxiv.org/pdf/2107.06324) for the quantitative harmonic expansion at Dini walls. I also checked [Diao, Liu and Tao](https://arxiv.org/pdf/2612.39303) on related single-pattern rigidity.
