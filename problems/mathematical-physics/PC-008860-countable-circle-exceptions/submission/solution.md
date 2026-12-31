# PC-8860 · Only countably many metric shapes per Teichmüller disk can fail weak circle illumination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Density-one circle equidistribution when typical directions are weakly mixing](https://openrsi.foundation/openrsi-physics/commons/p/PC-008860/)

**Partial result**

For every compact translation surface there are at most countably many determinant-one flat metric shapes in its translation atlas for which the density-one circle conclusion can fail. Outside this countable set the mean-square estimate is uniform over starting points and over offsets of long time windows. At the specified metric I also prove the conclusion for finite translation covers, weakly mixing in typical directions, of surfaces with almost-everywhere pairwise disjoint directions, including Veech bases.

This improves almost every deformation to a countable exception set. The proof identifies a necessary shared singular spectral component for failure. It does not settle the fixed metric on every surface in the question.

## 1. A countable exceptional set in every disk

Fix a compact translation surface of area one, with the usual connectedness convention. Use old directions $v_\theta=(\cos\theta,\sin\theta)$, normalized angular measure $m$, and area $\mu$. Write $F_\theta^t$ for the directional flows. A positive definite symmetric real matrix $G$ of determinant one specifies a new flat metric in the same translation atlas. Equivalently act on the surface by $A\in{\rm SL}_2(\mathbb R)$ with $A^t A=G$, modulo rotation on the left. Under the identification of the point spaces the new unit velocity in old direction $\theta$ is
$$
 c_G(\theta)v_\theta,\qquad c_G(\theta)=(v_\theta^t G v_\theta)^{-1/2}.
$$
The new angular law in the old parameter is equivalent to $m$ with smooth positive density $c_G^2$.

**Theorem.** For every fixed surface, outside **at most countably many** such matrices $G$, the following hold.

1. For every fixed finite singular measure on the frequency line, almost every rescaled directional representation on $L^2_0(X,\mu)$ has maximal spectral type mutually singular to that measure. The angular null set may depend on that measure.
2. For every fixed ergodic probability flow on a standard probability space, almost every new unit directional flow is disjoint from it. The angular null set may depend on the fixed flow.
3. For each continuous $f$ and the circle averages $A_p(t)=\int f\,d\nu_{p,t}$ in this metric,
$$
 \lim_{T\to\infty}\ \sup_{p,\ a\ge0}\ \frac1T\int_a^{a+T}
                |A_p(t)-\mu(f)|^2\,dt=0,                                      \tag{1}
$$
where $p$ ranges over regular points. In particular the requested conclusion holds at each such $p$.

There is also a result at a specified metric. If the surface satisfies the weak mixing hypothesis of PC-8860 and is a finite translation cover of any surface with almost-everywhere pairwise disjoint directions, it satisfies (1). Branch values can be arbitrary. In particular this applies over every Veech surface by Chaika's appendix in [2]. The countability theorem itself needs no typical weak mixing hypothesis. At a prescribed metric without a covering hypothesis the proof leaves a singular-spectrum obstruction, described below.

The distinction with [1] is between a null set of deformations and a countable set of metric shapes. The mechanism is mutual singularity of the *parts of one fixed measure* that can be dominated, after a change of clock, by the product of angular measure and a fixed singular frequency measure. The argument does not require an individual directional flow to have purely singular spectrum.

## 2. The frequency measure

Take a countable dense family $f_j$ in the unit ball of $L^2_0(X,\mu)$. Let $\sigma_{\theta,j}$ be its scalar spectral measures, using the Fourier convention
$$
 \int e^{it\xi}\,d\sigma_{\theta,j}(\xi)
 =\langle f_j\circ F_\theta^t,f_j\rangle .
$$
The Koopman groups are strongly continuous by flow boxes and approximation. These are measurable kernels in $\theta$. Indeed the flows are jointly measurable away from trajectories hitting the singularities, as is seen by finite chart itineraries on each compact regular time segment. The displayed transforms are measurable, hence so are integrals against smooth compactly supported frequency tests by Fourier inversion and then all Borel evaluations. Put
$$
 \sigma_\theta=\sum_{j\ge1}2^{-j}\sigma_{\theta,j},
 \qquad d\rho(\theta,\xi)=dm(\theta)\,d\sigma_\theta(\xi).
$$
By the spectral theorem $\sigma_\theta$ is a maximal spectral type on the centered space, since a spectral projection killing the dense family is zero. The Kerckhoff–Masur–Smillie theorem [3] gives unique ergodicity for almost every direction. Thus $\rho$ has no mass on $\xi=0$. A null angular set also has zero $\rho$-mass.

For a candidate metric $G$ define $P_G(\theta,\xi)=(\theta,c_G(\theta)\xi)$ and $\rho_G=(P_G)_*\rho$. The conditional kernels here are the pushed-forward measures $\sigma^G_\theta=(c_G(\theta)\cdot)_*\sigma_\theta$, still maximal for the new clocks. For any finite positive singular measure $\tau$,
$$
 \sigma^G_\theta\perp\tau\ \text{for almost every }\theta
 \quad\Longleftrightarrow\quad \rho_G\perp m\otimes\tau .                      \tag{2}
$$
Indeed a separating set gives the forward-in-fibers assertion by Fubini. Conversely, if there is a nonzero common submeasure, write it by its Radon–Nikodym densities relative to the two measures. Disintegrating those expressions against the same $m$ gives nonzero common fiber submeasures on a positive-measure set, by equality on a countable generating algebra.

For every $G$ failing assertion 1 choose one witness $\tau_G$ and a nonzero measure
$$
  \eta_G\le\rho,\qquad (P_G)_*\eta_G\le m\otimes\tau_G,                       \tag{3}
$$
using (2) and the invertibility of $P_G$. These measures are pairwise mutually singular. To prove it, take two distinct metrics $G,H$ with witnesses. Let $N_G\subset\mathbb R\setminus\{0\}$ be a Lebesgue-null Borel carrier of $\tau_G$ away from zero. The set
$$
   B_G=\{(\theta,\xi):c_G(\theta)\xi\in N_G\}
$$
carries $\eta_G$. On the other hand, by (3),
$$
 \eta_H(B_G)\le\int \int
   {\bf1}_{N_G}\big((c_G/c_H)(\theta)\zeta\big)\,dm(\theta)\,d\tau_H(\zeta)=0 .
$$
Indeed $c_G/c_H$ is real analytic and nonconstant. A constant ratio would make the forms proportional and hence equal. Its derivative has only finitely many zeros, so for each fixed $\zeta\ne0$ the argument pushes angular measure to an absolutely continuous law by change of variables. At $\zeta=0$ the integrand is zero as well. The domination in (3) is essential. Merely knowing that each projected measure charges some frequency null set would not allow this Fubini argument.

For any finite list of distinct witnesses, their masses therefore sum to at most $\|\rho\|$. Only countably many can have positive mass. This proves assertion 1, including the order of its quantifiers. It also gives a fixed-metric obstruction. If the conclusion about circles fails at $G$, the rescaled angular-frequency measure must have a nonzero part dominated by some $m\otimes\tau$ with $\tau$ singular.

## 3. An elementary source of partial rigidity

Here and below work with an ergodic direction with no saddle connections and no periodic cylinders. Almost every direction has these properties by [3] and countability of the excluded directions. We explain the partial rigidity input in order to avoid any radial counting assumption on cylinders.

Take short straight segments $I$ perpendicular to the flow shrinking about one regular nonperiodic point with a nonsingular orbit. First return to such a segment is a translation on each of at most $b$ intervals, with constant time on each, where $b$ depends only on the cone data. Here are details of this usual transversal argument. The sweep of a little box on the segment has full saturation by ergodicity and returns almost everywhere by recurrence and Fubini. Cut the initial segment at first backward intersections with it of the incoming separatrices at singularities and of the backward rays from its two endpoints. There are at most two plus the sum of the cone multiplicities of such cuts. Only rays reaching the segment before a singularity count. A regular interior-to-interior first return extends on a neighborhood by parallel transport, preserving time since the two transversals are parallel and transitions are translations. At an endpoint of the maximal such interval the finite strip has a limiting segment of that same time. It either hits a singularity, hits an endpoint of the transversal, or extends. An earlier interior transversal hit persists for nearby segments and is impossible. Thus all internal endpoints are among the indicated cuts. This proves the bound, also for any subsegment used as a fresh transversal.

The return rectangles tile up to null sets, by first return and full saturation, so one base interval $J$ and its constant height $h$ have $|J|h\ge1/b$. Now take first return **to $J$**. One of its continuity intervals $K$ has $|K|\ge |J|/b$. Write $s$ for its return time. For every point of the rectangle over $K$ up to height $h$, its time-$s$ translate is within $|J|$ of it, because both initial points lie in $J$ and are carried through the same first rectangle. This rectangle over $K$ has area at least $b^{-2}$. The times $s$ tend to infinity. A bounded subsequence would contradict nonperiodicity and regularity of the central orbit by continuous dependence on a bounded time interval, with a flow box ruling out returns near time zero.

Consequently along a sequence the graph probabilities of the time maps converge to a self-joining dominating $\gamma$ times the diagonal joining, $\gamma=b^{-2}$. Indeed take a weak limit on the compact surface squared, observe the mass on the diagonal by closed neighborhoods, and use invariance and ergodicity to identify the diagonal part. Fixed-time flow maps are continuous off an area-null set, and the marginals are area, so invariance passes to the limit. This is the only rigidity needed. A constant change of clock changes the times by the reciprocal factor.

## 4. Disjointness

Fix an ergodic flow $S$ and a metric outside the exceptional set. Let $\tau$ be the singular part of a finite maximal spectral type of $S$ on its centered space. For almost every direction the centered spectrum of the new flow $U$ is mutually singular to $\tau$. Fix one such direction satisfying §3. In particular the two flows have no common nonconstant eigenfrequency, so the product probability is ergodic. This last standard criterion follows, for instance, because a nonconstant invariant vector in the centered tensor product gives a nonzero Hilbert–Schmidt intertwiner. Its compact norm square has a finite-dimensional invariant eigenspace, hence a common eigenfrequency.

Any joining defines a Markov intertwiner $J:L^2(X)\to L^2(S)$ by conditional expectation. On centered functions its image lies in the absolutely continuous spectral subspace of $S$. Indeed intertwiners commute with spectral projections, so each image vector's spectral measure is dominated by that of the source vector and is also absolutely continuous with respect to the maximal type of $S$. It gives no mass to the singular part. Hence along any times going to infinity $S^s J$ converges weakly to projection onto constants by the Riemann–Lebesgue lemma. Here the same letters denote Koopman operators, and the constant projection between the two spaces takes the integral.

By §3 along a subsequence $U^s$ converges weakly to $\gamma I+(1-\gamma)W$ for another Markov operator commuting with the flow, allowing the trivial case $\gamma=1$. Graph convergence gives this first for continuous functions and then in weak operator topology by isometry and density. Since $S^sJ=JU^s$, the product joining is a convex combination of the given joining with weight $\gamma>0$ and the joining of $JW$. Ergodicity makes the product extreme. Thus $J$ is the integral operator, proving assertion 2. This is a spectral version of the partial-rigidity disjointness mechanism in [1,2].

In particular for almost every pair of directions, the two flows are disjoint. For measurability one may use the following explicit test. On the compact metrizable set of self-couplings of area, integrate continuous product tests against the coupling and against its translates at rational times. For fixed directions these integrals are continuous in the coupling since discontinuities have zero mass under its fixed marginals. They are Borel in the directions, using a Borel convention on singular trajectories. A weighted summable list of the absolute differences, for bounded dense tests, vanishes exactly for joinings, by strong continuity in time. Existence of a nonproduct joining is the union over $k$ of the events that the minimum is zero over the compact set of couplings at distance at least $1/k$ from product, omitting empty sets. The minima can be computed on countable dense subsets. Thus Fubini applies to the almost-everywhere assertion with one fixed direction at a time.

## 5. Uniform time windows and covers

For a pair of saddle-connection-free, uniquely ergodic, disjoint directions, long orbit averages (the two coordinates use the **same** time) converge to the product integral, uniformly in the two initial points with regular forward trajectories. For clarity consider weak limits on $X^2$ of the empirical probabilities of any such long segments. Each marginal tends to area. We recall the small qualification needed for singular surfaces. A limit marginal has zero mass at the singular points because visits to their radius-$r$ balls cost $O(r)$ time per passage and are separated by a fixed positive travel time outside the smaller balls. Indeed take disjoint embedded cone neighborhoods of fixed larger radius. A straight line therein develops to a Euclidean segment and cannot come close twice without leaving the larger neighborhood. This gives an $O(r)(1+1/T)$ bound on the proportion. Locally the marginal is translation invariant in regular flow boxes, by integrating the flow derivative of a smooth compactly supported test and dividing the endpoint difference by $T$. It cannot charge a singular separatrix, since with no saddle connections the regular half of that leaf continues indefinitely without repetition, and a subarc with positive mass would give arbitrarily many disjoint equal-mass translates. Hence it is an invariant probability for the regular flow, and is area by unique ergodicity. With those marginals the joint limit is invariant as well, by shifting the time interval a fixed amount and using almost-everywhere continuity at the limit. Disjointness forces product. This compactness argument proves the asserted uniformity.

Replace $f$ by $f-\mu(f)$. Expanding the square in (1) and integrating in time gives the angular double integral of precisely these pair averages with test $f\otimes\overline f$. Given any sequence of window lengths tending to infinity, initial points and offsets, discard the null directions with a singular ray for any of those countably many points. For almost every pair the averages tend to zero, with common bound $\|f\|_\infty^2$. Dominated convergence proves (1) by contradiction. The same argument works with any fixed bounded angular density.

For each fixed $p$, apply Chebyshev on $[0,T]$ for a countable dense family of continuous tests at all positive rational thresholds. Each bad time set has density zero. Choose increasing cutoffs $T_j\to\infty$ so beyond $T_j$ the first $j$ bad sets together have proportion at most $2^{-j}$ in every initial interval. On $[T_j,T_{j+1})$ discard their union. At any intermediate endpoint all earlier discards are contained in that same union. The complement has density one and gives convergence for every continuous test by uniform approximation. The supremum in (1) is outside the integral. No assertion about one common good set for all starting points is needed.

Finally let $X\to Y$ be a finite translation cover of degree $d$ and suppose the base has pairwise disjoint flows for almost every pair of directions. Work with normalized areas and matched speeds. Suppose the cover satisfies the weak mixing hypothesis of PC-8860. For almost every pair both flows are weakly mixing, hence their product is ergodic. Every joining projects to area product on $Y^2$. Off a null set of branch points there are $d^2$ points of the pair fiber with conditional product measure uniform. Any lift is bounded by $d^2$ times area product on $X^2$. Its invariant density must be constant by product ergodicity, so the lift is the product. This proves (1) on the cover under the question's hypothesis. The same proof works whenever almost every pair on the cover has ergodic product. A common constant scaling of either surface's metric for area normalization only changes the common time scale in this argument.

This leaves open whether the marked metric of an arbitrary surface satisfying the hypothesis can actually be exceptional, and if so whether it fails the circle conclusion.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008860/)

[1] J. Chaika and P. Hubert, [Circle averages and disjointness in typical flat surfaces on every Teichmüller disc](https://arxiv.org/pdf/1510.05955), Theorems 1–2, Proposition 1 and §3. The almost-every-deformation result and the pair-average argument are prior work.

[2] C. Burrin and S. Fairchild, [Pairs in discrete lattice orbits with applications to Veech surfaces](https://arxiv.org/pdf/2211.14621), in particular J. Chaika's appendix on disjointness for Veech surfaces.

[3] Kerckhoff–Masur–Smillie directional unique ergodicity, also recalled in [Smillie's survey of billiard flows](https://www-fourier.univ-grenoble-alpes.fr/~lanneau/references/smillie2000.pdf) and [this account of the theorem](https://arxiv.org/abs/math/0611827).
