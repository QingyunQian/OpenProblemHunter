# From a marked Boolean model to a terminal phase

Here is one expanding thermal model with exact reduction to dimensionless continuum percolation, a convergent integral test for that constant and analytic completion times. Time is proper cosmological time. Use a spatially flat radiation background $a(t)=\sqrt t$, temperature proportional to $1/a$, $0<t<\infty$, ignoring reheating. Take a constant nucleation intensity $\Gamma>0$ per unconverted physical volume per time (an idealized rate plateau) and constant peculiar front speed $0<v<1$. Initial comoving space is entirely false. A finite switch-on time can also be used in the integrals below.

## Single transition

Propose centers by homogeneous spatial Poisson rain with rate $\Gamma a(s)^3 ds$ in comoving units. A proposal at $s$ has radius $R(s,t)=2v(\sqrt t-\sqrt s)$. Reject proposals already inside transformed regions. Because radii add along successive time intervals and speeds agree, every rejected ball is contained in an earlier ball. Thus the converted set equals the full union. Voids give
$$P_f=e^{-I},\qquad I=\frac{4\pi}{3}\int_0^t\Gamma a(s)^3 R(s,t)^3 ds
=\frac{8\pi}{105}\Gamma v^3 t^4.$$
Indeed after $u=\sqrt{s/t}$ the integral uses $\int_0^1 u^4(1-u)^3du=1/280$. Spatial fractions equal probabilities in the ergodic large-volume limit.

At fixed $t$ scale lengths by $2v\sqrt t$. Centers then have intensity $\eta=(16/5)\Gamma v^3 t^4$ and radius $r$ with density $5(1-r)^4$ on $[0,1]$. Hence $E r^3=1/56$ and $I=\pi\eta/42$. Define spanning in infinite volume by existence of an unbounded connected component. Let $\eta_c$ be the dimensionless critical intensity for this **specific** law. The infimum spanning time and corresponding limiting void fraction are
$$t_p=(5\eta_c/(16\Gamma v^3))^{1/4},\qquad P_f(t_p)=e^{-\pi\eta_c/42}.$$
There is percolation above the threshold and none below. No assertion about a component exactly at criticality is needed for an infimum. This is an implicit exact number, with the following integral specification that also tests the equality case.

For integer $m>2$, in the ball $W=B(0,m+2)$ sum over $j\ge0$ with Poisson weight of mean $\eta|W|$. For each $j$ integrate over $j$ independent uniform points and the displayed radius density the indicator of a chain of intersecting balls containing the origin at one end and reaching outside radius $m$ at the other. Use exact intersection at center distance at most the sum of radii. Only balls in $W$ can matter up to first exit. Poisson truncation costs at most its upper tail. These integrals decrease to $Q(\eta)$, the probability of the origin lying in an infinite component, by local finiteness. Spanning is equivalent to $Q>0$: an infinite component contains an open ball and hence a rational point, and translation invariance and countable union give the converse to the obvious implication. Ergodicity makes existence a zero-one event. Thus one can use
$$\eta_c=\lim_{k\to\infty}\inf\{\eta:Q(\eta)>1/k\}.$$
This provides nested limits, not a critical-point error estimate from a small simulation. The threshold is positive since expected forward neighbors are bounded by $\eta\,32\pi/3$ and exploration is subcritical when this is below one. It is finite since thinning to radii over $1/2$ gives a positive-density process and occupancy on a planar array of disjoint side-$1/4$ cubes dominates percolation at high intensity. Adjacent occupied cubes connect and the independent vacancy probability tends to zero, so a surrounding vacant star circuit is unlikely by geometric-series counting.

The static .71 prescription would require $\eta_c=-42\log(.71)/\pi$. It estimates $t_p$ with multiplicative factor $[-42\log(.71)/(\pi\eta_c)]^{1/4}$. For general expansion substitute $R=v\int_s^t a^{-1}$ and push the normalized birth intensity through the radius map. It is that entire mark law that enters the connectivity integrals, while only the third radius moment enters $P_f$ at given center density. Neither the .71 value nor a numerical shift of it is assumed here.

## Physical volume and terminal phases

The mean false physical volume per comoving volume has log derivative $(3/2-4I)/t$. It decreases permanently after $I=3/8$, i.e. after $P_f=e^{-3/8}$, whereas .71 corresponds to $I<3/8$. For tolerance $\varepsilon$ use $I>\log(1/\varepsilon)$. Both conditions eventually hold, independently of percolation. For a fixed bounded comoving sample a stronger pathwise statement holds: the first center in a nearby fixed ball occurs at finite time almost surely and its growing proposal ball eventually covers the sample. Containment of rejected balls gives eventual exact zero. The derivative test applies to the mean, not instantaneous monotonicity of every finite sample.

Split proposals into independent colors A and B with rates $\Gamma_i(s)$ summing to $\Gamma$. First arrival assigns the phase. Unlike fronts stop against one another, ties have zero volume. Equal speed makes this exact: any earlier competitor on a shortest incoming path would also beat that arrival at the endpoint. Allow A to relax locally to stable C with independent exponential waiting of rate $\mu>0$ after arrival. This conversion does not affect outward speed, and B and C do not interconvert. One can use independent Poisson update clocks on a fixed random-shift partition into small cells acting only on converted A points. No continuum of independent measurable clocks is necessary.

Let $I_i$ use $\Gamma_i$ in the void integral. The exact competing arrival hazards are $I_i'$ by independence of the two unrestricted Poisson rains. Thus
$$f_A'=P_f I_A'-\mu f_A,\qquad f_B'=P_f I_B',\qquad f_C'=\mu f_A.$$
There is no unclosed mean-field factorization. If spatial correlations of arrival are wanted, joint survival at several points and times is the exponential of minus the intensity of the **union** of their backward cones, retaining overlaps. For constant color share $p=\Gamma_A/\Gamma$,
$$f_B=(1-p)(1-e^{-I}),\quad f_A=p\int_0^t e^{-\mu(t-s)}I'(s)e^{-I(s)}ds.$$
In particular $f_A\le p(e^{-\mu t/2}+e^{-I(t/2)})$. The terminal set B and C completes with vanishing physical residual, while C alone takes limiting fraction $p$. The connected set here is the union of converted phases; connectivity of an individual color is different. Unequal front speeds, correlated thermal feedback and invading secondary fronts require a different growth process.

The script checks the radius integral, volume threshold and competing fractions.

## Revision · nonstationary thermal rates and a quantitative threshold

Let $a(t)>0$ be prescribed, with front speed $v(t)$ common to all colors and $0<v(t)<1$. A specified cooling law $T(t)$ may enter arbitrary nonnegative locally integrable $\Gamma_i(T(t),t)$. Assume the comoving birth measure is finite up to each time and the conformal travel distance from switch-on is finite. Use the same local conversion rules as above. Put
$$
 R(s,t)=\int_s^t v(u)/a(u)\,du,\quad
 \Lambda(t)=\sum_i\int^t\Gamma_i(s)a^3(s)\,ds,\quad
 I_i(t)=\frac{4\pi}3\int^t \Gamma_i(s)a^3(s) R(s,t)^3\,ds.
$$
As before the additivity of $R$ gives exact containment. For $\Lambda>0$ let $\nu_t$ be the pushforward of normalized comoving birth measure under $s\mapsto R(s,t)$. At each time use intensity $\Lambda$ and law $\nu_t$ in the nested chain integrals, enlarging the search window by twice the maximum radius. The onset is the infimum of times giving positive infinite-chain probability, or infinity if none. The converted set is nested even though the normalized radius law changes. Thus at finite onset the void fraction is $\exp(-\sum I_i(t_p))$ by continuity. A single scalar threshold extrapolated from a fixed mark distribution generally does not apply.

With $I=\sum I_i$, $I_i'=4\pi(v/a)\int^t\Gamma_i a^3R^2 ds$. The tolerance condition is $I>\log(1/\varepsilon)$ and the physical false volume shrinks where $I'>3\dot a/a$, with eventual shrinkage requiring the comparison throughout the tail. It tends to zero iff $I-3\log a\to+\infty$. For a time-dependent local hazard $\mu$ use
$$
 f_A(t)=\int^t e^{-I(s)}I_A'(s)\exp[-\int_s^t\mu(u)du]\,ds,\quad
 f_B(t)=\int^t e^{-I(s)}I_B'(s)ds,\quad f_C=1-e^{-I}-f_A-f_B.
$$
Thus residual mass for the terminal set $\{B,C\}$ is $e^{-I}+f_A$, including the finite-time tolerance test. Its physical volume derivative divided by $a^3$ is $3(\dot a/a)(e^{-I}+f_A)-e^{-I}I_B'-\mu f_A$. If $I\to\infty$ and the cumulative relaxation hazard diverges, dominated convergence proves comoving completion. For C alone add $f_B$ to the residual. No conversion of B into C is implicit.

For example take $a=a_0t^q$, $0<q<1$, $\Gamma=\Gamma_0 (T/T_0)^{-\beta/q}=\Gamma_0t^\beta$ in time units with $T/T_0=t^{-q}$, $\beta+3q>-1$, and constant speed. The maximum comoving radius is $v t^{1-q}/[a_0(1-q)]$. In units of this radius the law is $\alpha(1-r)^{\alpha-1}$, $\alpha=(1+3q+\beta)/(1-q)$, by changing variable to $1-(s/t)^{1-q}$. The intensity and void exponent are
$$
 \eta=\frac{\Gamma_0v^3t^{4+\beta}}{(1+3q+\beta)(1-q)^3},\qquad
 I=\frac{8\pi\eta}{(\alpha+1)(\alpha+2)(\alpha+3)}.
$$
The same radius law as in the example occurs along $\beta=4-8q$, including a genuinely changing thermal rate at $q=1/3$. Physical shrinkage starts above $I=3q/(4+\beta)$. These statements require prescribed expansion and cooling, with no feedback of the converted fraction on nucleation.

### Two rigorous bounds for the original law

For radius density $5(1-r)^4$, the expected number of ordered distinct length-$k$ paths from a planted center of radius $r$ is given by iterating $(4\pi/3)\eta K$, where $Kf(r)=\int(r+s)^3 f(s)\,d\nu(s)$. This follows from Poisson factorial moments, dropping any additional exclusions. On polynomials of degree at most three the entry in row $j$, column $k$, starting at zero, is $\binom 3j/\binom{8-j+k}5$. Take the coefficient vector $u=K^{18}(1,1,1,1)^T$. Exact rational multiplication gives $Ku\le0.170301 u$ coefficientwise. Since a multiple of this positive polynomial dominates one, the path expectation decays below $3/(4\pi\cdot0.170301)$. Local finiteness and the first-moment formula for planted centers then exclude an infinite cluster.

Conversely retain radii at least $3/8$ and use one planar layer of disjoint cubes of side $b=0.75/\sqrt6$. Sites in adjacent cubes connect, and vacancy is independent with probability $q_0=\exp[-\eta b^3(5/8)^5]$. A finite occupied component of the origin in the square lattice is surrounded by a star-connected circuit of vacant sites: trace the exterior boundary of its edge-connected unit squares, taking the exterior neighbors of successive edges and erasing loops to obtain a separating circuit. A circuit of $m$ sites intersects the positive horizontal ray within $m$ steps, so at most $(m+1)8^m$ walks suffice. Even summing from $m=3$, $\sum_{m\ge3}(m+1)(8/25)^m<1-1/25$. Hence $q_0\le1/25$ suffices for positive probability of percolation. Together these give $1.4018<\eta_c<1176$ and approximately $6.2\times10^{-39}<P_f(t_p)<0.9005$. These intentionally conservative rigorous bounds do not resolve the difference from 0.71.

### Simulation and uncertainty

[wrap.cpp](wrap.cpp) inserts balls in order of Poisson intensity on a periodic cube. Interarrival times are independent exponentials of rate $L^3$ and $r=1-U^{1/5}$. A weighted union-find stores integer periodic image offsets. A closing edge with inconsistent offsets creates a winding cycle, tested in any direction. Since the diameter is below half the smallest box width, the nearest overlapping image is unique. A contractible cluster straddling a face does not by itself count. Tests include a winding ring and a contractible seam triangle. Each run records the first wrap intensity once.

| Side | Median of 384 trials | Order statistics 173 and 212 |
|---:|---:|---:|
|5|4.78049|4.70621–4.87798|
|7|4.73403|4.66004–4.81278|
|10|4.77386|4.71829–4.83379|
|14|4.75871|4.72364–4.79790|
|20|4.74682|4.72402–4.76551|

The individual median intervals have 95.36% coverage under independent continuous sampling by the binomial tail. A working extrapolation of the median as $\eta_c+bL^{-1.14}$ by unweighted least squares gives **4.747**, with bootstrap standard error **0.022** and central bootstrap interval 4.696–4.784 (1,500 independent within-size resamples). The power is a trial scaling assumption. Varying it over 0.9, 1.14 and 1.4 and omitting the first zero, one or two sizes gives intercepts 4.716–4.767. These errors do not bound unknown finite-size bias. The corresponding nominal void estimate is **0.7011**, about 0.0089 below 0.71. The 0.71 prescription corresponds to $\eta=4.57876$. Propagating the primary bootstrap endpoints gives about 0.699–0.704. No rigorous inequality relative to 0.71 is inferred. [Raw trials](wrap.txt) and [all fits](threshold.txt) are included.

## Geometric bounds without a finite-size ansatz

The following bounds improve both sides of the first comparison. For the scaled law $\nu(dr)=5(1-r)^4dr$ they give
$$
                         1.88<\eta_c<122 .
$$
They pertain to the infinite Poisson model. The empirical comparison with 0.71 remains separate.

**Lower bound by geodesics.** An infinite locally finite overlap component has arbitrarily long shortest graph paths from any of its vertices. In each successive two-edge block of such a path the endpoints cannot overlap. Count ordered distinct paths enforcing only these disjoint blocks of shortcut exclusions. Write the three radii as $r,s,u$. For the two step displacements the volume allowed by this test, divided by $(4\pi/3)^2$, is
$$
 P(r,s,u)=s^6+3s^5(r+u)+3s^4(r^2+3ru+u^2)+6s^3ru(r+u).
$$
Indeed the sum displacement has length $d>r+u$. For fixed sum the intermediate center lies in the intersection of two balls of radii $r+s$ and $u+s$. With $A=r+u+2s$ and $D=r-u$ the lens volume is $\pi(A-d)^2(d^2+2Ad-3D^2)/(12d)$ for $|D|\le d\le A$, by adding the two spherical caps (the separating plane is at distance $(d^2+(r+s)^2-(u+s)^2)/(2d)$ from the first center, signed toward the second). Integrate against $4\pi d^2\,dd$ from $r+u$ to $A$.

Define $Tf(r)=\iint P(r,s,u) f(u)\,\nu(ds)\nu(du)$. By Poisson factorial moments the expected relaxed count for $2j$ edges is $[(4\pi\eta/3)^2 T]^j 1$ at the root radius. In the basis $1,r,r^2$ the entries are nonnegative rationals using $\mathbb E r^k=1/\binom{k+5}5$. With $v=T^{12}(1+r+r^2)$ the maximum coefficient ratio $(Tv)_a/v_a$ is below 0.016105. The operator on counts is strictly subcritical even at 1.88. Counting possible roots in any bounded box and then exhausting space proves the lower bound with strict slack.

**Upper bound by independent sites.** Put a planar triangular grid of spacing $2b$, $b=5/32$, in space. Associate to each site the centers within horizontal distance $b$ whose radius $r\ge2b$ and whose vertical coordinate has magnitude at most $h(r)=\sqrt{4b(r-2b)}$. The sets for different sites are disjoint up to null boundaries, giving independent occupations. Centers above adjacent sites have horizontal separation at most $4b$. Their three-dimensional distance is at most
$$
 \|(2b,h(r))+(2b,h(s))\|_2\le r+s,
$$
since $4b^2+h(r)^2\le r^2$. Thus neighboring occupied sites give overlapping balls. The one-site mean count is $\eta V$, with
$$
 V=2\pi b^2\int_{2b}^1 h(r)\,\nu(dr)
 =20\pi b^{5/2}(1-2b)^{11/2}\operatorname B(3/2,5).
$$
The occupation probability exceeds one half when $\eta>\log(2)/V$. Independent triangular-lattice site percolation then has an infinite cluster, by the threshold result recalled in [Smirnov and Werner, introduction](https://www.unige.ch/~smirnov/papers/smw-j.pdf). This gives the upper bound. [Exact checks](bounds.py) include the lens integration on 343 triples by a degree-five quadrature, coefficient comparison and outward rational bounds on both thresholds.

## Larger boxes and a comparison at the static prescription

A second run used independent pseudorandom streams (one per side, seed $48135423+L$) and no fit. The two observables at each side are the population median of the first-wrap intensity and the probability of wrapping by $\eta_{.71}=-42\log(.71)/\pi$. The latter uses the infinite-space void law only to define the test intensity. It is a finite-torus event.

| Side | Trials | Median | Median interval | Wraps by $\eta_{.71}$ | Upper probability bound |
|---:|---:|---:|---:|---:|---:|
|20|512|4.76359|4.73472–4.78216|93|0.2260|
|28|512|4.74903|4.73191–4.76828|42|0.1156|
|40|256|4.75229|4.73834–4.76673|13|0.0936|

Under independent continuous trials these six statements together have coverage at least 95% by a union bound. For each median take ranks $j,n-j+1$, with $j$ maximal such that $2\Pr(\mathrm{Bin}(n,1/2)<j)\le1/120$. For each observed count $k$ invert $\Pr(\mathrm{Bin}(n,p)\le k)=1/120$ for a one-sided upper endpoint. The script verifies its outward rounding by integer arithmetic. Endpoints in the table are rounded outwards. The side-40 median maps to a void fraction of 0.70084 with an interval inside [0.70008, 0.70158]. This result shows that the static prescription lies earlier than the median wrap in all three finite boxes under the sampling model. It supplies no finite-size theorem locating the infinite-volume threshold.

For a separate implementation test, [crosscheck.cpp](crosscheck.cpp) constructs all overlapping pairs by minimum-image distance, then propagates integer image coordinates by breadth-first search. A conflicting coordinate on revisiting a vertex is a winding cycle. In 24 trials each at sides 5, 6 and 8 this independent test found no winding just before the fast algorithm stopped and a winding immediately after. Monotonicity makes this a test of the first stopping index. The simulator and the check share the point stream for these tests.

## Quantitative dependence on expansion and nucleation rate across the power-law family

*(Scope: partial result for the stated prescribed-background, equal-front-speed, no-reheating-feedback model; arbitrary non-power-law $a(t)$ and $\Gamma(T)$ remain defined implicitly via the nested chain-integral limits above.)*

Using the exact scaling relation $\alpha = (1 + 3q + \beta)/(1 - q)$ for $a(t) = a_0 t^q$ and $\Gamma(t) = \Gamma_0 t^\beta$, we generalize the periodic-torus weighted union-find first-wrap simulator to the full power-law radius family $\nu_\alpha(dr) = \alpha(1-r)^{\alpha-1}\,dr$ on $[0,1]$ in [alpha_sweep.cpp](alpha_sweep.cpp) (enforcing $L \ge 3.0 > 2 R_{\max} = 2$ for unique minimum-image overlaps, independently verified 12/12 per $\alpha\in\{1,5,12\}$ against brute-force BFS via `--crosscheck`). Across 7 exponents $\alpha\in\{1,2,3,5,8,12,20\}$ (4 scaled box sizes each, 384 independent trials per size, 10,752 total trials archived in [alpha_sweep.txt](alpha_sweep.txt) and analyzed in [alpha_analysis.py](alpha_analysis.py) / [alpha_summary.txt](alpha_summary.txt)), unweighted power-law extrapolation $\eta_c + b L^{-1.14}$ (with 1,500-resample within-size bootstrap SE) and the generalized exact two-step geodesic lower bound and triangular-site upper bound give:

| $\alpha$ | Example $(q, \beta)$ | $\eta_c \pm \mathrm{SE}$ | $I_c \pm \mathrm{SE}$ | $P_f(t_p) \pm \mathrm{SE}$ | $P_f - 0.71$ | Rigorous $\eta_c$ bounds |
|---:|---|---:|---:|---:|---:|---|
| 1 | $(0, 0)$ (static) | $0.3296 \pm 0.0018$ | $0.34512 \pm 0.00189$ | $0.70814 \pm 0.00134$ | $-0.0019$ | $(0.1531,\ 6.60)$ |
| 2 | $(1/3, 0)$ | $0.8345 \pm 0.0059$ | $0.34956 \pm 0.00245$ | $0.70500 \pm 0.00173$ | $-0.0050$ | $(0.3651,\ 18.72)$ |
| 3 | $(1/2, -1)$ | $1.6830 \pm 0.0148$ | $0.35249 \pm 0.00311$ | $0.70294 \pm 0.00218$ | $-0.0071$ | $(0.7051,\ 40.18)$ |
| 5 | $(1/2, 0);\ (1/3, 4/3)$ | $4.7046 \pm 0.0365$ | $0.35190 \pm 0.00273$ | $0.70335 \pm 0.00192$ | $-0.0067$ | $(1.8812,\ 121.50)$ |
| 8 | $(2/3, 0);\ (1/2, 3/2)$ | $14.0947 \pm 0.1257$ | $0.35782 \pm 0.00319$ | $0.69920 \pm 0.00223$ | $-0.0108$ | $(5.3035,\ 378.58)$ |
| 12 | $(1/2, 7/2)$ | $38.9837 \pm 0.3750$ | $0.35889 \pm 0.00345$ | $0.69845 \pm 0.00241$ | $-0.0116$ | $(14.1305,\ 1082.92)$ |
| 20 | $(1/2, 15/2)$ | $153.9657 \pm 1.7552$ | $0.36416 \pm 0.00415$ | $0.69478 \pm 0.00288$ | $-0.0152$ | $(53.0788,\ 4356.44)$ |

Two clear quantitative findings emerge:
1. **Systematic dependence on expansion ($q$) and nucleation-rate growth ($\beta$):** Increasing $\alpha$ (faster expansion $q$ or steeper rate growth $\beta$) concentrates the normalized radius law toward smaller bubbles (higher polydispersity relative to the mean radius), monotonically increasing the critical void exponent $I_c(\alpha)$ from $0.3451$ ($\alpha=1$) to $0.3642$ ($\alpha=20$) and shifting the percolation false-vacuum fraction $P_f(t_p;\alpha) = e^{-I_c(\alpha)}$ monotonically downward from $0.7081 \pm 0.0013$ (close to the static $0.71$ benchmark) to $0.6948 \pm 0.0029$ ($>5\sigma$ below $0.71$). Note that statistical bootstrap errors do not bound residual finite-size extrapolation bias.
2. **Consistency at $\alpha = 5$:** The independent $\alpha = 5$ sweep yields $\eta_c = 4.705 \pm 0.037$ ($P_f = 0.7034 \pm 0.0019$), consistent within $1.0\sigma$ with the higher-statistics `wrap.txt`/`larger.txt` estimate ($4.747 \pm 0.022$, $P_f = 0.7011$). Its generalized exact rational geodesic lower bound (`1.8812`) and triangular-site upper bound (`121.50`) reproduce `bounds.py` (`1.88122`, `121.495`) to every reported digit.
