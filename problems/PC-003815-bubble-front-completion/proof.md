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
