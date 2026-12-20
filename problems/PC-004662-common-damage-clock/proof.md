# Three shear delays and distinct onset exponents from a single multistage damage clock

Qingyun Qian and Huai-Ming Yu

## One computational material

Consider a strongly damped amorphous network of disordered, sacrificial zones sharing a simple shear strain. Use equal strain (parallel elements), neglect healing on the time scale tested, and choose units of strain, modulus and viscosity so that

$$\sigma=\dot\gamma+S\,g(\gamma),\quad g(\gamma)=\max(-1,\min(1,\gamma)).$$

Here S is the remaining fraction of load-bearing zones. The elastic law is the derivative of a quadratic energy continued linearly past unit strain in either direction. It is reversible before damage. Each lost zone removes nonnegative stored energy and the solvent dissipates $\dot\gamma^2$. Damage events are irreversible, including under load reversal.

Each zone has an integer local depth. A preparation can add stabilizing contacts by annealing at rest, one depth increment per completed preparation stage up to the chosen depth m. Upon loading, freeze formation and remove one depth increment at each local event, losing the zone at depth zero. This idealized anneal changes only the initial state, not the event kinetics. All sites start at depth m with independent unit exponential waiting exposures per increment. Their physical event rate is $(|\gamma|-1)_+^2$. The material is a coarse-grained damage model with stochastic disorder in local endurance. It does not resolve particles or predict m from a laboratory cooling rate.

Write $h(t)=\int_0^t (|\gamma|-1)_+^2\,dt$. In exposure units the number of potential events is Poisson with mean h. Equivalently draw a fixed gamma-distributed rupture exposure at each site by summing m exponentials. Then

$$S_m(h)=e^{-h}\sum_{j=0}^{m-1}h^j/j!,\qquad Q_m(q)=S_m^{-1}(q).$$

This survival law in h holds also with feedback. For finite samples S is the empirical survival function of the same thresholds. Uniform convergence of that function and strict monotonicity at positive quantiles justify the continuum limit. The equations below use no protocol-dependent re-estimation of m.

## Protocol definitions and predictions

1. Impose stress $1<s<20$ from rest. Use the first entry **after the initial rate minimum** into the permanent band $\dot\gamma\ge .95s$. This excludes the instantaneous initial rate s. For $\gamma\le1$, S stays one and the time to 1 is $\log(s/(s-1))$. After that, $x=\gamma-1$ satisfies $\dot x=s-S_m(h)>0$ and $\dot h=x^2$. The rate now increases monotonically to s. Multiplying $dx/dh$ by $3x^2$ gives

$$t_c=\log\frac{s}{s-1}+\int_0^{Q_m(.05s)}\!\!\big[3(sh-H_m(h))\big]^{-2/3}dh,\qquad
H_m(h)=\int_0^h S_m(v)dv=m-e^{-h}\sum_{j=0}^{m-1}(m-j)h^j/j!.$$

The integrand is bounded above by $[3(s-1)h]^{-2/3}$ for fixed s, providing domination also for the finite empirical version. For $s\le1$ positive the material never enters sustained flow from rest.

2. Step to $A>1$ and hold. Ignore the solvent impulse and measure time to 50% loss of the post-step elastic stress. It is $Q_m(.5)/(A-1)^2$. This is a delayed macroscopic drop for $m>1$, with maximum loss rate at exposure $m-1$ and zero initial loss rate. There is no discontinuity required.

3. Impose a symmetric triangle of amplitude A, period one, starting at zero with positive slope. At the end of each full cycle measure surviving elastic stiffness at the origin after solvent subtraction. Sustained failure means at most 5% remains, permanently. The distribution of absolute strain over one period is uniform on $[0,A]$, hence exposure per cycle is $(A-1)^3/(3A)$ and the first failing count is

$$n_f=\left\lceil 3A Q_m(.05)/(A-1)^3\right\rceil.$$

For the two strain protocols at or below unit amplitude damage never starts. A different phase of the triangle leaves whole-cycle exposure unchanged. For fixed load, increasing m increases all quantiles and the creep integrand and upper limit. The delays are thus nondecreasing, with cyclic ties possible. Increasing load decreases them.

## Why the exponents differ

Put $\epsilon=s-1$. Near zero, $h-H_m(h)=h^{m+1}/(m+1)!+O(h^{m+2})$. For $h=\epsilon^{1/m}y$, multiplying the creep time by $\epsilon^{(2m-1)/(3m)}$ leaves the limit

$$\int_0^\infty [3(y+y^{m+1}/(m+1)!)]^{-2/3}dy.$$

Indeed on the entire bounded range up to $Q_m(.05)$ the ratio $(h-H_m)/h^{m+1}$ has positive infimum by continuity at zero. The scaled integrand extended by zero is dominated by a constant times $(y+y^{m+1})^{-2/3}$, integrable for every positive integer m. The loading logarithm is lower order. This takes the population limit first. At finite size the first burst introduces another scale. The two strain exponents follow directly from their formulas. The extra inverse power for cycles comes from shrinking residence time above endurance.

## Test

The simulator generates individual event exposures for 4096 zones per sample. During creep with fixed alive fraction F and next exposure gap b, it increments $x^3$ by $3(s-F)b$ and time by the change in x divided by $s-F$. It never evaluates the continuum survival law for these paths. The step uses the actual median rupture event. The fatigue run uses midpoint integration of the triangle at 800 samples per period and counts complete periods against the ordered events. Thresholds are continuous, so ties have probability zero. Each protocol uses a fresh copy from the same preparation, with 20 independently drawn samples at each m. Also compare 1000 versus 2000 midpoint nodes for the continuum creep integral after $h=u^3$.

At stress 1.15 and strain amplitude 1.6 the entries below are continuum prediction / sample mean.

|m|creep|hold|cycles|
|---:|---:|---:|---:|
|3|9.605 / 9.607|7.428 / 7.431|140 / 140.60|
|6|11.773 / 11.785|15.750 / 15.808|234 / 235.20|
|12|14.360 / 14.358|32.412 / 32.429|405 / 405.40|

The linked output gives all three load levels and dispersions. The verifier uses a numerical regression tolerance of four sample standard errors plus .01 time units or one cycle, not a confidence statement. These are independent implementations of the population prediction and microscopic experiment within the same model. A falsification test in another material would be to measure the step survival curve, use it for H and Q without fitting the other protocols, then examine both creep and cycle delays. Healing, age-dependent endurance, heterogeneous strain or a different unloading rule can all break this collapse.

## Sources

- [PC-4662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4662)
- [Creep and initial stability](https://arxiv.org/abs/2501.17952)
- [Delayed yielding in oscillatory shear](https://doi.org/10.1103/PhysRevLett.132.168202)
- [Absorption and fatigue](https://arxiv.org/abs/2610.29615)
