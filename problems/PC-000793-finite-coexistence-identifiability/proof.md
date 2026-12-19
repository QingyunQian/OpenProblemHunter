# An identifiability obstruction for finite physiological records

Use the thermodynamic meaning of coexistence: distinct fluid densities at the same intensive controls in the bulk limit, with coexistence between them at intermediate conserved density. There is no universally unique discriminator over the alternatives in the question without constraints on template extent or the thermodynamic continuation. This holds even with noise-free trajectories, known intensive forcing histories and unlimited replicates at the accessible sizes.

## Exact pair of models

Take any finite maximum linear observation size $L_*$, including the largest available cell. Use cubic boxes up to that size with open walls. As an effective fluid use a nearest-neighbor lattice gas with spins $s_i=2n_i-1$ and energy
$$-J\sum_{\langle i,j\rangle}s_i s_j-h\sum_i s_i,\qquad J>0.$$
The two components occupy the sites without vacancies, and signs are composition labels. Particles exchange locally. One may use boundary exchange with a reservoir for chemical-potential tests, or conserve the total composition. There is no crystalline positional order parameter. The density scale and common background can be chosen to put the probed range at the physiological values. No high-expression extrapolation is part of the data.

In A the contacts extend over the whole sample. At sufficiently low positive temperature and $h=0$ there are two phases. For instance with plus boundary an enclosing broken-bond surface of area $a$ surrounding a negative origin costs $2Ja$ under a flip of its interior. The number of possible exterior contours grows at most exponentially times a polynomial in $a$: use dual plaquettes with bounded adjacency and a spanning-tree walk from a plaquette on a ray at distance at most order $a$. Resolve contacts consistently and flip the whole enclosed volume including internal islands. Thus the probability of a negative origin is bounded by a convergent sum tending to zero at low temperature. Minus boundary gives the opposite density. This is the standard Peierls lattice-gas coexistence argument. Equivalently the pressure has different one-sided field derivatives.

In B all cooperative interactions are mediated by independent finite scaffold domains of side $D>L_*$. The same nearest-neighbor affinity holds within a domain and zero affinity across its boundary. Molecules may diffuse across boundaries; only the cooperative affinity stops. Use a regular array anchored at the sample corner and truncate at sample walls. This is a fixed material once $D$ is chosen. In a large box the pressure per site is $T D^{-3}\log Z_D(h)$ up to vanishing boundary corrections. It is analytic at every real field for positive temperature. The domains are statistically independent at fixed field. The susceptibility is positive and finite, and the Legendre transform has no coexistence interval. This is finite cooperative binding, potentially extremely sharp. The scaffold can have identical visible markers in A where contact energies continue across domains. Both architectures can be invisible to the available probes.

Every accessible box lies within the first domain. The two finite Hamiltonians agree configuration by configuration, including their local energy changes. Assign the same rates to the same allowed moves there, for instance detailed-balance exchanges with identical symmetric prefactors. Label dynamics and photophysical measurement kernels can be identical. So can added local driving or tracer perturbations acting within the accessible boxes. Starting with the same law gives identical path measures under arbitrary sequences of these controls, including feedback based on past observations. Thus **every** statistic of those records has the same distribution. With equal prior odds the best classification error is one half. This includes apparent density buffering, bimodality, capillary fits, exchange times and all finite-size comparisons available in that range. One counterexample in the passive subclass already refutes a universal criterion in a larger driven class.

## How additional information changes the answer

For independent domains with known maximum volume $v_*$ in site units and field coupled to the spin, the equilibrium response of mean spin obeys
$$\partial_h\langle\bar s\rangle=\frac{\mathrm{Var}(\sum s_i)}{TV}
\le v_*/T.$$
Sum the individual variance bounds $v_i^2$ and use $\sum v_i=V$. A symmetric coexistence mixture with separated typical means $\pm m$ has variance of total spin of order $m^2V^2$ and violates this bound for sufficiently large $V$. Requires equilibrium reservoir exchange and sampling both phases. This is a quantitative rejection test for a bounded class, not proof against arbitrary correlated templates or active feedback. Independent evidence fixing interaction range **and its continuation across template boundaries**, or observations beyond the largest possible cooperative unit, can remove the ambiguity. If phase separation is instead defined as a finite operational signature, that signature cannot also uniquely certify the bulk property in this class.

## A finite test and its domain of validity

As in [Yang and Lee (1952)](https://doi.org/10.1103/PhysRev.87.404), singular behavior in the bulk must be distinguished from the finite system. Here at positive temperature a finite partition function is a finite sum of positive analytic terms on the real field axis, so its log is locally analytic. The example above uses something stronger than analyticity yet narrower in scope. On every available box the two models are literally the same process. Their continuations differ outside the observed range. Analyticity alone would not imply indistinguishability for two distinct finite Hamiltonians.

Let $X=\bar s\in[-1,1]$ and assume equilibrium exchange with a reservoir, including visits to both phases. Suppose two exhaustive classes have probabilities $w,1-w$ and conditional means separated by at least $2m$. The law of total variance gives $\operatorname{Var}(X)\ge 4w(1-w)m^2$. To separate this lower bound from the independent-domain upper bound it suffices that
$$
 V>\frac{v_*}{4w(1-w)m^2}.
$$
At equal weights this is $V>v_*/m^2$. Because $m\le1$, this criterion requires sizes beyond the largest cooperative domain, precisely the extra information excluded in the negative example. A conserved composition in a closed box, single-phase sampling, active feedback or unrestricted interdomain correlations invalidate this comparison.

There is also a finite-replicate certificate. Use $2n$ independent equilibrium records and $Y_j=(X_{2j}-X_{2j-1})^2/2$. These are in $[0,2]$ with expectation $\operatorname{Var}(X)$. With $\bar Y$ their mean, reject the bounded independent-domain model if
$$
 \bar Y>v_*/V+\sqrt{2\log(1/\delta)/n}.
$$
Hoeffding gives type-I probability at most $\delta$. For positive gap $g=4w(1-w)m^2-v_*/V$ the choice $n>8\log(1/\delta)/g^2$ also bounds type-II probability by $\delta$ under the separated alternative. The paired records must be independent draws, not successive images of an unequilibrated trajectory. This is a rejection test for the specified class and does not give a universal intracellular diagnostic.
