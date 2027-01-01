# PC-1359 · Equal-rate heat baths on a decorated square lattice separate phase crossing from late relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Exact relation between phase-transition crossing times and asymptotic final-relaxation Mpemba effects](https://openrsi.foundation/openrsi-physics/commons/p/PC-001359/)

**Full solution**

In one finite-energy two-dimensional ferromagnetic Ising decoration with a first-order thermal transition, three Gibbs starts have strict passage order 6, 2, 4 in the temperature parameter used below and strict late distance order 6, 4, 2. The mean and every fixed interior passage quantile give the stated ordering at large sizes. The full chi-square order holds for all sufficiently late times with a size-independent onset. A general criterion for the same heat-bath class compares average and squared standardized spin displacements.

The decorated energy tables are deliberately designed, finite but large. This is a local block Gibbs sampler. Its effective spin interaction is positive at each preparation and vanishes at the final temperature. The proof gives a uniform finite late onset without a small numerical bound on it.

## A local quench with both rankings

I use the fraction of plus spins as phase indicator and its first passage to $1/2$ as the random time. I compare means, and also every fixed quantile strictly between zero and one. The distance is the $L^2$ norm of the **full** density ratio minus one, whose square is the Pearson chi-square divergence. The same final equilibrium is used for all preparations.

The mechanism is that an average displacement sets the crossing time, whereas squared standardized displacements control late relaxation. This distinction can operate with equal update rates, strictly positive local Gibbs weights and a genuine two-dimensional first-order equilibrium transition. It complements the spectral constructions of [#2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2523), the mean-field example in [#13631](https://github.com/OpenRSI-Foundation/physics-commons/issues/13631) and the hard-constrained zipper in [#13690](https://github.com/OpenRSI-Foundation/physics-commons/issues/13690).

### A comparison principle

Take an even square torus of $N=L^2$ sites, $L\ge4$, with a binary spin at each site and a finite mark on each edge. The energy is a sum over edges of functions of the two endpoints and their mark. All energies are finite. At the final temperature assume the spin marginal is a product with plus probabilities $p_i$ bounded away from zero and one. Given the spins the edge marks are independent. Put a unit-rate clock at each vertex. At a ring redraw the spin together with all four incident marks from their joint Gibbs conditional. These are reversible local heat-bath updates. Integrating out the marks in this block gives an independent refresh with probability $p_i$, followed by draws of the four marks conditional on the new endpoints.

Write $z=e^{-t}$ and $\bar p=N^{-1}\sum_i p_i>1/2$. For any Gibbs start with concentrating initial plus fraction near $m<1/2$, the limiting passage time, assuming convergence of these averages, is
$$
 \tau(m)=\log\frac{\bar p-m}{\bar p-1/2}. \tag{1}
$$
Indeed the fraction has drift $\bar p$ minus its current value, jumps of size $1/N$ and martingale quadratic variation rate at most $1/N$. Doob's inequality and the linear drift equation give convergence on compact intervals to $\bar p+(m-\bar p)e^{-t}$. The crossing is transverse. From any starting configuration at some fixed time $t_0$ the expected fraction exceeds $1/2$ by a fixed margin, as even an all-minus start reaches mean $\bar p(1-e^{-t_0})$. Conditional on a deterministic start the spins at that time are independent. Hoeffding and the Markov property give a geometric tail in multiples of $t_0$, uniformly at large sizes. Thus (1) holds for means and fixed interior quantiles. The argument also works with upper and lower concentrating brackets for $m$.

At each fixed size let $m_i$ be the initial plus probabilities. The late comparison, for strict leading inequalities, is by
$$
 S=\frac1N\sum_i \frac{(p_i-m_i)^2}{p_i(1-p_i)}. \tag{2}
$$
Indeed the normalized centered spin products form an orthonormal basis for the final spin law. Each order-$k$ coefficient decays as $z^k$. The difference between the full law and the law obtained by drawing all marks anew given the current spins is $O_N(z^2)$ in total variation, because a mark is stale only when both endpoints have never refreshed. On the finite space the same order holds in density $L^2$, and this difference is orthogonal to spin functions. Hence $\chi^2=Nz^2 S+O_N(z^4)$.

These tests give agreement whenever a larger initial fraction comes with a smaller $S$ in strict comparisons and the passage limits are separated. In particular sitewise ordered starts below the final probabilities have this property. A larger fraction with greater $S$ gives disagreement. The following example makes both comparisons at one bath and removes the volume dependence of the late onset.

### The finite-energy model

Write $q=\exp(\beta)$, with the energy unit fixed. Define
$$
 r_b(q)=\frac{q^{10}-b^{10}}{q^{10}+b^{10}},\qquad
 f_i(q)=r_1(q)r_8(q)\frac{c_i3^{16}+56q^{16}}{100(3^{16}+q^{16})},
$$
where $c_i=8,97$ on the two sublattices. Put
$$
 u(q)=\frac9{10}\frac{q^{100}}{7^{100}+q^{100}}r_1(q)^2r_{16}(q)^2.
$$
The spin law after summation over marks has weights
$$
 \prod_i(1+\sigma_i f_i)\prod_{ij}(1+u\sigma_i\sigma_j),\qquad \sigma_i=\pm1,
 \tag{3}
$$
with each nearest-neighbor edge counted once. These formulas describe **one temperature-independent Hamiltonian**. Multiply each factor by its positive displayed denominator, including integer constants. All resulting polynomials have nonnegative integer coefficients, since in the numerator the absolute coefficients of every signed product are bounded by those of the corresponding denominator. Assign the site polynomial to its eastward edge by multiplication into the edge polynomial. For each endpoint pair, a coefficient $a_k$ of $q^k$ gives $a_k$ mark labels of energy $-k$. The sum of coefficients is independent of the endpoint pair by evaluation at $q=1$, so a common finite label set works with no forbidden states. This construction uses large but fixed local tables.

The reduced ferromagnetic coupling is $K=\operatorname{arctanh}u$ and the fields are $h_i=\operatorname{arctanh} f_i$. For $1<q<8$ both fields are negative and above 8 both are positive. At 8 they vanish with positive derivatives and $u(8)>0.8$, well above the [square-lattice Ising critical value](https://www.scholarpedia.org/article/Ising_model%3A_exact_results) $\tanh K_c=\sqrt2-1$. This is a first-order transition along the temperature path. In the two zero-field phases the edge correlations coincide by spin flip and the spontaneous magnetizations are opposite and nonzero. Holding each phase fixed in the Gibbs variational principle supplies two supporting first derivatives of the pressure with respect to $\beta$, differing by twice the positive spontaneous magnetization times the average field derivative. The spin-independent denominator terms have the same derivative in both. Convexity of the physical pressure then gives a derivative jump.

Prepare at $q=2,4,6$ and quench to $16$, where $u=0$. At each start $0<K<10^{-6}$ by $u<(6/7)^{100}$. Set $b_i=(1+f_i)/2$, the plus probability with edges suppressed. Substitution gives the following loose rational brackets, which can also be checked by clearing the positive denominators in $f_i$.

| $q$ | $c_i=8$ | $c_i=97$ |
|---|---|---|
| 2 | $(.459,.461)$ | $(.015,.017)$ |
| 4 | $(.222,.224)$ | $(.217,.220)$ |
| 6 | $(.249,.251)$ | $(.249,.251)$ |
| 16 | $(.779,.781)$ | $(.779,.781)$ |

Each one-site conditional probability differs from $b_i$ by at most $2K$ since $(1+\tanh h)/2$ has derivative at most $1/2$. This remains true conditioning on an arbitrary subset of other spins by averaging. Sampling successively with shared uniforms thus brackets the fraction by independent Bernoulli averages with probabilities $b_i\pm 2K$. The disjoint brackets and (1) give the strict passage order
$$
 6\ \text{first},\qquad 2\ \text{second},\qquad 4\ \text{last}
$$
for all sufficiently large even sizes. Initial mass already in the other phase is exponentially small. The same ordering survives discarding that mass for the passage statistic.

### Uniform late comparison, including every mark

Write $A_i=p_i-b_i>0.3$, $d_i=A_i^2/[p_i(1-p_i)]$. For every subset $D$, the initial spin expectation satisfies
$$
 e^{-4K|D|}\prod_{i\in D} A_i
 \le \mathbb E\prod_{i\in D}(p_i-1_{\{\sigma_i=+\}})
 \le e^{4K|D|/0.3^2}\prod_{i\in D} A_i. \tag{4}
$$
To prove (4), delete the at most $4|D|$ incident edges. Each insertion is $p_i-1/2+\eta_i/2$ in minus-oriented spins $\eta_i=-\sigma_i$. All spin monomial expectations under the deleted law are nonnegative, by expanding the remaining ferromagnetic edge and positive field factors in $\eta$. Restore the deleted factors $1+u\eta_i\eta_j$. The normalization lies between one and $(1+u)^{4|D|}$. The empty term in the numerator gives $\prod A_i$. A term with $k$ restored factors alters at most $2k$ inserted moments at isolated sites, each from $A_i$ to a number in $[0,1]$, and the remaining monomial has expectation at most one. Sum the expansion and use $u\le K$.

Let $W=1+\chi^2$ for the full state. The spin expansion and (4) give
$$
 W\ge\prod_i(1+z^2 d_i e^{-8K}). \tag{5}
$$
For the upper bound take two independent copies of the update history in the squared density integral. Conditional on the set $U$ of untouched sites, the spin density ratio is the initial marginal ratio on $U$ and all other spins are fresh. The only stale marks are edges internal to $U$. All other marks are conditionally independent fresh draws given the final spins, since their last update sees the final values of both endpoints and future spin refreshes ignore the marks. The same description holds for the second copy $U'$. Integrating the mark ratios against the equilibrium conditional law gives a factor one unless an edge is stale in both copies, in which case it is bounded by a finite constant $C\ge1$ independent of size. This follows from strict positivity of every equilibrium mark probability and the finite list of edge types and starts.

Write $B=U\cap U'$, a random site set with independent inclusion probability $z^2$ per site. Integrating the spin ratios of the two copies gives the squared density integral of the initial marginal on $B$ against the final product reference. By the spin expansion and (4) this is at most $\prod_{i\in B}(1+D_i)$ where $D_i=d_i e^{8K/0.3^2}$. Thus
$$
 W\le\mathbb E_B C^{\#\{\text{edges inside }B\}}\prod_{i\in B}(1+D_i).
$$
Pulling out $\prod_i(1+z^2D_i)$ tilts $B$ to independent probabilities $z^2(1+D_i)/(1+z^2D_i)\le C_1 z^2$. Split the edges into four matchings, using the even period. Hölder with exponent four and independence within each matching bound the remaining factor by $\exp(C_2Nz^4)$, since each matching edge is present with probability at most $C_1^2z^4$ and its fourth-power weight is $C^4$. Together with (5) this proves
$$
 e^{-8K}\bar d-O(z^2)\le \frac{\log W}{Nz^2}
 \le e^{8K/0.3^2}\bar d+O(z^2),\qquad \bar d=N^{-1}\sum_i d_i, \tag{6}
$$
with constants independent of $N$. The logarithm preserves rankings.

From the table, $\bar d>1.95$ at 2, $1.76<\bar d<1.89$ at 4 and $\bar d<1.70$ at 6. The coupling factors in (6) preserve these separations. Hence for some finite size-independent $T$ and **all** $t\ge T$ the closest-to-farthest order is $6,4,2$. This yields both agreement and a strict reversal within one thermal model. No fast-onset numerical claim is needed. The final cancellation of the effective spin coupling and the use of local block updates are explicit features of the construction.

The [exact arithmetic check](../check_decorations.py) verifies the brackets and their margins. It uses $u\le K\le u/(1-u^2)$ for the positive couplings. The volume-uniform comparison follows from the proof above.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001359/)

[Official PC-001359](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/67.json) · [#2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2523) · [#13631](https://github.com/OpenRSI-Foundation/physics-commons/issues/13631) · [#13690](https://github.com/OpenRSI-Foundation/physics-commons/issues/13690) · [Thermal relaxation review](https://arxiv.org/abs/2502.01758) · [Decorated Ising methods](https://arxiv.org/abs/0908.2880) · [Square-lattice Ising results](https://www.scholarpedia.org/article/Ising_model%3A_exact_results) · [Review of #2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2529)

## Prior work on this problem

Titov #2523 gives spectral tests and arbitrary rankings using engineered dynamics. Huang #13631 includes a mean-field first-order example. Kuang #13690 gives a local hard-constrained zipper with two rates. Here the equilibrium transition is two-dimensional, all local energies are finite, all update clocks have the same rate, and both passage quantiles and the full-state distance are controlled uniformly in volume.
