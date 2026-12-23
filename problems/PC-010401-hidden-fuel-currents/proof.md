# Two coupled fuel cycles with an observed shared edge and exact heat filtering

## Revised result

The current count is a relative version of cycle-space reduction. The filtering machinery is established marked-chain theory. In a coupled network observing the shared edge reduces the extra real fuel count from two to one. A three-jump bridge has a nondegenerate heat distribution even after observing this edge.

### Provenance of the two ingredients

[Polettini et al., Eqs. 8–11](https://arxiv.org/abs/1602.06555) map independent microscopic cycles to physical currents and take the rank of that map. Here one restricts further to cycles invisible to R. In a cycle basis C the incremental rank is the rank of the vertical stack of RC and AC minus the rank of RC, by rank-nullity. The marked matrix kernels are the generating-matrix method of [He and Neuts, Eqs. 4 and 6–8](https://www.sciencedirect.com/science/article/pii/S0304414997001099). Products alternating within-block propagators and observed jump matrices are the likelihood recursion in [Mark and Ephraim, Eqs. 9–10 and 16–19](https://arxiv.org/abs/1107.2446), with an extra counter weight kept even on silent jumps. The following application shows what is lost by ignoring that last dependence.

### A shared-edge bridge

Use directed representatives $01,12,20,13,30$ with forward rates $2,2,2,3,2$ and all reverse rates one. Use unit temperature and edge heat equal to the log rate ratio. Fix both endpoints to 0 over duration T, with zero state-energy boundary difference. Take R to be the first coordinate and A the second and fourth coordinates. Conservation forces $j=(x+y,x,x,y,y)$. Thus the two independent fuel coordinates without observations reduce to one with R and to zero with R and the second coordinate. The two cycle heats are $\log 8,\log 12$. For measured shared current m the heat is $m\log12+x\log(2/3)$.

For the entire bridge define a row matrix L with ordinary escape diagonals. Multiply the forward rates on edges 01,12,13 by $z,u,v$ respectively and their reverse rates by the reciprocal factors. The conditional generating function is
$$
 \frac{[z^m](e^{T L(z,u,v)})_{00}}
 {[z^m](e^{T L(z,1,1)})_{00}}.
$$
This follows by the ordered jump expansion, with absolutely convergent Laurent coefficients on each finite positive torus by domination by a Poisson series. Substitution $u=8^\theta,v=12^\theta$ gives the conditional heat transform. For the finer record of exactly one forward shared jump at time s, delete both 01 jump entries while retaining the escape diagonals, giving K. Replace the numerator by $(e^{sK}2E_{01} e^{(T-s)K})_{00}$ and normalize at unit marks. On additionally conditioning on exactly three jumps the two paths are 0120 and 0130. Even the holding rates at 2 and 3 agree (both 3), so the common waiting-time integral cancels. Their probabilities are $2/5,3/5$. Hence the conditional heat variance is $6\log^2(3/2)/25$, strictly positive. One additional counter removes that uncertainty exactly. These are path-budget statements for specified thermodynamics, without a continuum constitutive claim.

Partial finite-network result with specified thermodynamic edge data and endpoints. A physical-space derivation for a driven suspension remains open.

## Revision and scope

### What the observer sees

For a block history alone a crossing current with increment $r(y,z)$ on a visible change $y\to z$ is known. It must vanish on invisible jumps and be identical on all unresolved channels with the same ordered block pair, up to any separately available endpoint contribution. This is necessary for arbitrary preparations by comparing one-jump records, and sufficient by summing along the observed path. If labels are observed, resolve by the ordered pair **and** label and allow recorded same-block events. The rank calculation below uses measured rows R only. Algebraic endpoint elimination does not turn an unknown boundary potential into an observation.

### Joint test, smoothing and prediction

Let $o$ denote an additional observed mark and $a$ the missing increment, with zero for no mark. Use a finite event alphabet, retaining events with $z\ne y$ or nonzero $(o,a)$. Form the nonnegative matrices $J^{yz}_{oa}$ of rates for precisely those events, including same-state marked events on the diagonal. For each initial block the row sums of **each** such matrix must be constant over hidden starting states for autonomous joint closure with all preparations. Equivalently use both counting fields in the test below, with distinguishable marks. Summing over $o$ alone can conceal a failure.

Let $D_y$ contain only hidden transitions within $y$ with both marks zero and the negative total escape including all marked event hazards. Write $H_y(\lambda)=D_y+\sum_{a\ne0} e^{\lambda\cdot a}J^{yy}_{0a}$, and $B^{yz}_o(\lambda)=\sum_a e^{\lambda\cdot a}J^{yz}_{oa}$ for a visible event. In the product for $Z_\lambda$ below use $H$ between recorded events and the corresponding $B_o$ at each record. This includes $y=z,o\ne0$. Normalization at zero yields the conditional transform. The older block-only formula is its no-extra-label case.

For causal generation retain the posterior row $p$ conditional on **all** events already generated. Given no joint event for $s$, normalize $p e^{sD_y}$, whose unnormalized mass is the survival probability. The joint next-event density is $p e^{sD_y}J^{yz}_{oa}\mathbf1$. After that event normalize the row before contraction with $\mathbf1$. Reusing the visible-only posterior would forget previous sampled marks. If a whole visible record has been fixed, use a backward suffix likelihood as well. Within a sojourn the suffix at time $u$ is formed with $H_y(0)$ and all remaining visible matrices. A candidate unobserved event at $u$ has conditional density proportional to the no-joint-event forward row times $J^{yy}_{0a}$ times that suffix, divided by the present conditional likelihood of the remaining record. The atom of no intervening hidden mark uses the specified visible matrix at the boundary or the final unit column. Iteration follows by disjoint first-event decomposition.

### Relation to prior reductions

Rao and Esposito give cycle-space thermodynamic reduction (8–11,36). Hillston et al. give labelled rate lumpability (Definition 7). Teza, Stella and GrandPre already treat hidden-loop fluctuations and memory (Appendix A, Fig. 3 and S22–S24). Our finite-network construction puts the observation-dependent quotient for selected budget rows, endpoint accounting and the joint marked conditional sampler together. Minimality is for real additive rows modulo available boundaries. It is not a minimal-state theorem for nonlinear predictors.

Qingyun Qian and Huai-Ming Yu

## The observation matters

Use units $k_B=1$. In an isothermal system the dimensionless environmental entropy along a trajectory is
$$
\beta Q_{\rm out}=\sum_\rho\int\beta\Delta\mu_\rho\,dN_\rho+\beta W_{\rm other}-\beta\Delta E .
$$
Here $N_\rho$ counts net fuel events with stoichiometric multiplicity, and other work includes imposed driving. With coarse internal free energies the corresponding state entropy boundary convention must also be used. Add stochastic system entropy for total entropy production. With several temperatures keep heat per reservoir before weighting. Local detailed balance supplies the signed log rate ratios for elementary channel-resolved jumps, with time reversal of odd variables when present. Do not first sum rates of chemically distinct parallel edges.

For any retained history $Y$, the criterion for deterministic path reconstruction of a budget $D$ is that the conditional law of $D$ given $Y$ is a point mass. For finite second moments the optimal squared-error deficit is exactly $E\operatorname{Var}(D\mid Y)$ by orthogonal projection. For just a mean, the conditional expectation suffices. For full fluctuations one must represent the joint conditional law, for instance with conditional kernels sampled successively given the observed history (or by smoothing given a whole recorded path). Independent white noise with a fitted variance is not in general such a representation. These statements apply to interacting and continuous-space systems on standard path spaces as well. Below are constructive tests.

## Minimal current dimension

Discretize space into physical cells and use a finite reversible-edge network of microscopic configurations, including any interactions. Each reversible pair is one oriented edge, retaining parallel edges. Let $j$ be net traversals, $B$ the head-minus-tail incidence matrix, $Rj$ the retained signed currents (for example spatial face crossings), and $Aj$ the required additive budgets. Rows may be fuel counts, affinity-weighted heat in each cell or one global cost. For a fixed protocol take constant edge weights, or partition into intervals and keep time labels. $Bj$ is the endpoint difference. If microscopic endpoints are not available, every endpoint potential used below has to be stored or conditionally reconstructed too.

The minimum number of further **real linear additive current coordinates**, allowing linear decoding and endpoint terms, is
$$
m=\operatorname{rank}\begin{pmatrix}B\\R\\A\end{pmatrix}-
\operatorname{rank}\begin{pmatrix}B\\R\end{pmatrix}
=\dim A(\ker B\cap\ker R).
$$
Indeed restricting the budget to the common kernel gives the necessity. Eliminate the existing rows and retain any basis of the remaining budget rows. This gives sufficiency including an explicit decoder by row reduction. On a connected graph closed walks span the cycle space, and negative traversal is physically available. For integer observations, a nonzero deficit implies an integer circulation invisible to $R$ with nonzero budget. Add equal traversals in both directions along connecting paths to realize it as a single closed walk. Compare with a zero-net walk. Thus no function of the **integrated** integer observations and endpoints alone could be exact in this case. For observations with chronology the conditional criterion above applies instead.

If only global heat at fixed affinities is wanted, even many hidden cycles may require only one weighted counter. To permit arbitrary affinity choices, stack all independent stoichiometric rows first. For spatially resolved heat put each reaction at its physical location and retain the corresponding local rows. The formula counts independent coordinates, not the cost of enforcing an additional spatial locality constraint on their basis. In a continuum use counting measures $dN_\rho(x,t)$ and integrate the actual affinity at the event. Projected chemical currents can be assigned as marks on visible jumps, **including zero displacement**, and summed within each volume. Transport of internal energy across its boundary must be included for a local heat balance. For time-dependent potential terms, integration by parts also gives the protocol work. In steady state the bounded total endpoint contribution vanishes per unit time, leaving the average affinity-current contraction even when the spatial flux vanishes.

## Exact dynamics and the role of memory

Let $\pi(i)$ be the retained spatial state, $a_e$ the missing mark for a directed channel, and use a row generator. Off diagonal put
$L_\lambda(i,j)=\sum_{e:i\to j}w_e\exp(\lambda\cdot a_e)$.
The diagonal retains the original escape rate with negative sign. A self-event of rate $w$ adds $w(e^{\lambda\cdot a}-1)$ on the diagonal. Let $P$ be the matrix of block indicators.

An autonomous marked jump process on the retained states works for **every** microscopic initial distribution if and only if
$$
L_\lambda P=P\bar L_\lambda
$$
for all counting fields near zero. Equivalently the block sums in each source block must agree for each destination and mark, ignoring unmarked invisible self-transitions. Differentiate the marked transition semigroup at time zero for necessity. The identity implies the corresponding exponential relation by the power series. Inserting block projections and changing counting field between time intervals gives all joint cylinder laws. Uniqueness of finite exponential sums identifies the rates. This includes silent marked jumps without changing the observed state.

When it fails, write $L_\lambda^{yz}$ for the rectangular blocks. For a visible trajectory with sojourns $s_0,\ldots,s_m$ and states $y_0,\ldots,y_m$, form
$$
Z_\lambda=\nu_{y_0}
 e^{s_0 L_\lambda^{y_0y_0}} L_\lambda^{y_0 y_1}
 e^{s_1 L_\lambda^{y_1 y_1}}\cdots
 L_\lambda^{y_{m-1} y_m} e^{s_m L_\lambda^{y_my_m}}\mathbf 1.
$$
Here $\nu_{y_0}$ is the conditional initial hidden row. $Z_\lambda/Z_0$ is the conditional moment generating function on paths of positive density, by summing hidden paths inside each sojourn. The diagonal blocks must include loss to other visible states. Applying distinct fields to different space-time bins gives the joint noise law. Propagating the hidden row, or retaining its dependence on prior sojourns, is a concrete reduced description. No assumption of fast internal equilibration enters.

## Example with a silent driven cycle

Tensor any visible suspension dynamics with an independent internal triangle on every particle. Clockwise rates $(2,4,8)$ have reverse partners $(1,2,4)$ in the same edge order. At stationarity the probabilities are $(3,2,2)/7$ and each edge carries $4/7$ clockwise. Entropy production per particle is $12\ln2/7$ per unit time. Multiplying these six rates together by any common positive speed factor scales the dissipation while leaving the full observed path law unchanged. The hidden triangle costs one added scalar for this budget.

Even fitting the mean forward and reverse activities misses the correlations. With $N$ the signed step count, $L'$ and $L''$ derivatives at zero, the stationary variance has expansion
$$
\operatorname{Var}N(t)=t\,\pi L''\mathbf1+
t^2[\pi (L')^2\mathbf1-(\pi L'\mathbf1)^2]+O(t^3).
$$
This follows by differentiating $\pi e^{tL_\lambda}\mathbf1$ twice. The second coefficient is nonzero as the check demonstrates. Independent Poisson forward and reverse counters would have zero second coefficient. Equal rates around each orientation, by contrast, pass the block test and permit exactly those counters.

## Sources

- [PC-10401](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10401)
- [Thermodynamics of active matter with internal degrees of freedom](https://www.nature.com/articles/s42005-026-02662-z)
- [Macroscopic Stochastic Thermodynamics](https://arxiv.org/abs/2307.12406)
- [Coarse-grained entropy production](https://doi.org/10.1088/1367-2630/ab29c0)

### Additional sources for the revision

[Rao and Esposito](https://arxiv.org/pdf/1709.01951) · [Hillston et al.](https://eudl.eu/doi/10.4108/icst.valuetools.2013.254408) · [Teza, Stella and GrandPre](https://arxiv.org/pdf/2512.11974v1)
