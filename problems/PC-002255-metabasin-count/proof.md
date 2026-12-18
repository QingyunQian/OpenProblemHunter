# Counting kinetically certified groups by independent equilibrium collisions

Here is a finite-system operational answer. The entropy convention is Rényi order two on **groups**. The population measure is the specified metastable liquid equilibrium, not uniform on quenches. No extrapolation to a unique temperature-independent tiling or thermodynamic state count is needed.

## System and convention

For definiteness one can take a three-dimensional periodic binary 80:20 Kob–Andersen type liquid at reduced density 1.2, with the AA, AB, BB parameters $(\epsilon,\sigma)=(1,1),(1.5,.8),(.5,.88)$ in the pair potential $4\epsilon[(\sigma/r)^{12}-(\sigma/r)^6]$. To specify a smooth variant use the sum over periodic images (absolute convergence, smooth off collisions), quotient translations and permutations within species and minimize by steepest descent. The method takes the equilibrated liquid branch as input as in the question. Fix its definition before sampling, e.g. condition on a specified low-crystallinity region with reflecting boundary, and run reversible overdamped Langevin dynamics there in fixed time units. Quench with the physical potential. Alternatively supply any particular smooth glass former, liquid ensemble and stationary trajectory dynamics.

Use distinct quench minima up to the specified symmetry, with deterministic tie breaking. Assume almost sure quench labels in a countable set (isolated basins suffice). Fix a time $\tau$, an observation mesh $\Delta$ dividing it, integer $k\ge 2$, mixing tolerance $\eta$ and exit tolerance $\epsilon$, say $.1,.05$ respectively with $k=20$. All exits below refer to the mesh. There is no substitution of a Markov chain on minima for the microscopic dynamics.

## Grouping

Use independent discovery snapshots to freeze a finite dictionary $D$ of minima. For each candidate nonempty $G\subset D$, each $i\in G$, start independent trajectories from the equilibrium distribution **conditioned on quenching to $i$**. Rejection sampling from fresh equilibria is sufficient. Let $s_i(u)$ be probability of staying in $G$ through time $u$ and $v_i$ the distribution of the quench label at $\tau$ conditional on survival. Accept $G$ only if
$$\min_{i\in G}s_i(k\tau)\ge 1-\epsilon,\qquad
\max_{i,j\in G}\|v_i-v_j\|_{\rm TV}\le\eta.$$
An unknown label on a path counts as departure. The first inequality gives conditional mean first exit at least $(1-\epsilon)k\tau$ from every entrance ensemble used here. The second bounds distance to any mixture of the surviving rows, in particular the survivor ensemble from equilibrium within $G$. More explicitly that survivor ensemble is within $\epsilon$ of equilibrium conditional on $G$ at time zero. Its unnormalized terminal measure is dominated by the equilibrium restriction by stationarity, and has lost at most an $\epsilon$ fraction. Hence each starting label reaches that restricted equilibrium in label TV within $\eta+\epsilon$. This is a test of exchange at the stated resolution, not of mixing hidden coordinates for arbitrary microscopic starts.

Select a disjoint family maximizing covered discovery frequency, then minimizing number of groups, then lexicographically by dictionary indices. Exhaustive finite search suffices. Leave the residue unresolved. At a longer $\tau$ both tests are redone. Faster exchange may merge groups, faster leakage may eliminate them. Nested partitions are not assumed.

For finite training samples from each conditional start estimate survival at both horizons and every joint probability of survival to $\tau$ and terminal label in $A\subseteq G$. For $M$ total scalar tests, take simultaneous Hoeffding radii $\sqrt{\log(2M/\delta)/(2N_i)}$ on the corresponding row. Divide joint intervals by positive survival intervals with outward endpoints clipped to $[0,1]$. Require the lower long-survival bound and the **upper** TV bound (maximum over events of upper minus lower across ordered row pairs) to pass. Zero denominator lower bound precludes certification. This controls adaptive group choice with failure probability at most $\delta$, conditional on discovery. Strictly feasible groups pass with growing samples for fixed dictionary. Splitting data prevents grouping on flattering test counts.

## Population and uncertainty

Freeze the family. In $N$ independent fresh equilibrium pairs record indicators for both labels in the same certified group, and separately for the first label unassigned. Their expectations are $C=\sum_G p_G^2$ and $u=1-\sum_G p_G$. No quench of a thermally rare state receives extra weight. At confidence $1-\alpha$ use empirical means with simultaneous radius $\sqrt{\log(4/\alpha)/(2N)}$ clipped to give $[C_-,C_+]$, $[u_-,u_+]$. The conditional effective multiplicity on covered mass is $(1-u)^2/C$. For **any** completion partitioning the residue without changing certified groups the total multiplicity is bounded by
$$\frac1{\min(1,C_++u_+^2)}\le N_{\rm eff}\le 1/C_-.$$
Indeed the uncounted collision probability is between zero and $u^2$. Take natural logs for entropy. Use infinity when the denominator lower bound vanishes, and abstain from a conditional estimate for zero covered mass. Plug-in estimates are consistent for the frozen covered family, not unbiased after reciprocation. The total bracket is informative when $u_+^2$ and collision uncertainty are small relative to $C$. If $g$ equally weighted groups exhaust the measure then $C=1/g$ and the entropy is exactly $\log g$. Neither a hidden support-size bound nor an unverifiable tail model is necessary.

The two error budgets add. Independent equilibrium draws are an input cost. Correlated frames must not be assigned an iid sample count. The method may be exponentially expensive and can report that no separation or count is resolved. These outcomes distinguish a failure to establish a metabasin scale from an apparent small entropy.

## Regression

Use two pairs of labels, uniform refresh within a pair and a switch of pairs with probability $1/1000$ per step. Direct matrix propagation checks the groups at unit lag and horizon 20. A separate unequal-weight example checks the residual bracket.
