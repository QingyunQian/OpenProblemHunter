# Relaxation sensitivities in a specified stochastic mosaic model

Partial model calculation for uniform spontaneous seeding, permanent facilitation and a fixed positive edge law. The physical inputs have not been determined independently in a glass former.

## Revision and scope

### Passage-shape contribution

For a smooth coupling $D_j(x)$ of dimensionless passage histories across a cooling parameter, set $U=\sum_{D_j<y}\partial_x D_j$. Assume no atoms at $y$ and an integrable local majorant for these derivatives. At fixed $y$, the pathwise derivative of $V$ is $-U$. Differentiating the implicit persistence level as below gives
$$
(\log\tau)'=w A'+(1-w)P'+\frac{\mathbb E[WU]}{\mathbb E[WyM]}.
$$
The sign agrees with slower passage increasing the time. For a common dilation $D_j'=cD_j$, $U=c(yM-V)$ and the correction equals $c(1-w)$ as required. If whole histories instead have a differentiable density with score $S$, keep distances fixed under integration and use $\mathbb E[WS]/(\rho\,\mathbb E[WyM])$ in place of the pathwise correction. These representations are alternatives. Changes in graph topology or seeding rules need separate treatment.

Aizenman and Jung (1.12–1.13, Section 3.2) give the backward-cluster survival identity and spontaneous-rate derivative. Fibich and Gibori (Sections 2–3,8) supply the irreversible additive adoption model and time rescaling. We use reverse first-passage histories with the implicit relaxation crossing, taking the ratio of two survival-weighted averages at that crossing and splitting the cooling slope. The numerical glassite interpretation is conditional on independent physical inputs which the simulations do not supply.

Qingyun Qian and Huai-Ming Yu

## A dynamical closure

Mark loss of overlap with the initial configuration of each mosaic cell, of physical side $\ell(T)$ given by a static point-to-set measurement. Study one relaxation interval, with the mark absorbing. This is a model of persistence, not a reversible microscopic process. Time is in common attempt units. Each unmarked cell nucleates a new mark at rate $a=e^{-A}$ with $A=\Delta\ell^\psi/T$. Every marked j opens an additional transition channel at still unmarked i with rate $p K_{ji}$, $p=e^{-P}$, $P=C(T)/T$. Here C is the residual barrier for transferring mobility, not necessarily a fixed fraction of the static barrier. The facilitated hazard is summed over **actual** marked sites. In particular the instantaneous effective barrier of an intact cell is

$$B_i(t)=\Delta\ell^\psi-T\log\left(1+e^{A-P}\sum_{j\ {\rm marked}}K_{ji}\right).$$

No density of seeds or externally prescribed heterogeneous length is used to close it. A negative effective barrier here only expresses a total rate above one in a multichannel clock model. In two dimensions at separation r in cell units take

$$K=\mathbf1_{r=1}+\eta\,\mathbf1_{0<r\le R}[\cos(4\theta)/r^2]^2.$$

The first channel changes a shared boundary. The second is a variance approximation for elastic assistance. A shear transformation produces a signed quadrupolar perturbation, with the leading even enhancement of a rate under random signs quadratic in the perturbation (expand the average of two opposite exponential tilts). We retain that shape with a finite cutoff and absorb its coefficient into $\eta$. This is an explicit constitutive choice, ignoring correlated signs and stabilization by coherent stress. The time unit of a channel is fixed in cell coordinates. Changes of cell number, interaction shape or coupling strength during cooling would need extra terms.

## Exact solution by reverse propagation

Consider any finite directed network. Sample independent exponential edge delays $D_e$ of rates $K_e$, absent edges infinite, and denote shortest directed passage times into the target by $D_j$, including zero from itself. Independently draw unit exponential seeds $E_j$. The target marks at

$$\min_j [e^A E_j+e^P D_j].$$

To prove this, open each outgoing edge clock at first marking and always take the earliest pending event. The exponential clocks have exactly the required conditional rates. A later proposed seed at an already marked cell cannot improve on the path from its earlier activation. Induction on event order gives the minimum, accounting for overlap, repeated paths and multiple sources without independent-domain counting.

Set $y=t e^{-P}$, $\rho=e^{P-A}$, $V(y)=\sum_j(y-D_j)_+$ and $M(y)=\#\{D_j<y\}$. Then persistence is

$$Q(t)=\mathbb E[\exp(-\rho V(y))].$$

Conditional on the graph delays this is simply survival of every independent seed up to its allowed deadline. One can sample V from growth initiated only at the target on the reversed graph with seeds disabled. The formula averages exponentials, **not** the exponential of a mean growth volume. A uniform random target can also be included. Because the target itself is eligible, Q decreases strictly from 1 to 0. The time $\tau$ at $Q=e^{-1}$ is at most $e^A$, strictly smaller with any positive incoming rate.

## Separate controls

At that solution define $W=\exp(-\rho V)$ and

$$w=\frac{\mathbb E[WV]}{\mathbb E[W y M]}.$$

With fixed dimensionless edge law the exact sensitivities are

$$\partial_A\log\tau=w,\qquad \partial_P\log\tau=1-w.$$

Indeed $d(\rho V)=\rho[V(dP-dA)+My(d\log\tau-dP)]$. Average after multiplying by W and set to zero. The finite graph and continuous positive edge delays allow differentiation, with no positive-time atoms of finite distances. Since $0<V\le yM$, the two coefficients are nonnegative and sum to one. For a cooling coordinate x, activation dominates the slope precisely when $wA'>(1-w)P'$. A high fraction of cells reached via neighbors alone does not imply propagation dominates the slowdown.

For example on a front with deterministic volume $M(y)\propto y^{d/z}$ over the entire relevant interval the ratio reduces to $z/(z+d)$ by integrating M. This is a benchmark, not a substitution made in the simulation. The distribution of growth can matter as much as its mean. If the shape of the passage law itself changes with x, couple distances at neighboring x by common random variables. For differentiable path lengths the additional contribution is $\mathbb E[W\sum_{D_j<y}\partial_xD_j]/\mathbb E[WyM]$, obtained by the same differentiation under integrable derivatives. This matters when the propagation exponent changes substantially.

There is an identifiability obstruction. At any specified finite P and positive observed time, Q increases strictly and continuously from 0 to 1 as A ranges from negative to positive infinity. There is exactly one matching A for each P. Near any interior physical pair this gives a curve of indistinguishable fits. Thus a bulk relaxation curve alone cannot decide the relative roles. With a separately measured growth law in physical time one can instead solve the scalar survival equation for the seed rate and compare it to pinned-boundary activation. One concrete protocol is to measure first arrivals around individual seeded rearrangements with unrelated nucleations suppressed, collect the full volume versus time per trial, and test the inferred rate against a direct measurement on isolated cells. The published swap-slab simulations find strongly changing spreading exponents, so transfer of a fixed-shape passage law to those liquids without this test would be unsafe.

## Computational determination

Choose $x=1/T$ in reduced units, $\ell=x$, $\psi=1$, $\Delta=2$ and $C=\ell$. Thus both bare mechanisms have increasing barriers, $A=2x^2$ and $P=x^2$. This choice imposes neither their bulk weights nor which one dominates. Use a periodic square of side 32 cells, $R=2.25$ and $\eta=.6$. The simulation uses 440 reverse growth histories, a horizon of 8 in propagation units checked to bracket every root, and bisection on the empirical persistence. At each x, 256 independent forward realizations then start with exponential seeds everywhere and propagate actual first arrivals. The target forward unmarked fraction is .36788. The standard error below is across forward realizations only.

|x|log time|w|activation share $2w/(1+w)$|forward mean ± SE|
|---:|---:|---:|---:|---:|
|1|.458|.406|.578|.371 ± .002|
|1.5|2.182|.351|.520|.372 ± .003|
|2|4.512|.317|.482|.367 ± .007|
|2.5|7.457|.306|.468|.398 ± .015|

Equal increments in inverse temperature give successively larger log-time increments of 1.723, 2.330 and 2.946. The cold forward discrepancy is about two forward standard errors, with additional uncertainty from sampling the reverse experiment. Finite differences in A check the analytical w to .001 on the same reverse histories. With both facilitation mechanisms disabled (all K zero), log times would be 2, 4.5, 8, 12.5.

To allocate a finite log-time increase without assigning interaction terms to whichever variable changes last, split the path into steps of .125 in $x^2$ and average the increments for the two orders of changing A and P within each step. The paired increments telescope exactly to the observed change, and as the mesh vanishes they integrate the two sensitivity terms. For $x^2$ from 1 to 2.5 the activation and propagation contributions are 1.121 and .939. From 2.5 to 6.25 they are 2.378 and 2.561. Repeating the cold calculation on side 48 gives 2.338 and 2.581, without elastic assistance 2.428 and 2.536, and at cutoff 3.25 gives 2.367 and 2.566. These checks use 150 growth trials each. Removing elastic assistance raises the cold endpoint log time from 7.457 to 7.931. The result supports comparable contributions in this model rather than a large dominance margin. How a particular liquid partitions its slowdown still needs independent, temperature-resolved growth and activation measurements.

## Sources

- [PC-2604](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2604)
- [Biroli and Bouchaud, RFOT and facilitation](https://arxiv.org/abs/2208.05866)
- [Ozawa and Biroli, elastic facilitation](https://arxiv.org/abs/2209.08861)
- [Herrero and Berthier, direct propagation measurements](https://arxiv.org/html/2310.16935v2)
- [Scalliet, Guiselin and Berthier, relaxation in swap-equilibrated liquids](https://arxiv.org/abs/2207.00491)
- [Nucleation and growth context](https://pmc.ncbi.nlm.nih.gov/articles/PMC5448886/)

### Additional sources for the revision

[Aizenman and Jung](https://alea.impa.br/articles/v3/03-12.pdf) · [Fibich and Gibori](https://www.math.tau.ac.il/~fibich/Manuscripts/ABM_OR10.pdf)
