# A noise temperature derived from redistributed elastic work

**Partial result.** Yields heat other blocks without updating their element strains or imposing elastic force balance. Rapid mixing and two-mode attempts give a capped activated rate with a bounded trap prior. Neither the uncapped SGR law nor its arrest transition follows. Damping κ, exchange D, fast mixing and the attempt rule are postulates, so the scales 1/κ and √(D/κ) are inputs to the closure.

A scalar is possible in a specified fast-mixing solid. It is not implied by mechanical noise alone. Here is an explicit limit, including how to tell when it fails. It addresses the noise dynamics in [Fielding, Cates and Sollich](https://arxiv.org/abs/0812.3300) while allowing the obstruction raised by [direct stress-kick tests](https://arxiv.org/abs/1401.6340).

## A mesoscopic solid before assigning any escape law

On a finite periodic lattice each block contains $N$ shear elements and $2N$ local quadratic elastic mode coordinates. Write $Nx_i=\|z_i\|^2/2$ for the latter energy. Their amplitudes damp at rate $\kappa/2$, with an optional background pump $N\kappa x_b$. At rate $ND$ on each undirected nearest-neighbor bond, swap one random pair of modes from each endpoint (one two-component packet on each side). Mix by independent uniform orthogonal rotations within each block between events. This is an instantaneous mixing prescription, equivalently the limit of arbitrarily fast random elastic scattering at fixed $N$.

An element has strain $l$, modulus $k$, trap depth $E$ and imposed loading $\dot l=\dot\gamma$. At rate $\nu$ sample the energy in one pair of its block's freshly mixed modes. Yield if that energy exceeds $B=(E-kl^2/2)_+$. This threshold-crossing rule borrows activation energy and returns it on descent. On yielding the element resets to zero strain and redraws $E$ from a bounded prior $\rho$. The elastic work released is $U=kl^2/2$. Any separate configurational energy change is assigned to the fast bath. One can take bounded strains over a fixed time interval. The source calculation below refers to this work partition.

A fraction $\eta$ of $U$ leaves as an elastic pulse. Use a signed quadrupolar propagator $G_r$ for stress amplitudes, for example $G_r\propto\cos(4\theta)/|r|^2$ in two dimensions with its central value chosen to give zero sum. Normalize $\sum_r G_r^2=1$. Deposit energy $\eta U G_{i-j}^2$ at $i$ for an event at $j$. Equivalently add a pulse of amplitude $\sqrt{2\eta U}G_{i-j}$ in a fresh unit mode direction orthogonal to the resident vector, and mix. The complementary work dissipates. This idealizes dephased elastic radiation, with additive pulse energies. Destructive interference of coherent waves and direct static loading of the reaction coordinate are outside this model. The elastic sign pattern is in the emitted stress, while the positive heating kernel is $K=G^2$ entrywise.

## Rate and its domain

On the energy sphere the fraction in two components is the ratio of a chi-squared variable with two degrees of freedom to itself plus an independent one with $2N-2$. Thus the success probability is exactly
$$
 p_N(B)=(1-B/(Nx_i))_+^{N-1}\longrightarrow e^{-B/x_i}.
$$
Use success at zero barrier even for empty modes. For $b=B/x_i$ bounded the log is $-b+(b-b^2/2)/N+O_b(N^{-2})$. Every local trap therefore sees the same energy scale in the stated limit. Finite reservoirs have an actual cutoff. The criterion for a single Arrhenius law with a common attempt frequency is that the conditional sampled-energy survival, at fixed block state, be $e^{-B/x}$ over the probed barriers, independent of trap identity. In particular a mixture of different inverse temperatures has strictly positive second derivative of log survival with respect to barrier, equal to the variance of inverse temperature under exponential tilting. It cannot give that scalar law on an interval unless degenerate. Mixing only at the level of the mean energy is inadequate.

For $kl^2/2>E$ this law is exactly $\nu$. Continuing the exponential without clipping would instead exceed $\nu$. Bounded $E$ removes the unbounded trap tail used in the arrest argument. The closed energy equation below does not supply the missing stress transfer. In particular the signed kernel enters only through its square and cannot produce signed increments of the other strains.

## Closing the coupled dynamics

Let $f_i$ denote the normalized current distribution of $(E,l)$, $r_i=\nu e^{-B/x_i}$ and $Y_i=\int r_i f_i$. The large-$N$ equations are
$$
 \partial_t f_i+\dot\gamma_i\partial_l f_i=-r_i f_i+Y_i\rho(E)\delta(l),
$$
$$
 \dot x_i=-\kappa(x_i-x_b)+D\sum_{a\sim i}(x_a-x_i)
     +\eta\sum_j K_{i-j}\int Ur_j f_j.
$$
No unknown local noise parameter occurs in these equations. The marked yield intensity, rather than unweighted $Y$ alone, matters. Two populations with the same yield rate can differ in their strain at escape. If all marks coincide the source reduces to an activity law.

Indeed a swap changes $x_i$ by the incoming minus the outgoing packet energy divided by $N$, of conditional mean $(x_a-x_i)/N$. A release changes it by $\eta K_{i-j}U/N$. Summing over the lattice, the exchange cancels, while the total injected power per element summed over blocks is exactly the retained fraction of the yielding loss in stored shear energy. The second moment of a freshly mixed packet is $2Nx_i^2/(N+1)$. Thus the martingale quadratic variations of $x$ and of empirical averages of bounded test functions are $O(1/N)$ over bounded times with bounded energy and release marks. More explicitly, stop on a large energy box. Total energy is bounded by initial energy, pumping and the bounded mark times a Poisson count of rate at most $N\nu$ per block divided by $N$, so the stop can be removed in probability. Assume convergent initial measures and $x_i$ bounded away from zero on the interval, as for positive initial values with finite damping and exchange. On the bounded set the limiting rates are Lipschitz in $x,E,l$ and the finite-size error is uniform. In strain-transported coordinates the drift on bounded Lipschitz tests is Lipschitz in the bounded Lipschitz measure distance. A finite uniform net of such tests on the compact support, the martingale bound and Gronwall's inequality give the deterministic limit. This establishes a coupled closure. A temperature-only autonomous equation for arbitrary strain populations would discard information.

## Scales and independent checks

For a prescribed fluctuation of the released-work rate, wave vector $q$ and Laplace frequency $s$, the transfer function is
$$
 \frac{\eta\widehat K(q)}{s+\kappa+4D\sum_a\sin^2(q_a/2)}.
$$
The uniform decay time is $1/\kappa$, and the small-wave-number exchange length is $\sqrt{D/\kappa}$ in lattice units. This is the spread after deposition. The initial deposition already has the squared elastic tail, so the full response need not have a finite exponential range. In two dimensions its second moment grows logarithmically with the system size for the uncut quadrupole. In driven feedback experiments the rate response must also be included: if $J=\int Ur f$ responds by $\delta J=\chi(q,s)\delta x$, subtract $\eta\widehat K\chi$ in the denominator.

The [verifier](verify.py) uses 300,000 independent sphere samples at each size. At $B/x=1$ the measured success fraction moves from 0.42255 at $N=4$ to 0.36745 at $N=128$, versus $e^{-1}$. It also propagates a quadrupolar pulse by matrix exponential and Fourier modes, and checks a constant Poisson source in 12,000 histories at each size. For release rate per element $a$ and fixed retained work $u$, uniform initial zero and no pump, the mean is $au(1-e^{-\kappa t})/\kappa$ and variance $au^2(1-e^{-2\kappa t})/(2\kappa N)$ in a single box. At $t=2,a=0.7,u=0.6,\kappa=0.8$ the predicted scaled variance is 0.15108. At 500 packets the measured value is 0.14892. The rate, transfer and source tests are separate, so no escape temperature has been estimated from an observed flow curve.
