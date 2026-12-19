# A passive two-dimensional code with asymptotically full bath coverage

**Partial result.** Consider the unperturbed toric code with unit hopping everywhere and ordinary pair rates in the bulk. In collars of width O(L^(3/4)) multiply both pair rates by λ_L. Even strictly positive λ_L = L^(−13/4) permits a storage time of order L^(3/2)/log L with vanishing infidelity. The static band stability statement is separate.

First take zero pair rates on the collars.  The Hamiltonian is translation invariant; the bath has narrow collars in which both anyon types can hop but cannot be born in pairs. The fraction of edges lacking ordinary pair coupling tends to **zero**. All nonzero rates are independent of size. The argument below extends to vanishing positive collar rates. It gives no robustness to an arbitrary fixed filling rate.

## Hamiltonian and thermalization

Take the square toric code on the $L$-torus, with energy one per violated check. Encode a qubit in the ground space, fixing the extra logical qubit if desired. The gap is two. This commuting projector code satisfies the hypotheses of the Bravyi–Hastings–Michalakis stability theorem: local checks commute, contractible-region Pauli centralizers are locally generated stabilizers with a bounded enlargement, and distance grows as $L$. Hence arbitrary sufficiently small local perturbations in the theorem's bounded local-strength class preserve a size-independent gap above the lowest band with splitting tending to zero.

On each of the star and face graphs take coordinates $0,\ldots,L-1$ and $w=\lceil L^{3/4}\rceil$. For sufficiently large $L$ the interior square consists of coordinates in $[2w,L-1-2w]$ in both directions. On every edge couple the corresponding Pauli (Z on primal, X on dual) projected onto unequal adjacent defect occupations. This self-adjoint coupling commutes with energy and swaps defects at rate one. For edges internal to the square include also the equal-occupation Pauli coupling. Its energy resolution gives rates $e^{-2\beta}$ for 00 to 11 and one in reverse. Include local check dephasing. Thus these are bounded support equilibrium Davies jumps obeying detailed balance. A fraction $1-O(w/L)$ of edges support all three frequencies, so there are order $L^2$ places for thermal errors. Even across the collars the hopping rate remains one.

The dynamics thermalizes. Nearest-neighbor swaps realize any permutation of each syndrome, and a single internal edge suffices to add or remove pairs. Winding errors arise by creating one pair and routing one defect around a handle, avoiding the other, before fusion. The two species implement both logical Pauli pairs. Consequently the commutant of checks and jumps is scalar: in each syndrome sector transport by jumps identifies it with the vacuum block which commutes with the entire logical Pauli algebra. Detailed balance with faithful Gibbs state and the dissipation identity exclude other stationary or peripheral observables. In detail, for an imaginary-frequency eigenobservable the Gibbs trace of the generator product identity gives a sum of nonnegative mean squares of commutators with jumps equal to zero. The observable must therefore lie in this same scalar commutant.

## A growing window despite extensive nucleation

From the ground space trajectories are Pauli histories on every logical input. Add independent Poisson transposition clocks of rate one even for equal incident values, interpreting an occupied-occupied exchange as swapping fictitious labels with two cancelling Pauli segments. This does not change the physical process. A label born inside the square performs continuous-time nearest-neighbor simple random walk up to its removal. Its motion can be continued as a free stirring label after death for an upper bound. Other births and annihilations do not increase the escape probability.

Use the enlarged square $[w,L-1-w]^2$. Starting anywhere in the interior, leaving requires coordinate displacement at least $w$ in a lifted walk. For one signed coordinate $X$,
$$\exp\{u(X_t-X_0)-2t(\cosh u-1)\}$$
is a martingale. For $t=w^2/(128\log L)$ and $u=w/(4t)\le1$ eventually, the probability of exiting by time $t$ is bounded by $4\exp(-w^2/(8t))=4L^{-16}$ by the maximal inequality in both signs and coordinates. This bound is conditional at birth. The expected number of labels born by $t$ across both species is at most $8L^2t$. Union bounding at successive birth times gives probability at most $32L^2tL^{-16}$ that **any** label ever exits by $t$. No low-density approximation enters.

On the complement event every error segment can be represented inside the respective enlarged squares. At readout pair the measured syndromes arbitrarily by paths inside those squares. The residual cycles are contractible and hence stabilizers. This single final operation has entanglement fidelity at least $1-32L^{-14}t$ uniformly through the window. In particular the lifetime diverges at any fixed positive temperature under the specified local bath. One can replace $w$ by any $o(L)$ width growing faster than $\log L$, with the same proof. Constant-width collars are not covered.

The two requirements are separate. The thermal statement concerns the specified unperturbed Hamiltonian and bath, the spectral one the static perturbation class. This construction does not require survival under perturbed thermal dynamics, uniformly positive energy-changing coupling everywhere, or a size-independent bath *pattern*. Those stronger versions remain open here.

## Check

The script checks the collar arithmetic and exponential margin.

## Positive collar rates and their budget

Write $b=e^{-2\beta}$. On every edge outside the internal square restore the two missing transitions with rates $\lambda_L b$ and $\lambda_L$. This respects detailed balance with the same Gibbs state. The number of exceptional edges on both graphs is
$$ M=4[L^2-(L-4w)(L-4w-1)]\le 36Lw .$$
Use a Poisson proposal of rate $\lambda_L$ there, accepting annihilation on 11, birth with probability $b$ on 00 and doing nothing otherwise. Coupling to the original process until the first such proposal yields
$$
 1-F_e(t)\le 32L^{-14}t+1-e^{-M\lambda_Lt}
 \le 32L^{-14}t+36Lw\lambda_L t,
 \qquad t\le w^2/(128\log L).
$$
The first term uses the maximal escape estimate through the end of the window with the birth count up to $t$. Unobserved state-dependent waiting factors are scalar on each syndrome block and do not reveal the logical input. Thus the comparison is valid for the recovered entanglement fidelity. More generally one can replace $M\lambda_L$ by a sum of exceptional proposal rates. For $w=\lceil L^{3/4}\rceil$ and $\lambda_L=L^{-13/4}$ the second term is $O(1/\log L)$. All rates are now positive at each size. This bound is sufficient only, with no threshold claim for larger rates.

## Extensive thermal activity

Removing every pair source would leave an initially empty defect gas empty forever, with no primitive dynamics. Here even the zero-collar-rate version has order $L^2$ ordinary sources. More strongly, for every $t_L\to\infty$ its defect fraction converges in probability to $p=(1+e^\beta)^{-1}$ for each species. The following short proof includes the positive-rate case.

Let $D(t)$ be the syndrome law's relative entropy to the unconstrained Bernoulli product law at density $p$ on one graph. It starts at $O_\beta(L^2)$ and decreases by the sum of reversible edge productions. Tile the ordinary square by disjoint fixed $k$ by $k$ blocks. The chain rule, conditioning each block on all other sites, bounds $D(t)$ above by the sum of these expected conditional divergences and $O_\beta(Lw+kL)$ for uncovered sites. Each block's conditioned parity is fixed. The product measure assigns it probability at least $p$, costing at most $-\log p$ per block. Within the parity sector the internal chain is finite and irreducible by swaps and one pair source. Its divergence is bounded by a finite constant times internal entropy production. Indeed for a relative density $f$, entropy is bounded by variance, variance by the Dirichlet form divided by the gap, and the form by $\max f$ times the production using the slope of $\log$. The maximum is bounded by the reciprocal smallest sector probability. Internal productions average to the corresponding global terms. This gives
$$ D(t)\le (-\log p)L^2/k^2+O_\beta(Lw+kL)+C_{k,\beta}[-D'(t)]. $$
Average over $[0,t_L]$, use monotonicity, divide by $L^2$ and take $L\to\infty$ before $k\to\infty$. Thus $D(t_L)=o(L^2)$. A fixed density deviation has product probability at most $2\exp(-cL^2)$, so its actual probability vanishes by binary relative entropy. In particular this holds at diverging times inside the storage window. This density argument is shared with [the companion analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/3145).

[Landon-Cardinal et al.](https://arxiv.org/pdf/1501.04112) discuss suppressing thermal faults by modifying excitation energetics or motion, including coupling to gapless bosons and the stability problems of tuned models. Here the energy of a separated pair stays two, hopping is unchanged and it is the local spectral weight for changing particle number that is tuned. This is a kinetic restriction with a shrinking tolerance. Criterion (iii) of their introduction also requires thermal protection to survive generic local static perturbations. Spectral band stability alone provides no such control over the perturbed jump operators. That part remains unresolved.
