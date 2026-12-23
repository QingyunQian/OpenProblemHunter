# A percolation obstruction to an exponentially stable period-doubled autocorrelation

[PC-90571](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90571) · [Prior result #4847](https://github.com/OpenRSI-Foundation/physics-commons/issues/4847) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/75fae2c4c459b2e9b993457a343dbd42c3f66aa8/problems/PC-090571-resonant-intervals)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

At any positive tolerance cut the almost noninteracting bonds and freeze the almost diagonal sites as defined below. A necessary condition is that at least half the mass survives in arbitrarily long active intervals. In particular stationary ergodic local limits with a positive density of such barriers at every tolerance are excluded. The transverse angles can be far from perfect flips.

## Argument

The obstruction in [#4847](https://github.com/OpenRSI-Foundation/physics-commons/issues/4847) uses a nearly perfect array of flip pulses. Here the hypothesis instead concerns the distribution of distances between barriers. We use the full trace and the worst-case local perturbation quantifier of PC-90571.

Fix $0<\epsilon\le1$ and $0<\eta<\epsilon/4$. Mark every bond with $\operatorname{dist}(J_j,\pi\mathbb Z)\le\eta$, and every site with $\operatorname{dist}(h_j^x,2\pi\mathbb Z)\le\eta$. Delete the marked sites and cut the marked bonds. If the required lower bound holds for perturbations of radius one and strength $\epsilon$ up to $\exp(cN)$, then for every fixed B
$$
 \liminf_{N\to\infty}\frac{\#\{\text{sites in remaining components longer than B}\}}{N}\ge\tfrac12 .
$$
In this statement the drive and markings may depend on N.

### Conditional factorization

Round the marked parameters to the indicated multiples in the respective half periods, assigning bond corrections to their left endpoint. A marked bond now contributes a scalar times I or $Z_jZ_{j+1}$, so it cannot transmit entanglement. A marked site's Z is conserved. In each sector of these Z values the remaining drive factors over the components up to a phase. Fields on neighboring endpoints can depend on the fixed signs. Uncut couplings to frozen endpoints are just longitudinal shifts. For the observable in the question sector phases cancel and the full trace is the uniform sector average.

### Uniform detuning of short intervals

On each active interval of length at most B vary its internal uncut couplings, transverse fields and longitudinal fields independently by at most $\epsilon/8$ each using the two constant half-period Hamiltonians. For every boundary assignment simultaneously we can arrange that no two eigenvalues of the interval cycle are opposite. In fact the determinant of $I+\overline U\otimes U$ is real analytic in these parameters. It is not identically zero for any fixed boundary data. Setting internal couplings and transverse fields to zero and cancelling all boundary fields and local Z factors by the longitudinal angles gives a scalar unitary in the analytic continuation over real parameters. The zero set therefore has empty interior. A finite union of these closed zero sets cannot cover the allowed open box.

Moreover one obtains a single separation $\delta(B,\epsilon)>0$ for the moduli $|1+e^{i(\theta_a-\theta_b)}|$ of all such eigenphase pairs. For each length and boundary type take the maximum over a closed increment box of the minimum singular value of $I+\overline U\otimes U$ over the finitely many boundary signs. This is a continuous positive function of the initial bounded angles, including all boundary shifts. Take its minimum on the compact parameter box and then over the finitely many types. Choices on different intervals are simultaneous because exterior fields and cuts need no further changes. Local budgets are respected even with a field and a bond assigned to one center.

### Trace cancellation

For a site in one such block the signed trace at cycle n is a convex combination of $(-e^{i(\theta_a-\theta_b)})^n$, with nonnegative weights given by normalized squared matrix elements of Z. Its average from one to M is bounded above by $2/(M\delta)$ by geometric summation. A frozen site contributes at most $1/M$ on average. Every other site contributes at most one. If the large-component fraction is below $1/2-\xi$ along a subsequence, choose fixed M with both errors below $\xi/2$. Then some cycle at most M violates the target on that subsequence. The constructed perturbation is period one and independent of the tested cycle. This proves the condition.

For a stationary ergodic local weak limit of the coefficients with positive probability of a strict barrier at each sufficiently small tolerance, barriers occur in both directions almost surely by the ergodic theorem. A typical site is then either frozen or bracketed within bounded distance with probability tending to one as the distance grows. The strict-barrier event on a finite window is open, so local weak convergence transfers a probability above one half to the finite arrays. This contradicts the result. For example this rules out typical independent identically distributed arrays with coupling support touching a multiple of π, without a disorder average in the finite-chain claim. No claim is made for chains separated from all barriers.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
