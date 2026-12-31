# Research log for PC-4997

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The research began with the known mass inequality and the distinction between mass and mass squared. I reviewed the positive-series continuation and the split at large spin per unit mass. The subleading logarithm, together with the positive definite Cauchy kernel, excludes a singular finite moment matrix at local equality. The resulting spin-six constraint remains conditional on that spectral boundary being realized.

## Verification

The t-channel top term contributes binom(2p,p) times the leading residue divided by M_p^(2p−2). With a=M−h the pole is R_p/(2Mh)+O(1). Multiplication by √(2πa)/2 gives the stated leading A_p. The positive inverse-argument Bessel term must be subtracted in solving for Z_p, hence the minus sign. At fourth order the Legendre expansion gives L(L−2)/2−3L+6 before subtracting 6 by crossing. Its only negative entry for even spin is −6.

## Scope

The result is conditional on the spectral boundary being populated. It does not assume a linear trajectory extending to infinity or assert existence at saturation. The spin-six estimate applies when a spin-eight threshold forces the local mass-concavity boundary.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004997/)

[The Rise of Linear Trajectories](https://arxiv.org/abs/2510.07991) motivates varying lighter masses. [Analytic bootstrap bounds](https://arxiv.org/abs/2412.17902), [Linear Mass Trajectory from Positivity](https://arxiv.org/abs/2612.07430), and [Duality shapes Regge trajectories](https://arxiv.org/abs/2612.35453) develop spectrum constraints and large-order methods. I use the same positive partial-wave setting, rederive the relevant mass constraint for clarity, and obtain strict residue positivity from the subleading singularity. The forward null relation is standard dispersive crossing algebra.

The [Appendix B numerical discussion](https://arxiv.org/abs/2102.08951) listed in the problem and the [later scalar bootstrap study](https://arxiv.org/abs/2612.25308) concern trajectories in extremal solutions. My comparison is an analytic constraint at a specified mass threshold. It does not resolve those numerical extrapolations.
