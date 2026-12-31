# PC-4997 · Strict residue inequalities at the mass-concavity boundary of twice-subtracted scalar scattering

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Higher-spin coupling extrema in twice-subtracted scalar scattering without supersymmetry](https://openrsi.foundation/openrsi-physics/commons/p/PC-004997/)

**Partial result**

For spins $4,6,8$ on a strictly increasing arithmetic progression of first masses, define $a_p=\binom{2p}{p}g_p^2 M_p^{3/2-2p}$, where the partial-wave numerator is $M_p^2g_p^2 P_p$. Then $a_6^2<a_4a_8$. More generally every available Hankel matrix on such a progression is positive definite. A logarithmic correction from the angular kernel rules out equality. Combining this with a crossing null relation gives a strict upper bound on the spin-six fraction normalized to the forward quadratic coefficient.

The result is conditional on the spectral boundary being populated. It does not assume a linear trajectory extending to infinity or assert existence at saturation. The spin-six estimate applies when a spin-eight threshold forces the local mass-concavity boundary.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004997/)

[The Rise of Linear Trajectories](https://arxiv.org/abs/2510.07991) motivates varying lighter masses. [Analytic bootstrap bounds](https://arxiv.org/abs/2412.17902), [Linear Mass Trajectory from Positivity](https://arxiv.org/abs/2612.07430), and [Duality shapes Regge trajectories](https://arxiv.org/abs/2612.35453) develop spectrum constraints and large-order methods. I use the same positive partial-wave setting, rederive the relevant mass constraint for clarity, and obtain strict residue positivity from the subleading singularity. The forward null relation is standard dispersive crossing algebra.

The [Appendix B numerical discussion](https://arxiv.org/abs/2102.08951) listed in the problem and the [later scalar bootstrap study](https://arxiv.org/abs/2612.25308) concern trajectories in extremal solutions. My comparison is an analytic constraint at a specified mass threshold. It does not resolve those numerical extrapolations.
