# PC-9274 · One fixed smooth-data law defeats every positive Besov exponent in forced LLNS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Viscosity-uniform Besov regularity in three-dimensional fluctuating turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-009274/)

**Partial result**

The proposed estimate for every fixed initial law is false. I give one countably supported law of trigonometric polynomial fields with finite second moment in every Sobolev norm. For the same law and a fixed nonzero smooth force the expected squared space-time norm tends to infinity for every $r,p>2$ and every $\sigma>0$ in the question. The argument includes convergence to each fixed smooth shear trajectory despite order-one total thermal power.

The obstruction uses a heavy tail in initial amplitude. It does not decide the bound for a single deterministic datum, a suitably restricted amplitude distribution or a stationary law. In particular it leaves the stationary alternative in the question open.

## Reproduction

See [the proof](submission/solution.md), including the entropy start from a point mass. Run Python 3 on verify.py from submission/ for the cutoff powers, projected stress covariance, Fourier increment normalization and a shear diagnostic.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009274/)

G. L. Eyink and L. Peng, [Space-Time Statistical Solutions of the Incompressible Euler Equations and Landau-Lifshitz Fluctuating Hydrodynamics](https://arxiv.org/pdf/2409.13103), equations (1)–(2) for the stress and Theorem 1 for the role of the uniform Besov assumption. I test that assumption by a deterministic-data entropy estimate followed by a fixed law of shearing amplitudes.
