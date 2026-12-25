# PC-5525 · Shared density moments and a strict finite element mode conversion certificate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Semidefinite bounds that account for spatial filtering in topology optimization](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5525)

**Full solution**. An SDP hierarchy for arbitrary nonnegative row-stochastic filters. A reproducible mass-lumped one-dimensional benchmark uses a fixed physical radius. Costs are given as matrix dimensions and dense arithmetic bounds.

On the two-interior-node mesh the independent-box SDP is at least $`1/17`$. The [March 2026 addendum to arXiv:2208.04411v2, Section 3, Eqs. (12) and (15)](https://arxiv.org/pdf/2208.04411v2#page=11) already gives the $`1/61`$ bound. I show it is sharp for that entire lifted inequality family and for the basic shared-moment relaxation. A joint vertex decomposition strictly improves both bounds to $`1/65`$, which a physical design attains. The objective is the fraction of modal intensity converted from even to odd.

The strict test uses an explicitly specified small scalar reaction-diffusion element problem. The mesh analysis gives worst-case resources, with no assertion of a uniform improvement on every refined mesh or a performance claim about a particular waveguide.

The separation extends to every symmetric two-mode filter with contrast $`0<\gamma<1`$ under the stated spectral assumptions. For odd stiffness $`\lambda\ge2`$ the three optimal values are $`1/\lambda^2`$, $`\gamma^2/(\lambda^2-1+\gamma^2)`$ and $`\gamma^2/(\lambda^2+\gamma^2)`$. For arbitrary dimension a separate subdivision theorem gives a computable $`O(h^2)`$ bound on the relaxation error and recovers a feasible design from every cell lift. This assumes a uniform inverse bound and the number of cells can grow exponentially with dimension.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
