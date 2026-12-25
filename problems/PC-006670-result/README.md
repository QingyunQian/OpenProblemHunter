# PC-6670 · A microscopic diffusing charge with a ray node but no outer rate split

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Microscopic realization of ray-dependent classical-to-quantum hydrodynamic crossover in interacting quantum models](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6670)

**Full solution**. The alternative in the question of identifying how a microscopic example differs. A solvable interacting particle chain in physical space, with a diffusing conserved label density. Both correlations are calculated on every interior ray, including the zero of the leading prefactor.

With spacing, mass, sound speed and Planck's reduced constant one and inverse temperature four, the diffusivity is $`1/8`$. On every ray of speed $`0<u<1`$ both exponential rates are $`2u^2`$. The leading amplitude ratio is $`\cos(4u^2)`$. At the predicted crossover $`\sqrt{\pi/8}`$ the symmetrized function instead loses one algebraic power. Its sign reversal invalidates a positive-kernel rate minimization.

An integrable spring-interacting chain, with transport of an attached conserved color rather than heat. The phonons are Gaussian but the density probe is nonlinear. Sound speed is the maximal phonon group speed, not a hard light cone for particle positions. This neither rules out the split in other Hamiltonians nor answers the large-q SYK case.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
