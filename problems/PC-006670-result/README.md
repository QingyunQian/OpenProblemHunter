# PC-6670 · A ray node without a decay-rate split in a harmonic chain with transported color

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Microscopic realization of ray-dependent classical-to-quantum hydrodynamic crossover in interacting quantum models](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6670)

**Partial result**. Partial result for a quadratic harmonic chain and a nonlinear transported-label probe. The case of an interacting locally equilibrating density, including the large-q SYK question, remains open.

The leading ray law and its sign change are due to [arXiv:2605.19450](https://arxiv.org/abs/2605.19450), Eq. (43) (Eq. (A7) in v1) and the sign discussion in the appendix. In units with $`\hbar=1`$ its phase is $`\beta\lambda[a\Phi'(a)-\Phi(a)]/2`$. Taking $`\Phi=a^2`$, $`\lambda a^2=2u^2`$ and $`\beta=4`$ gives $`4u^2`$, including the first node at $`\sqrt{\pi/8}`$. The contribution here is a microscopic realization with a harmonic chain and nonlinear color probe, exact widths $`U,V`$, and the first nonzero term at each fixed node. At $`u_j=\sqrt{(2j+1)\pi/8}`$, $`tC/F`$ tends to $`(-1)^j[1+4\pi c(2j+1)]`$. Hence the nodes cost one power of time while the two absolute decay rates remain $`2u_j^2`$.

An integrable spring-interacting chain, with transport of an attached conserved color rather than heat. The phonons are Gaussian but the density probe is nonlinear. Sound speed is the maximal phonon group speed, not a hard light cone for particle positions. This neither rules out the split in other Hamiltonians nor answers the large-q SYK case.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
