# PC-90674 · A one-mode criterion for the zero-flux variance bound and an unconditional linear bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The Coulomb phase of the cubic-lattice dimer model: is the scaling limit the Gaussian divergence-free field?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90674)

**Partial result**. Milestone 1, upper side. I reduce its universal constant to a single sequence of diagonal Fourier variances and prove a weaker unconditional bound.

Write $`D_L(m)`$ for the plane wave variance of component 1 at integer frequency $`(0,m,m)`$. The upper half of milestone 1 is equivalent to bounded $`D_L(m_L)`$ for some $`m_L\to\infty`$ with $`m_L=o(L)`$. Bounded variances separately for all smooth tests are equivalent to bounded $`D_L(1)`$. Unconditionally, $`\limsup \operatorname{Var}X_L(f)/L\le (5/3)\|f\|_2^2`$.

This leaves a scalar uniform estimate open. Neither a bounded variance nor a Gaussian limit follows from the linear bound.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
