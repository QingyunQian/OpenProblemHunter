# PC-3254 · An adaptive Pastur theorem and a two-way quartic-tail criterion at KHGPS minima

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Rigorous mathematical analysis of the replica-symmetry-breaking phase of the KHGPS anharmonic oscillator model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3254)

**Partial result**. The Hessian law at the actual disorder-dependent minima, including any minima selected by the prescribed flow. I characterize all subsequential spectra in terms of the diagonal marginal, with a converse for the integrated low-frequency law and a density theorem under a local density hypothesis.

Almost surely a single Pastur rule holds simultaneously for all sequences of local minima. A nonzero integrated quartic frequency law is equivalent to strict stability of the scalar equation and a shifted diagonal tail of exponent $`5/2`$. A diagonal density $`c x^{3/2}(1+o(1))`$ at that shift gives the frequency prefactor $`2c/\lambda^{5/2}`$ with stability margin $`\lambda`$.

Convergence and parameter dependence of the diagonal curvature marginal along zero-start relaxation remain open. The integrated equivalence alone does not imply a pointwise density asymptotic.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
