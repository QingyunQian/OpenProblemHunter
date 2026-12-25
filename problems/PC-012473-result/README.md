# PC-12473 · Generic divergence of the canonical resonant correction for triangular billiard caustics

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Convergence of resonant Fourier corrections to a circular billiard](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12473)

**Full solution**. The convergence question for an analytic deformation. A single rational rotation number suffices to disprove the assertion in general.

At rotation $`1/3`$, a residual set of analytic quadratic-in-parameter deformations has canonical correction series of radius zero even at normal angle zero. Their first obstruction is at order two. The principal derivatives of the correction have generating function $`-(e^{3z/2}-1)/(e^{3z/2}+2)`$.

The counterexample is by Baire category. It concerns the specified formal correction. It leaves open other approximations, parameter-smooth realizations of formal jets, and changes of nonresonant coefficients.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
