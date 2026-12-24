# PC-3283 · An exact sparse constrained localizer and a mass-perturbation margin without operator inverses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Inverse-free local gap formulation for generalized Maxwell eigenvalue problems](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3283)

**Full solution**. Arbitrary positive-definite mass matrix, including noncommuting positions. I give an exact constrained sparse Hermitian form and an ordinary sparse saddle realization with a known inertia offset. A shorter certified polynomial option avoids computing the entire scalar spectrum.

On its constraint space the form has exactly the reference inertia including nullity. Each auxiliary vector in the ordinary realization adds only one known positive-negative block pair. Its ordinary spectral gap is a lower bound on the gap of the physical congruence and yields a mass stability radius.

This uses extra variables. It does not preserve the original stencil on the original unconstrained space. The exact option needs scalar eigenvalues of the mass matrix, not eigenvectors. The auxiliary gap can be conservative.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
