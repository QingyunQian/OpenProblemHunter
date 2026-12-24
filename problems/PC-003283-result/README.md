# PC-3283 · A scaled sparse localizer with a factor-seven gap guarantee and explicit polynomial cost

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Inverse-free local gap formulation for generalized Maxwell eigenvalue problems](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3283)

**Partial result**. Sparse realizations of a generalized localizer, including noncommuting mass and positions. The exact form may have quadratic dimension. The approximate form has a certified inertia and controlled gap at a specified accuracy.

A scaled power recurrence gives an auxiliary gap between one seventh and one times the polynomial physical gap. The degree for a fixed physical accuracy grows at most linearly in the mass condition number times a logarithm. This suffices for near-linear storage at bounded condition number and fixed relative accuracy.

Bounds concern dimension, nonzero count, assembly and multiplication, without a universal sparse factorization time guarantee. A small absolute gap can require high relative precision in inertia computations.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
