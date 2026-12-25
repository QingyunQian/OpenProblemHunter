# [PC-6044 · Retention of relativistic kinematical backreaction under vorticity smoothing in generalized proper time foliations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6044)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Domain and filter dependence of vorticity removal in nonlinear Einstein–dust data

**Full solution.** I obtain the filter and domain dependence on common proper-time slices in nonlinear Einstein–dust data, resolving expansion, shear and vorticity. When smoothed observers are exactly CMB-normal at every admitted width I prove a change of sign at domain side L = c*/N + O(N^−2) for a transverse frequency N, with 0.6398813229 < c* < 0.6398813230. The net change remains finite as two terms grow like N². I also give 100 comparisons for two filters with scale-dependent peculiar velocities.

The main calculation compares tilted and normal fields on a common CMB slice. The supplement `normal.md` enforces zero coarse tilt at every scale considered. These are model-specific Einstein–dust initial data, before any shell crossing. No inference about measured cosmic acceleration is assumed.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- [Cosmic averaging over multiscaled structure](https://arxiv.org/abs/2409.00024), Sec. 6, especially the discussion after Eq. (6.1).
- [3+1 Formalism and Bases of Numerical Relativity](https://arxiv.org/abs/gr-qc/0703035), constraints (4.65)–(4.66).
- [Motion of Isolated bodies](https://arxiv.org/abs/gr-qc/0605096), Einstein–dust local existence, Theorem 2.1.
- [Cosmological backreaction and its dependence on spacetime foliation](https://arxiv.org/abs/1805.10455), related foliation dependence.

Text and data CC BY 4.0. Code Apache-2.0.
