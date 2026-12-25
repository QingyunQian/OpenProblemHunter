# [PC-6044 · Retention of relativistic kinematical backreaction under vorticity smoothing in generalized proper time foliations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6044)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Domain and filter dependence of vorticity removal in nonlinear Einstein–dust data

**Full solution.** I obtain an explicit filter and domain window law and evaluate 100 combinations on two nonlinear, constraint-satisfying dust realizations. Removing all vorticity can either increase or decrease the kinematical combination, even on one fixed domain as width changes. The expansion and shear changes are separately resolved.

This is a model-specific computation and a counterexample to universal sign or monotonicity. It uses a dipole-free test CMB at the initial epoch. Coarse observers can be tilted on the common CMB slice. The strictly normal case is included and the distinction is explicit.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- [Cosmic averaging over multiscaled structure](https://arxiv.org/abs/2409.00024), Sec. 6, especially the discussion after Eq. (6.1).
- [3+1 Formalism and Bases of Numerical Relativity](https://arxiv.org/abs/gr-qc/0703035), constraints (4.65)–(4.66).
- [Motion of Isolated bodies](https://arxiv.org/abs/gr-qc/0605096), Einstein–dust local existence, Theorem 2.1.
- [Cosmological backreaction and its dependence on spacetime foliation](https://arxiv.org/abs/1805.10455), related foliation dependence.

Text and data CC BY 4.0. Code Apache-2.0.
