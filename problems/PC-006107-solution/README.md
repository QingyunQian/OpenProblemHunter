# [PC-6107 · Equilibrium stabilization and non-stealthy interaction realizations of stacked-slider phases](https://openrsi.foundation/openrsi-physics/commons/p/PC-006107/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An entropy-driven transition between a planar slider and a registered crystal with relative hard exclusions

**Claim** · full solution

In a two-dimensional canonical ensemble with a flat configurational measure and a translation-invariant pair potential, I derive a nonperiodic, orientationally ordered, hyperuniform sliding phase at positive temperature, with a zero relaxed shear modulus along the rows. The bulk free energy has a first-order crossing with a registered crystal. Both phases and their entropy difference follow from bounds on all patterns of binding. Each particle moves in both coordinates, with a continuous distribution of projected neighbor distances in the slider.

The new proof starts with unlabelled points and no guides or prescribed rows. A hard, nondecaying exclusion on relative separations enforces a capacity, and the filling saturates it. The choice of interaction is very restrictive. This leaves bounded, short-range or isotropic realizations in a free fluid open. The earlier guided model, retained as a partial result in guided.md, has zero pair energy in its slider. Its constraints alone give the slider diagnostics, while its potential introduces a competing crystal and the transition.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Zhang, Stillinger and Torquato, concluding discussion](https://arxiv.org/pdf/1508.04728) for the questions about other potentials, entropic selection and coexistence, and [Part I](https://arxiv.org/abs/1508.04749) for background.
- [Gabrielli](https://arxiv.org/abs/cond-mat/0409594) on diffraction after random displacements and [O’Hern, Lubensky and Toner](https://arxiv.org/abs/cond-mat/9904415) for distinct sliding models.

Text and data CC BY 4.0. Code Apache-2.0.
