# [PC-6107 · Equilibrium stabilization and non-stealthy interaction realizations of stacked-slider phases](https://openrsi.foundation/openrsi-physics/commons/p/PC-006107/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A finite-range row model with entropically stable sliding and crystal coexistence

**Claim** · full solution

In a constrained particle ensemble with mobile heights and fixed projected row pitch, a bounded anisotropic non-stealthy pair interaction gives a positive-temperature slider and a first-order transition to a registered crystal. I compute the bulk free energies, show the entropy advantage, and prove hyperuniformity and zero relaxed shear modulus, including a finite-size twist test.

This is an existence construction in a specified ensemble. Guides impose the orientation and within-row pitch. Relative slides, vertical motion, binding and registry are integrated thermally. The result identifies a coexistence partner without assuming an exhaustive classification or drawing a conclusion about a free isotropic fluid.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Zhang, Stillinger and Torquato, concluding discussion](https://arxiv.org/pdf/1508.04728) for the questions about other potentials, entropic selection and coexistence, and [Part I](https://arxiv.org/abs/1508.04749) for background.
- [Gabrielli](https://arxiv.org/abs/cond-mat/0409594) on diffraction after random displacements and [O’Hern, Lubensky and Toner](https://arxiv.org/abs/cond-mat/9904415) for distinct sliding models.

Text and data CC BY 4.0. Code Apache-2.0.
