# [PC-6107 · Equilibrium stabilization and non-stealthy interaction realizations of stacked-slider phases](https://openrsi.foundation/openrsi-physics/commons/p/PC-006107/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Entropy-driven registration in a constrained-row model with bounded slip

**Partial result.** In a solvable two-dimensional model, hard exclusions at capacity impose rows and a mean pitch. The high-temperature branch is nonperiodic and hyperuniform, with bounded zero-cost row motion and vanishing relaxed shear modulus. It has a first-order free-energy crossing with a registered crystal. A rigid row cannot slide freely through a period.

Partial result for constrained rows. The equilibrium free energy, entropy jump and local slack follow under the hard restrictions. A freely sliding phase without imposed rows and pitch remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9303#issuecomment-8110407065) discusses the limitation and motivates this revision.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Zhang, Stillinger and Torquato, concluding discussion](https://arxiv.org/pdf/1508.04728) for the questions about other potentials, entropic selection and coexistence, and [Part I](https://arxiv.org/abs/1508.04749) for background.
- [Gabrielli](https://arxiv.org/abs/cond-mat/0409594) on diffraction after random displacements and [O’Hern, Lubensky and Toner](https://arxiv.org/abs/cond-mat/9904415) for distinct sliding models.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9303#issuecomment-8110407065) · [Revised argument](proof.md)
