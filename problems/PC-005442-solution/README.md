# [PC-5442 · Coincidence of the minimum-to-index-one-saddle transition with the local minimum of the lowest-energy neighbor boundary around deep minima](https://openrsi.foundation/openrsi-physics/commons/p/PC-005442/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A Hessian identity for the mixed spherical neighbor edge, its isolated zero mode and crossing slope

**Claim** · full solution

In the RS two-point landscape calculation the zero-energy isolated-mode pencil applied to a specific Gram-dual vector equals minus the overlap derivative of complexity times the projected reference. At a regular minimum with nonzero longitudinal response and positive normalization this gives a reference-correlated zero mode. I derive the crossing slope. For the 3+4 reference in the question the overlap is about 0.740969 and the slope is about −0.55472, matching the independently solved pencil.

Ros et al. already compared quadratic equations for the pure model. The new mechanism covers the free radial optimization of the mixed case and distinguishes the local minimum from an extremum with zero longitudinal response. The result is within the stated replica and outlier saddle framework.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Ros et al., supplementary Eqs. (86)–(89)](https://arxiv.org/pdf/1809.05440#page=16), prior pure-model argument.
- [Kent-Dobias, Appendices A and B](https://arxiv.org/abs/2306.12779), two-point saddle and isolated spectrum.
- [Pacco, Rosso and Ros](https://arxiv.org/abs/2410.18010), related three-point context.

Text and data CC BY 4.0. Code Apache-2.0.
