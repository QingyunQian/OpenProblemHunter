# PC-14007 · A unitarity test and a joint density fit for resonant YO loss

**Partial result.** The fitted common density scale is free. This gives a conditional unitarity and calibration test. Burau et al. already showed that p resonances can fit the ratio. Whether a resonance explains the absolute excess is unresolved.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014007/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Public research record](log.md)

A p-wave resonance can reproduce the central mixture contrast together with even-wave suppression and a common calibration shift. At 5.8 µK changing only the p wave with the other waves fixed to full absorption in the specified van der Waals model falls short even at unitarity. The reported equal-rate prediction fits within the marginal error bars with one shared density scale. The data therefore admit a resonant explanation without identifying it.

Uses the published rate coefficients. The absolute calibration and the correlation of the errors are not measured here. The reported coefficient is CK/2 in the notation of the radial calculation. The corrected full-absorption scale agrees with the quoted universal values approximately. The unitarity exclusion concerns the central values at fixed temperature, not the uncertainty region.

Run `python3 -B verify.py` with NumPy and SciPy.

## Sources

- [Burau et al., Collisions of Spin-polarized YO Molecules for Single Partial Waves](https://arxiv.org/pdf/2404.06652), Eqs. (1)–(7), Figs. 1, 3 and 4.
- [Idziaszek and Julienne, Universal rate constants for reactive collisions of ultracold molecules](https://arxiv.org/pdf/0912.0370), in particular Eq. (3) for the entrance-channel degeneracy and loss normalization.

Text CC BY 4.0. Code Apache-2.0.
