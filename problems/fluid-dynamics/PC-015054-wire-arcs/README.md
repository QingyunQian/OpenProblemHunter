# PC-15054 · A force–velocity test for displaced nanowire resonance circles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015054/)

A velocity-dependent first-harmonic drag can produce exact displaced circular arcs on a single branch. Their centre and radius obey two drive invariants. A fit to the 560 nm wire predicts a smaller relative circle at higher drives, with a measurable discrepancy in the dimensionless centre against the published example. The three branches in the 1.43 K data rule out a single amplitude-only law for all sweeps. A drive-resolved physical validation for both wires cannot be extracted from the published figures.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Use Python 3, NumPy, and Poppler's `pdfimages`. Obtain the [publisher PDF](https://link.springer.com/content/pdf/10.1007/s10909-026-03414-7.pdf) and run `python3 verify.py article.pdf`. SHA-256 `d16744afa7e320c793a4f740c4f02984497ddef123d9483cf16aa01875c5af81` identifies the version used. Only digitization from Figs. 4–6 is used. The input PDF and its images are excluded from the archive.

## References

- [Midlik et al., Hysteresis and Multistability at the Transition to Turbulence Probed with a NEMS Wire in Superfluid Helium](https://link.springer.com/content/pdf/10.1007/s10909-026-03414-7.pdf), Eq. (4), Sec. 3 and Figs. 3–6, primary experimental input.
- [Lester et al., Observation of roton emission from a quantized vortex](https://arxiv.org/pdf/2604.06498), Fig. 2, a different resonator and temperature, excluded from the fit.

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
