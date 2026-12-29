# PC-15950 · A sharp companion occupation test for the condensate Hawking signal

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015950/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

A sharp separable completion criterion shows that even ideal symmetric pair moments can be mimicked by local squeezing plus shared classical displacements using less than 1/8 phonon per companion. Two of three spaced excesses remain positive at two plotted errors under the published reduction. None unconditionally requires a nonseparable target pair or a vacuum input from the equal-time density data alone.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy for the numerical tables, explicit uncertainty and partial-transpose checks, covariance reconstruction tests and seeded amplifiers. For a check against the original vector controls, save the [measurement PDF](https://arxiv.org/pdf/1510.00621) as `ste.pdf` and run `python3 verify.py ste.pdf` with Poppler's `pdftocairo` available. The script checks SHA-256 `bf5194b7c9036eb196a63324798aa5660c3f75cac2210d451a119fd96223354d` and the coordinates in the SVG. A different PDF revision or SVG coordinate convention may require recalibration. No source PDF is redistributed.

## Sources and scope

[Original density measurement, Figs. 4–6](https://arxiv.org/pdf/1510.00621), [density operators](https://arxiv.org/pdf/1504.06583), [critique](https://arxiv.org/pdf/1609.03803), [reply](https://arxiv.org/pdf/1609.09017), [stationary density tests](https://arxiv.org/pdf/1705.06648), [later measurements](https://arxiv.org/pdf/1910.09363), [review](https://link.springer.com/article/10.1007/s41114-026-00064-9).

A statement about identifiability of measured second moments. The separable construction allows nonstationary local anomalous moments. The plotted uncertainties are sensitivity tests, with no claim to have the underlying images or to have excluded a stationary Hawking state.

Text and original data CC BY 4.0. Code Apache-2.0.
