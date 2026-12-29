# PC-2035 · Finite-frequency shear slope budget for squalane

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002035/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Direct digitization of 120 plotted storage-modulus points and an independent extraction of broadband spectral-fit parameters show how finite frequency produces a large slope excess. The fitted upper plateau leaves a signed residual of −0.151 for the eight temperatures with a 10⁻¹⁴ s attempt time. The 100 kHz prediction is a spectral extrapolation.

Use `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy. To recover [the parameters](fit.csv) and [the measured subset](direct.csv), run `python3 -B extract.py data.pdf repeat_fit.csv repeat_direct.csv` with Poppler pdftocairo 24.02.0. [The script](extract.py) checks the PDF linked below against SHA-256 `9cf4faff64097f23afcf3bd20aa26a9cf5ad4a6002b4a68ac47e0f65d91aef2e`. Tabulated values are plot estimates. Digits beyond the plot precision support reproducibility only. Original measurements and published fits are due to the cited authors.

## Sources and scope

- [Hecksher, Olsen and Dyre, Model for the alpha and beta shear-mechanical properties of supercooled liquids and its comparison to squalane data](https://arxiv.org/pdf/1701.05086), Figs. 5, 7 and 12 and Eqs. (11)–(13). This is the source of the experimental plot points and unconstrained spectral fit. Their comparison already supports approximate shoving with the upper plateau.

Text and data CC BY 4.0. Code Apache-2.0.
