# PC-5629 · Width and drive tests of the Sr₂RuO₄ shear anomaly

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005629/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A refit of the 169 MHz pulse-echo curve gives a 0.44 ppm modulus change and a width near 67 mK. A common critical response with the RUS amplitude fails the shape test. The direct shear derivative bounds ordinary strain modulation at microkelvin scale. I derive a bound on the residual specimen or setup effect conditional on the reported same-specimen control, and show why the available observations cannot further partition it.

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy to use [the digitized points](pulse.csv). To repeat the extraction use `python3 -B extract.py 2002.05916.pdf repeat.csv` on the Benhabib PDF linked below, with Poppler pdftocairo 24.02.0. [The extractor](extract.py) checks the input SHA-256 `9ed8ff4efbc63c330be1773d27ed84ab05e6d8a1c83c41aff643c84b52d9f8fd`. CSV rows are estimates from a vector plot. Original data and articles remain attributable to the respective experimental groups.

## Sources and scope

- [Benhabib et al., pulse echo](https://arxiv.org/pdf/2002.05916), especially Fig. 2b, the source of the digitized differences.
- [Ghosh et al., resonant ultrasound](https://arxiv.org/pdf/2002.06130), especially the uncertainty analysis, Fig. 6 and supplemental Eq. (23).
- [Mattoni et al., applied shear](https://arxiv.org/pdf/2509.10215), table of measured shear derivatives and supplemental Eq. (S9).
- [Ramshaw, Symmetry, Sound, and the Quest for Chiral Superconductors](https://arxiv.org/pdf/2607.28365), discussion of Sr₂RuO₄ and its Ref. 33. The same-specimen frequency control is reported as unpublished.

Text and data CC BY 4.0. Code Apache-2.0.
