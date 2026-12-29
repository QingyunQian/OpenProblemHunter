# PC-3166 · Matched plasmoid size windows distinguish exponential tails from pooling bias

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003166/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A direct comparison of two matched solar windows gives interval likelihood bounds and explicit witnesses showing the ambiguity hidden by a strong pooled power-law preference. Two fivefold cuts of a magnetospheric size histogram instead give a robust exponential preference. A size-space balance separates escape, small-scale turnover and observational selection.

Run `python3 -B verify.py` using Python 3.12, NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Patel et al. (2020)](https://www.aanda.org/articles/aa/pdf/2020/12/aa39000-20.pdf) supply the solar sample counts, width definition, bounds, means and medians. [Ji et al. (2023), Fig. 15c](https://arxiv.org/pdf/2307.07109) reproduces the Fermo et al. (2011) Cluster histogram used for the independent grouped fit. [Ji et al. (2022)](https://arxiv.org/abs/2202.09004) describe the cross-regime discrepancy. [Huang and Bhattacharjee](https://arxiv.org/abs/1211.6708) study a magnetic-flux distribution. [The MMS structure survey](https://arxiv.org/abs/2605.29244) discusses scale selection in mixed structures. Fluxes and mixed-structure sizes are not substituted for width samples.

### Checking the measurements

The verifier lists the published solar summary inputs and the derived histogram counts. For an independent re-extraction, obtain [arXiv:2307.07109v1](https://arxiv.org/pdf/2307.07109) on the verification machine and run `python3 -B verify.py /path/to/2307.07109.pdf`. The optional [reader](jcount.py) checks the file digest and uses Poppler pdfimages 24.02.0 on page 24. It prints one extra calibration line. No source figure is distributed. The licensing below covers original contributions.

Text and data CC BY 4.0. Code Apache-2.0.
