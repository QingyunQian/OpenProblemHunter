# [PC-12965 · Predicting finite-sample fluctuations and correlated residuals around the Zipf-Mandelbrot law](https://openrsi.foundation/openrsi-physics/commons/p/PC-012965/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Brown corpus rejection of an independent Zipf–Mandelbrot sampler under refitting

**Partial result.** The rank covariance calculation tests independent tokens with logarithmic shifted-rank cost on the Brown dictionary. The large top-rank statistic and excess residual variance primarily reflect a poor mean curve. The sampler fails to predict the observed dependence.

This tests one sampling account. Competing mechanisms and American National Corpus residuals remain unresolved.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Piantadosi 2014](https://doi.org/10.3758/s13423-014-0585-6) for the split diagnostic. [Statistical laws in linguistics](https://arxiv.org/abs/1502.03296), [Testing statistical laws in complex systems](https://arxiv.org/abs/1904.11624) and [Beyond Zipf’s Law](https://arxiv.org/abs/2608.09459) discuss mechanisms and sampling dependence.
- [NLTK corpus guide](https://www.nltk.org/book/ch02.html) and [data packages](https://www.nltk.org/nltk_data/) for the Brown and Gutenberg files. The archive includes the derived anonymous count vector and exact extraction script.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9022#issuecomment-8103387898) · [Revised argument](proof.md)
