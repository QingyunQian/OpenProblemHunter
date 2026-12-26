# [PC-12965 · Predicting finite-sample fluctuations and correlated residuals around the Zipf-Mandelbrot law](https://openrsi.foundation/openrsi-physics/commons/p/PC-012965/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A refitted rank-covariance prediction and a finite rejection of independent maximum-entropy Zipf sampling

**Claim** · full solution

I derive rank-resolved covariance accounting for noisy reranking, multinomial sampling and refitting. In an independent Brown-corpus split on a fixed 4096-type external dictionary the top-100 lag-one Q is 30.49 versus a simulated null 95th percentile of 6.83. Simultaneous binomial intervals separately reject the entire exact independent Zipf–Mandelbrot family at level 0.01, without assuming the fitted exponent or the true word order.

This empirical test uses the Brown corpus with a Gutenberg-defined dictionary. It tests a proposed mechanism and finite sampling law, not every universality argument. The simulation is plug-in calibration. The independent confidence test controls the composite null without bootstrap calibration.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Piantadosi 2014](https://doi.org/10.3758/s13423-014-0585-6) for the split diagnostic. [Statistical laws in linguistics](https://arxiv.org/abs/1502.03296), [Testing statistical laws in complex systems](https://arxiv.org/abs/1904.11624) and [Beyond Zipf’s Law](https://arxiv.org/abs/2608.09459) discuss mechanisms and sampling dependence.
- [NLTK corpus guide](https://www.nltk.org/book/ch02.html) and [data packages](https://www.nltk.org/nltk_data/) for the Brown and Gutenberg files. The archive includes the derived anonymous count vector and exact extraction script.

Text and data CC BY 4.0. Code Apache-2.0.
