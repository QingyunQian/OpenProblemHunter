# [PC-7541 · Plane-wave stability of a four-dimensional generalized causal-set d’Alembertian](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7541)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Sharp 4D stability threshold at layer 5 and explicit massless weights

**Full solution.** The smallest possible maximum layer index is 5. In the original normalization the weights (a, b₀, …, b₅) = 16/(29√6) × (−7, 8, −102, 348, −574, 480, −160) give the required massless limit and no additional zero on the closed physical sheet. Every real normalized choice using only indices 0 through 4 has an exponentially growing plane wave.

This strengthens my original existence proof in the same submission. The new theorem minimizes the maximum index, allowing zero weights at intermediate layers. The result concerns plane waves of the sprinkling mean. The main certificate uses only Python integers and rational arithmetic. The original analytic existence argument is preserved in existence.md.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with SymPy 1.14 for the original algebra, Python standard library for the new integer certificate, python-flint 0.9.0 for an independent check, NumPy, SciPy and mpmath for exploration. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Original operator and stability question https://arxiv.org/abs/1403.1622

Survey https://arxiv.org/abs/1903.11544

Related continuum stability criteria https://arxiv.org/abs/1502.01655

Bessel series and integrals [DLMF 10.31](https://dlmf.nist.gov/10.31), [10.32](https://dlmf.nist.gov/10.32), [10.43](https://dlmf.nist.gov/10.43).

Constants in the rational certificate [DLMF 5.4](https://dlmf.nist.gov/5.4), [6.2](https://dlmf.nist.gov/6.2), [6.6](https://dlmf.nist.gov/6.6).

Second verification using [python-flint 0.9.0](https://python-flint.readthedocs.io/en/latest/acb_poly.html).

Text and data CC BY 4.0. Code Apache-2.0.
