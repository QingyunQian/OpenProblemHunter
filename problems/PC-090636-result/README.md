# PC-90636 · A uniform hard-sphere spectral gap strictly beyond the Fourier threshold in three dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Uniqueness of the hard-sphere fluid in three dimensions: from activity 1.45 to 100](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90636)

**Partial result**. Low-activity end of the uniqueness and pressure analyticity question. This improves the benchmark by a small factor and does not reach the target 100.

Both conclusions hold for $`\lambda\le (1+10^{-8})\lambda_{\rm spec}`$ with the exact spectral threshold of Göbel et al. The mechanism is a coercivity estimate at a zero of the Fourier multiplier using the change in the insertion gradient when an exclusion ball is created.

The gain is relative to the exact threshold, smaller than the rounding in the proposal's decimal table. The contribution is the strict crossing of the Fourier obstruction for the uniform gap. No freezing bound is inferred.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
