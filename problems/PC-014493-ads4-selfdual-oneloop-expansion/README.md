# Two-point image-sector bubbles and a test of one external differential ansatz in self-dual AdS₄

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** The two-point SDYM and SDG bubble kernels have nonzero logarithmic terms in the stated regularization. The direct-term to UV-residue ratios are 1 and 59/78. For the specific sector-wise test, $D_{1|2}=-k_w(2-E\partial_E/2)$, so squaring it predicts $16/9$ in gravity. This excludes a common normalization of the two sectors for this prescription.

The result concerns the two-point kernels and the specified sector-wise test only. No exclusion of expansions with arbitrary AdS-specific terms or of an integrated rule for summed correlators is claimed.

The SDG variation now has coefficients −z and −1. G inverts the negative Laplacian, so the vertex used with G is minus the variation. The proof gives the determinant sign, color factor, symmetry factor and ordered energy-derivative convention.

[Revised derivation](proof.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11116#issuecomment-8147579357) · [Earlier record](trace/)

## Reproduction

Run `python3 verify_all.py` with SymPy, NumPy, SciPy and mpmath. See [captured output](verification_output.txt). Checks outside the two-point calculation are retained as diagnostics. The original log is historical.
