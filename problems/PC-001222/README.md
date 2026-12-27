# PC-1222 · A pole-free interval around 15 Hz and two-sided certificates for the PVLAS fitted spectrum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1222) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

A positive relaxation mixture with no corner in 8 to 24 Hz matches the central amplitude fit to within 0.5 percent uniformly on 1 to 200 Hz. Conversely a seven-frequency power inequality proves that exact matching by any positive relaxation mixture is impossible.

Tests whether the nominal corner identifies a relaxation rate from the fit shape, and gives a finite experimental null contrast.

Partial result. The target is the published fitted curve, not the original experimental bins. This does not establish a specific mirror process or a cavity correction artifact.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 standard library for certification. Optional search uses SciPy and NumPy.

## References

[PVLAS review, Eq. (209) and accompanying fit](https://arxiv.org/abs/2005.12913).
