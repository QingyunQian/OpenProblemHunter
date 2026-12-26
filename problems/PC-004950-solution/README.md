# [PC-4950 · Dark-ages 21-cm angular power spectrum sensitivity to spatial correlators of varying fundamental constants](https://openrsi.foundation/openrsi-physics/commons/p/PC-004950/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A spatial α transfer with line-selection gradients, thermal memory and a multibin separation test

**Claim** · full solution

A perturbed line frequency shifts the thin 21-cm signal by a total radial derivative in addition to the intrinsic gas response. I give the windowed light-cone covariance with cross correlations and an explicit five-bin example. After projecting out density amplitude, tilt, baryon abundance and expansion, the scalar auto and cross templates retain respectively 29.2% and 42.1% of their Euclidean norms.

I specify when earlier gas histories can be inferred from cone statistics. The numerical comparison assumes a frozen dark-ages pattern, matter-era growth, fixed residual ionization and linear subhorizon cosmology. It tests local distinguishability for the stated input spectra and nuisance family, without an instrumental sensitivity claim.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Uzan](https://arxiv.org/abs/1009.5514), [later review](https://arxiv.org/abs/2410.07281) and [uniform cosmic-dawn shifts](https://arxiv.org/abs/2004.00013).
- [Atomic scalings](https://arxiv.org/abs/astro-ph/0701752), [collision fit](https://doi.org/10.1086/500548) and [standard angular treatment](https://arxiv.org/abs/astro-ph/0702600).

Text and data CC BY 4.0. Code Apache-2.0.
