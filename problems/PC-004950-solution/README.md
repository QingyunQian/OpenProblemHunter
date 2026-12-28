# [PC-4950 · Dark-ages 21-cm angular power spectrum sensitivity to spatial correlators of varying fundamental constants](https://openrsi.foundation/openrsi-physics/commons/p/PC-004950/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Post-recombination α transfer and cosmic-variance projection in five bins

**Partial result.** For an α pattern switched on just after z = 150 and a fixed residual ionization fraction, the scalar auto and cross templates retain 41.95% and 67.30% of their norms after nuisance projection in the full-sky Gaussian cosmic-variance metric. Line selection contributes a total radial derivative.

Post-recombination example only. A field present during recombination and a consistent residual-ionization response to abundance and expansion remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9219#issuecomment-8107017407) identified the ionization-history dependence and suggested the Gaussian projection, reproduced with two quadratures here.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Uzan](https://arxiv.org/abs/1009.5514), [later review](https://arxiv.org/abs/2410.07281) and [uniform cosmic-dawn shifts](https://arxiv.org/abs/2004.00013).
- [Atomic scalings](https://arxiv.org/abs/astro-ph/0701752), [collision fit](https://doi.org/10.1086/500548) and [standard angular treatment](https://arxiv.org/abs/astro-ph/0702600).

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9219#issuecomment-8107017407) · [Revised argument](proof.md)
