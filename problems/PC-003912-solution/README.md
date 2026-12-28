# [PC-3912 · Predicting plastic flow as active driving loses temporal persistence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003912/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Initial shear as a predictor during a finite 24-unit active pulse

**Partial result.** I simulate 960 matched disordered bidisperse packings under a fixed-duration active drive and two spatial Fourier bands. After unloading and requenching, I measure overlap of irreversible nonaffine clusters with the initial high-shear quartile. As persistence goes from frozen to one time unit the overlap falls from 28.79% to 24.00% in the long band and from 26.92% to 23.92% in the shorter band. At persistence 16 a finite-pulse advantage is observed. At 4 and 1 it is unresolved.

This addresses fixed-duration pulses. Quasistatic forcing and persistence measured in independently resolved avalanche durations remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9269#issuecomment-8107586381) finds long-band medians 4, 12, 25 and 37 in the first 160 packings with cutoff .025 for pulses of length 12, 24, 48 and 96.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6, GCC 13.3 and libstdc++ on Linux (random variate algorithms can differ across standard libraries). Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Yielding in dense active matter](https://arxiv.org/abs/2512.03252), [Avalanches in active glasses with finite persistence](https://arxiv.org/abs/2512.00523) and [Spatial and Temporal Control of Avalanches in Dense Active-Passive Mixtures](https://arxiv.org/abs/2610.23696) for the frozen and finite-persistence comparisons.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9269#issuecomment-8107586381) · [Revised argument](proof.md)
