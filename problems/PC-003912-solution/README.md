# [PC-3912 · Predicting plastic flow as active driving loses temporal persistence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003912/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Initial-shear forecasts lose their advantage as active directions decorrelate

**Claim** · full solution

I simulate 960 matched disordered bidisperse packings under a fixed-duration active drive and two spatial Fourier bands. After unloading and requenching, I measure overlap of irreversible nonaffine clusters with the initial high-shear quartile. As persistence goes from frozen to one time unit the overlap falls from 28.79% to 24.00% in the long band and from 26.92% to 23.92% in the shorter band. Near the measured onset span (12–13), at persistence 16, an initial-map advantage over independent controls remains in both. At 4 or 1 it is unresolved.

This is a finite-rate forecast for a specified zero-temperature disk glass and stochastic redraw protocol. I separate event frequency from conditional overlap, compare an accumulated-field postdiction and check cutoff and timestep sensitivity. The onset span can include several events and is not a stress-drop duration.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6, GCC 13.3 and libstdc++ on Linux (random variate algorithms can differ across standard libraries). Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Yielding in dense active matter](https://arxiv.org/abs/2512.03252), [Avalanches in active glasses with finite persistence](https://arxiv.org/abs/2512.00523) and [Spatial and Temporal Control of Avalanches in Dense Active-Passive Mixtures](https://arxiv.org/abs/2610.23696) for the frozen and finite-persistence comparisons.

Text and data CC BY 4.0. Code Apache-2.0.
