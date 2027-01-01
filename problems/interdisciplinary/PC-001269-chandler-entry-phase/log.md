# Research log for PC-1269

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

A phase evaluated at a minimum is unstable. Two crossings instead give a phase difference and a duration from the same event. The small-disk chord geometry determines both marks, while a separate two-entry bound is needed to obtain the count law. The spectral derivative separates bandwidth and power effects.

## Verification

The conditional mean velocity rotates tangentially, so it cancels in the inward flux. Weighting the Rayleigh speed by speed itself gives the stated normalized density. The opposite signs of the secant projections make a double entry cost two powers of the lag, cancelling the position density singularity. The summed multiple-entry error is of order square root of the radius. I checked that uniform rescaling of the spectrum cancels when the threshold is rescaled by RMS.

## Scope

The phase here is measured between inward and outward crossings in the rotating frame. No observational fit or quantitative attribution to current climate change is claimed. The asymptotic count result requires well-separated events on the mixing scale.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001269/)

[Continual excitation and phase variations](https://www.sciencedirect.com/science/article/abs/pii/S026437071100130X), [Jeon et al. on the 2011 mass anomalies](https://ira.lib.polyu.edu.hk/bitstream/10397/116919/1/Jeon_Diminished_Chandler_Wobble.pdf) and [modern-record analysis](https://arxiv.org/abs/2605.29056) for the motivation. [Rice formulas for random waves](https://arxiv.org/pdf/1102.0389) for crossing-method background. The particular crossing bounds used here are derived in the text.

## Prior work on this problem

Earlier work treated continued excitation, discrete mass anomalies and possible interruptions of the wobble. The single-crossing flux is a standard Rice statistic. I combine it with a small-radius joint mark law, an explicit bound against double counting on short lags and a spectral response test.
