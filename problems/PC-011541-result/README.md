# PC-11541 · Measured current contrast excludes Poisson count-only backaction at point c

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Excess decoherence under continuous quantum-dot charge sensing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11541)

**Partial result**. A conditional exclusion and quantitative alternatives for point (c). I use the linewidth convention in [Haldar et al., Eq. (2)](https://arxiv.org/pdf/2406.11383#page=3) and the 34 pA interdot contrast at the same detector setting.

The 190 MHz excess in $`\Gamma/(2\pi)`$ adds 95 MHz to the pole damping divided by $`2\pi`$. In the calibrated charge-axis model the required extra dephasing is $`D=0.914963`$ per ns. Independent Poisson counts with real positive amplitudes, no conditional phase and no hidden channel are excluded by the measured 34 pA contrast. Even with arbitrary occupation weights the required contrast is at least 293.18 pA. Using the 270 pA mean as well gives a sharp upper bound of 0.003569 per ns. An unobserved charge-sensitive channel and an energy-sensitive one both fit the residual but predict different population lifetimes.

This tests the identification of the reported interdot step with the two conditional currents at (c). A detector calibration differing between that step and the microwave measurement would have to be measured separately. The background model and alternative fitted rates are additional assumptions. The data do not select a unique microscopic explanation.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
