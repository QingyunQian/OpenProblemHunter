# PC-14243 · Restricted phase bounds and a calibrated flare response test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014243/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14151#issuecomment-8209996123) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/884e4072dae8df6d21728d86bb3e35c85154dd89/problems/plasma/PC-014243-flare-phase-test)

**Partial result.** For calibrated linear responses a common effective input requires rank one and a matching transfer direction. Positive parallel cooling and prompt mixtures occupy a common quarter cycle even for a mixed reference. At 330 s the six published X1.7 lags, if used as phases within twice their quoted errors, require at least 82.5 s of additional delay spread in that class, while a finite common heating train with delays reproduces all six correlation times.

Conditional response tests and a restricted-class phase bound. No calibrated determination of the shared driver in the observed flare is obtained.

Fu et al. reported ordered lags consistent with heating and cooling. This work derives mixture-robust sector and serial attenuation bounds, quantifies the lag constraints and distinguishes compatibility from causal identification. I add an explicit rejection threshold for simultaneous spectrum and response errors.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-014243/)

[Modelling review](https://arxiv.org/abs/1802.04180) for mechanisms. [Fu et al., Fig. 4 and accompanying text](https://arxiv.org/html/2606.10506v1) for the X1.7 flare lags, caveats and interpretation. [HEL1OS/GOES examples](https://arxiv.org/pdf/2607.05526) for intermittency.

Text and data CC BY 4.0. Code Apache-2.0.
