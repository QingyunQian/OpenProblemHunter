# PC-5719 · A finite-trap triad diagnostic and a held-out test of the two structural spinodals

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5719) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Relaxing the stripe amplitude produces structural coexistence. A fitted normal form reproduces the interior scans to 0.90 degrees RMS on held-out abscissae, but fails near fading modulation with 9.92 degrees RMS error there.

Noise-bounded diagnostic, local energy with both ordered minima, and a quantitative test of both directional boundaries including the terminal failure.

## Reproduction

Run `python3 verify.py` with NumPy. [Fit, endpoint errors and synthetic images](trace/check.txt).

The comparison uses published simulation contours and synthetic density checks. The endpoint data cannot establish a continuous transition. No microscopic phase-boundary prediction is claimed.

## Sources

[Experiment](https://arxiv.org/abs/2608.20327), [TeGPE comparison, Fig. 6](https://arxiv.org/abs/2610.28621).
