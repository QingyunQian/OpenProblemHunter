# [PC-4492 · Microscopic driven-Gross-Pitaevskii theory of lattice-phase elasticity and superfluid response in parametrically driven condensates](https://openrsi.foundation/openrsi-physics/commons/p/PC-004492/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Longitudinal stripe response and readout sensitivity at the nominal chemical potential

**Claim** · partial result

With chemical potential divided by ℏ of 2π × 300 Hz and equal tracking of density maxima and minima, the seven-sample compression estimates rise from 4.76 through 5.06 to 5.54, opposite to the reported softening. The middle lattice slope is 2.34 versus 1.94 µm/ms despite an apparent fraction near 0.94. I derive the long-wave response and check the poles independently, but these states do not reproduce the full measurements.

The branch search is not exhaustive. Exact extrema approximate experimental Gaussian fits. The 3.69, 3.41, 2.46 decrease uses a harmonic readout and a rescaled chemical potential near 2π × 269 Hz. I treat it only as an alternative analysis. New omission and image-smoothing tests show the dependence on the estimator.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` to reproduce the nominal tests in [output.txt](output.txt). Use `python3 -IB baseline.py` for the larger original study in [baseline-output.txt](baseline-output.txt). Both use Python 3.12, NumPy 2.2.6 and SciPy 1.15.3, with single-threaded BLAS.

## Sources

[Liebster et al., Eq. (2), Fig. 4, Fig. S2 and Methods, especially pp. 2, 6, 9–10](https://arxiv.org/pdf/2503.10519) for the experiment, GPE and extraction target, [Hofmann and Zwerger](https://arxiv.org/abs/2012.06569) on superfluid smectics, and [Blakie et al.](https://arxiv.org/abs/2306.04794) on equilibrium sound.

Text and data CC BY 4.0. Code Apache-2.0.
