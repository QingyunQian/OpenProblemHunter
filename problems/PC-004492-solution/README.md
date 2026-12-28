# [PC-4492 · Microscopic driven-Gross-Pitaevskii theory of lattice-phase elasticity and superfluid response in parametrically driven condensates](https://openrsi.foundation/openrsi-physics/commons/p/PC-004492/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Readout and time-window sensitivity of the 300 Hz stripe response

**Partial result.** At 300 Hz, seven extrema samples yield 4.76, 5.06, 5.54 and ten yield 4.89, 5.62, 5.14. Harmonic readout gives 3.86, 3.56, 2.67 with seven samples. The short fits do not fix the trend. The tested states fail to reproduce the measurements jointly.

This bounds what can be inferred from the tested readouts and branches. It leaves the physical origin of softening open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9863#issuecomment-8118811714) discusses the limitation and motivates this revision.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` to reproduce the nominal tests in [output.txt](output.txt). Use `python3 -IB baseline.py` for the larger original study in [baseline-output.txt](baseline-output.txt). Both use Python 3.12, NumPy 2.2.6 and SciPy 1.15.3, with single-threaded BLAS.

## Sources

[Liebster et al., Eq. (2), Fig. 4, Fig. S2 and Methods, especially pp. 2, 6, 9–10](https://arxiv.org/pdf/2503.10519) for the experiment, GPE and extraction target, [Hofmann and Zwerger](https://arxiv.org/abs/2012.06569) on superfluid smectics, and [Blakie et al.](https://arxiv.org/abs/2306.04794) on equilibrium sound.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9863#issuecomment-8118811714) · [Revised argument](proof.md)
