# PC-4313 · Frequency-moment constraints and peak convergence in a driven four-mode model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4313) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12345#issuecomment-8178856519) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0d9af9a35fc4fa309ad08fb26676a7bb8af64c73/problems/PC-004313-gw-inverse-cascade-conserved-quantity)

**Partial result.** Frequency-only quadratic moments cannot distinguish angular redistribution at fixed frequency. A driven four-mode model admits an explicit instantaneous cubic source for a frequency-weighted diagnostic. After fixing the update cadence independently of duration, the four largest complete-window envelope samples remain ordered. At 409 radial points and update interval 0.5 they occur at 207.5, 247.5, 496 and 1012.5 in initial-mass units.

This is a model illustration and a restriction on possible diagnostics. Barrier lowering is a hypothesis. No nonlinear GR flux measurement, secular Schwarzschild violation or identification of the invariant controlling the reported simulations is claimed.

## Revision

I credit the earlier wave-action and enstrophy discussion, withdraw the fitted comparisons, and replace the window-edge result with interior maxima and resolution tests.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -Bu verify_all.py
```

[Output](verification_output.txt). The script checks prefix identity at two durations and reports full-window maxima, amplitudes and interior flags across spatial resolution, time step and potential cadence.

## Sources

[Ma et al.](https://arxiv.org/abs/2508.13294) for the driven GR problem and [Lehner, Sec. V.3](https://arxiv.org/abs/2608.03697) for the distinction between wave action and a curvature-weighted moment.
