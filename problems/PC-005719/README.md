# PC-5719 · A driven dipolar density test and descriptive interpolation of two spinodal paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5719) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** An illustrative trapped dipolar evolution tests the three-mode diagnostic on a triad, stripe, peripheral and fading patterns. Interior paired RMS errors are 0.902° for the Landau width and 0.907° for a linear width. The terminal bend mainly defeats the empirical offset.

Descriptive model comparison only. Whether the two states coexist or merge smoothly near fading remains open. The driven patterns do not establish spontaneous phase selection.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9929#issuecomment-8115278641) identified the linear control, offset error and differing experimental parameters.

## Reproduction

Run `python3 verify.py` with NumPy. [Fit, endpoint errors and synthetic images](revised.txt). Run `python3 trap.py` with NumPy and SciPy for the [driven patterns](trap.txt).

## Sources

[Experiment](https://arxiv.org/abs/2608.20327), [TeGPE comparison, Fig. 6](https://arxiv.org/abs/2610.28621).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9929#issuecomment-8115278641) · [Revised argument](proof.md)
