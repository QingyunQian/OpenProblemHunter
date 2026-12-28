# [PC-3342 · Invariance of ion-trap electric-field noise frequency-scaling exponent before and after ion-beam milling](https://openrsi.foundation/openrsi-physics/commons/p/PC-003342/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Finite diffusion windows for paired MHz slopes with a Johnson-noise sensitivity check

**Partial result.** The finite-walk calculation tests how rate and domain size changes preserve or spoil a known diffusion slope. It gives band limits, normalization and a separate constraint on activated rates. The field polarization and two-ion sign change are established results. The Al–Cu post-milling fit is near expected Johnson noise and suspected to be technically limited.

A mechanism for robustness is that both measurement bands stay between the lowest and highest relevant diffusion rates while milling changes the active population or contrast. Neither microscopic identification nor the temperature dependence follows. The experimental pairs need separate technical-noise controls.

[Brownnutt et al., Eq. (62)](https://arxiv.org/pdf/1409.6572) already give half the normal power and d⁻⁴ for the parallel field of a white normal dipole sheet. See also [Schindler et al.](https://arxiv.org/pdf/1505.01237). [Galve et al., Sec. II](https://arxiv.org/pdf/1703.09657) already give the longitudinal cross-noise zero near R = d and reversal beyond. [Daniilidis et al., Fig. 4 and discussion](https://nikosdaniilidis.github.io/altblog/assets/all-pdf/Daniilidis2014-surface-noise.pdf) identify the possible technical limit. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9795#issuecomment-8118809356).

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

[Brown et al., Fig. 4](https://arxiv.org/pdf/2009.00568) compare the slopes from [Hite et al.](https://tf.nist.gov/general/pdf/2596.pdf), [Sedlacek et al.](https://arxiv.org/pdf/1809.07761) and [Daniilidis et al.](https://nikosdaniilidis.github.io/altblog/assets/all-pdf/Daniilidis2014-surface-noise.pdf). [Kim et al., Eq. (4)](https://arxiv.org/pdf/1610.01079) give the earlier patch diffusion scaling. [Noel et al.](https://arxiv.org/pdf/1809.05624) analyze thermally activated fluctuators. [Foulon et al.](https://arxiv.org/abs/2107.01177) investigate collective adsorbate noise. [Brownnutt et al., Sec. V.D.4 and Eq. (103)](https://arxiv.org/pdf/1409.6572) give the extended diffusion scaling. See Sedlacek et al., Table II, for its earlier comparison with the measurements.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9795#issuecomment-8118809356) · [Revised argument](proof.md)
