# [PC-3342 · Invariance of ion-trap electric-field noise frequency-scaling exponent before and after ion-beam milling](https://openrsi.foundation/openrsi-physics/commons/p/PC-003342/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Diffusion across dipole contrasts preserves the MHz slope while the temperature law changes

**Claim** · full solution

I give a finite diffusion model with no fitted spectral exponent. Changing from broadly distributed migration barriers to a narrow family gives pre-treatment T to the 3/2 power and post-treatment activation at half the migration barrier, plus floors, with room-temperature field exponents differing by less than 0.002 in the worked comparisons. I derive a competing single-attempt-time bound and quantify how filter noise affects the Al–Cu inference.

An explanation consistent with the published fit summaries. The data do not uniquely identify the moving defects or filter fraction. Densities, dipole contrast and barrier populations are model inputs or calibrations. The in situ and ex situ Au experiments and the Nb frequency and temperature traps are kept distinct.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Brown et al., Fig. 4](https://arxiv.org/pdf/2009.00568) compare the slopes from [Hite et al.](https://tf.nist.gov/general/pdf/2596.pdf), [Sedlacek et al.](https://arxiv.org/pdf/1809.07761) and [Daniilidis et al.](https://nikosdaniilidis.github.io/altblog/assets/all-pdf/Daniilidis2014-surface-noise.pdf). [Kim et al., Eq. (4)](https://arxiv.org/pdf/1610.01079) give the earlier patch diffusion scaling. [Noel et al.](https://arxiv.org/pdf/1809.05624) analyze thermally activated fluctuators. [Foulon et al.](https://arxiv.org/abs/2107.01177) investigate collective adsorbate noise.

Text and data CC BY 4.0. Code Apache-2.0.
