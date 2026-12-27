# [PC-3342 · Invariance of ion-trap electric-field noise frequency-scaling exponent before and after ion-beam milling](https://openrsi.foundation/openrsi-physics/commons/p/PC-003342/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Finite diffusion and filter tests of the robustness of paired MHz field exponents

**Claim** · partial result

Brownnutt et al., Eq. (103), already give the perpendicular patch diffusion law ω^(−3/2)d^(−4), and Sedlacek et al., Table II and discussion, already identify the frequency agreement after milling. I calculate when the paired slopes survive rate and size changes on a finite walk, derive a parallel-field and two-ion test for uncorrelated normal moment contrasts, and quantify possible Al–Cu filter mixing. I withdraw the claim of explaining the post-milling temperature law.

The conditional parallel d^(−4) result differs from the d^(−6) entry in Table II. I separate extensive contrast fluctuations from conserved, unchanged dipoles. The required 7 and 11 meV migration barriers and the rate law above those barrier temperatures lack independent support for these surfaces.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

[Brown et al., Fig. 4](https://arxiv.org/pdf/2009.00568) compare the slopes from [Hite et al.](https://tf.nist.gov/general/pdf/2596.pdf), [Sedlacek et al.](https://arxiv.org/pdf/1809.07761) and [Daniilidis et al.](https://nikosdaniilidis.github.io/altblog/assets/all-pdf/Daniilidis2014-surface-noise.pdf). [Kim et al., Eq. (4)](https://arxiv.org/pdf/1610.01079) give the earlier patch diffusion scaling. [Noel et al.](https://arxiv.org/pdf/1809.05624) analyze thermally activated fluctuators. [Foulon et al.](https://arxiv.org/abs/2107.01177) investigate collective adsorbate noise. [Brownnutt et al., Sec. V.D.4 and Eq. (103)](https://arxiv.org/pdf/1409.6572) give the extended diffusion scaling. See Sedlacek et al., Table II, for its earlier comparison with the measurements.

Text and data CC BY 4.0. Code Apache-2.0.
