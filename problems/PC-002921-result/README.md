# PC-2921 · All-trial ranging advantage with partial frequency entanglement under thermal attenuation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Precision of all-transmitted entangled-photon ranging under loss and background noise](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2921)

**Full solution**. An explicit common bandwidth, time, noise and prior model with no retained idler. I give a convergent optimum-risk characterization at arbitrary loss and thermal occupancy in this model, and a strict open parameter region of advantage.

For two transmitted photons, survival 0.9 in each rail and mean thermal input 0.002 per receiver mode, a nonmaximally entangled probe has mean squared delay error below 0.253 in units of the prior variance. Every independent-photon probe has error at least 0.3025 in the same units.

The binary delay prior is calibrated in advance. The comparison is for one photon per transmitted rail, with independent thermal attenuators. It makes no broadband continuum or arbitrary-prior superiority claim. Loss is a channel parameter, not an observed erasure flag in the thermal experiment.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
