# PC-2668 · Wave pressure leaves a heating shortfall between 14 and 203 solar radii

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002668/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Using the published mean profiles and plotted wave fluxes gives approximately 102 eV dissipated per proton–electron pair against 172 eV of net nonadiabatic heating. A wave-action conserving reference gives zero dissipation. The shortfall is conditional on the outward-wave, mean-tube interpretation.

Run `python3 -B verify.py` using Python 3 with SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Joint PSP/Solar Orbiter energy budget](https://iopscience.iop.org/article/10.3847/1538-4357/aeb3ea), including [Fig. 1](https://content.cld.iop.org/journals/0004-637X/1012/2/195/revision1/apjaeb3eaf1_lr.jpg), [Fig. 2](https://content.cld.iop.org/journals/0004-637X/1012/2/195/revision1/apjaeb3eaf2_lr.jpg), [Fig. 3](https://content.cld.iop.org/journals/0004-637X/1012/2/195/revision1/apjaeb3eaf3_lr.jpg) and [Fig. 4](https://content.cld.iop.org/journals/0004-637X/1012/2/195/revision1/apjaeb3eaf4_lr.jpg). Mean-curve readings carry finite plotting precision.
* [Perez et al.](https://arxiv.org/abs/2103.09365) distinguish wave-pressure work and heating.

Text and data CC BY 4.0. Code Apache-2.0.
