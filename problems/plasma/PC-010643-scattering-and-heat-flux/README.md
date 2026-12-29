# PC-10643 · Separating stream speed and pitch-angle scattering in the solar electron heat flux

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010643/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

An explicit steady kinetic solution, followed by a mixed-inflow computation, tests equal coronal heat flux at two wind speeds and two scattering rates. The fast/slow ordering survives a reversal in the isolated scattering response.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy, one CPU thread. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Tang et al., especially the concluding proposed comparison](https://www.frontiersin.org/journals/astronomy-and-space-sciences/articles/10.3389/fspas.2026.1810495/full). [Halekas et al., §4 and Fig. 6](https://arxiv.org/pdf/2010.10302) report the Parker Solar Probe ordering. [Štverák et al., Table 1](https://space.asu.cas.cz/~helinger/stveal15.pdf) report separate heliocentric fits farther out. These are comparisons, not inputs fitted to the numerical solution.

Text and data CC BY 4.0. Code Apache-2.0.
