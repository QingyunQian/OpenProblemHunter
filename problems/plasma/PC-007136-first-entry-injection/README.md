# PC-7136 · A conservative first-entry source for kinetic particles in MHD reconnection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007136/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Use the flux of fresh thermal plasma into an active exhaust and a species-specific, probability-weighted distribution of kinetic entry events. The construction gives the location, time, number, energy measure and conservative backreaction, with a concrete weak-guide electron–proton prescription based on published 3D kinetic calculations.

Run `python3 -B verify.py` using Python 3.12, standard library only. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Zhang et al., 3D electron–ion PIC, pp. 2–4](https://xiaocanli.github.io/assets/pdf/Zhang2021Efficient.pdf), [injection review, Secs. 2.3 and 3.1](https://arxiv.org/pdf/2506.19938), [MHD–guiding-center method](https://arxiv.org/abs/2510.15156), [continuous seeding example](https://arxiv.org/pdf/2605.15068), [sheet-ensemble modeling](https://arxiv.org/pdf/2610.07160).

Text and data CC BY 4.0. Code Apache-2.0.
