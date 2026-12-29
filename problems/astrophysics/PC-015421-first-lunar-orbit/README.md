# PC-15421 · Bounds on the first lunar orbit from tidal action and spin energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015421/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The early fossil-figure branch allows both a near-Roche origin and a ten-radius start. I derive the exact migration integral, a lag-independent heat constraint and a small-inclination comparison. A sensitivity test gives disjoint total tidal heat ranges for the two starts even with uncertain spin inertia and figure distance. The available record does not measure that heat separately.

Run `python3 -B verify.py` using Python 3 with SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Gammie et al.](https://arxiv.org/pdf/1607.02132) on magnetic decoupling. [Kegerreis et al.](https://arxiv.org/pdf/2210.01814) on immediate satellite formation. [Downey et al., Sections 3–4 and Fig. 6](https://arxiv.org/pdf/2209.00935) on the fossil figure, inclination and lunar cooling. [Ward, Canup and Rufu](https://arxiv.org/abs/2005.00587) on evection and escape. [Madeira et al., Table 1 and Fig. 6](https://arxiv.org/pdf/2412.01361) on volatile loss. [van Dijk et al.](https://arxiv.org/pdf/2511.00952) on atmospheric and interior feedback.

Text and data CC BY 4.0. Code Apache-2.0.
