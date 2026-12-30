# PC-7140 · Switchback survival from a pair of dispersive current layers and a flux budget

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007140/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A common test for reversal of the mean field compares surviving area times the largest Hall-induced projection deficit with unity. For the three Suen events over a further 0.2 au, a fixed 3% active fraction exhausts Event 1 and leaves a reversed center in Events 2 and 3 for either 0.1 or 1 nT background normal. The no-erosion envelope loses every reversal for T above 2/pi. The full planar Hall calculation also exhibits loss of reversal with conserved global energy. The active fraction and background normal are assumed. See the joint decision test in the proof for the limits of this planar closure.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Badman et al.](https://arxiv.org/abs/2601.04165) for observed switchback properties. [Mallet et al., Sections 2–3](https://arxiv.org/html/2607.02709v1) review growth, dispersion, instabilities and reconnection, including the earlier dispersive time estimate. [Bizien et al., Fig. 6](https://arxiv.org/pdf/2310.12134) discuss normal uncertainty and thickness. [Suen et al., Sections 3.1–3.3, Eq. 8 and Table 4](https://arxiv.org/pdf/2305.06035) supply the flux diagnostic and three event data sets.

Text and data CC BY 4.0. Code Apache-2.0.
