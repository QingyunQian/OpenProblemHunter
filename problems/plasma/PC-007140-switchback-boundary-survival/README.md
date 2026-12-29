# PC-7140 · Switchback survival from a pair of dispersive current layers and a flux budget

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007140/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

I derive an exact planar Hall evolution, a two-edge loss-of-reversal criterion and a separate condition for erosion of connected flux. In the calculated case the reversal disappears while the total disturbance energy stays constant. Reconnection duty thresholds for three observed switchbacks span over two orders of magnitude.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Badman et al.](https://arxiv.org/abs/2601.04165) for observed switchback properties. [Mallet et al., Sections 2–3](https://arxiv.org/html/2607.02709v1) review growth, dispersion, instabilities and reconnection, including the earlier dispersive time estimate. [Bizien et al., Fig. 6](https://arxiv.org/pdf/2310.12134) discuss normal uncertainty and thickness. [Suen et al., Eq. 8 and Table 4](https://arxiv.org/pdf/2305.06035) supply the flux diagnostic and three event data sets.

Text and data CC BY 4.0. Code Apache-2.0.
