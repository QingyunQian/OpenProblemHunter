# PC-6821 · A reduced Bose-kernel rule for the cold-gear torque reversal

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006821/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For the 3 μm separation of Reid et al., a six-term approximation calibrated outside 150–190 K predicts a reversal around 173 K and reproduces the signed scales at all five intervening plot temperatures. A Blaschke-product bound and a tighter spectral residual control absolute error. The geometry enters through calibration responses.

Run `python3 -B verify.py` using Python 3 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Reid et al., Eqs. (1) and Figs. 8–9](https://arxiv.org/pdf/1708.01985) supply the thermal weighting and the full-wave reference ordinates.
* Related analytical limits include [self-propulsion](https://arxiv.org/abs/2405.15061), [self-torque](https://arxiv.org/abs/2412.03336) and [enclosing-cylinder configurations](https://arxiv.org/abs/2608.24967). Here material susceptibility is unrestricted but the fixed-device response must be calibrated. The plotted numbers are attributed to Reid et al. and remain subject to the source terms.

Text and data CC BY 4.0. Code Apache-2.0.
