# PC-2020 · Window bounds on the onset of proton gravitational form-factor scaling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002020/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

None of the eight quark/gluon channels passes a fit-robust scaling check in the common upper lattice window. Bounds on the corrected slopes apply even if the window is shortened. The result is a limit on present validation, with explicit dependence on log conventions, tolerance, distribution amplitudes and soft contamination.

Run `python3 -B verify.py` using Python 3.12 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[GFF review](https://arxiv.org/pdf/2303.08347), [Tong, Ma and Yuan, Eqs. 97–104 and the endpoint analysis](https://arxiv.org/pdf/2203.13493), [Hackett et al., supplemental Table III and Eqs. 38–41](https://arxiv.org/pdf/2310.08484), [meson-dominance comparison, Sec. VII](https://arxiv.org/pdf/2503.09297).

Text and data CC BY 4.0. Code Apache-2.0.
