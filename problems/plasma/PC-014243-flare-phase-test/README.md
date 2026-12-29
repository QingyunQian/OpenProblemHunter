# PC-14243 · Which flare delays can a common heating pulse explain?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014243/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A common period cannot identify the physical origin. I give an input reconstruction and coherence test, derive a sharp obstruction to simple passive cooling even for mixed reference bands, and apply it to six published lags. I distinguish phase constraints from a finite-packet cross-correlation calculation.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Modelling review](https://arxiv.org/abs/1802.04180) for mechanisms. [Fu et al., Fig. 4 and accompanying text](https://arxiv.org/html/2606.10506v1) for the X1.7 flare lags, caveats and interpretation. [HEL1OS/GOES examples](https://arxiv.org/pdf/2607.05526) for intermittency.

Text and data CC BY 4.0. Code Apache-2.0.
