# PC-3167 · Hall entry, tearing and flux transfer in a weakly ionized plasmoid chain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003167/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For a friction-dominated sheet the leading Hall entry parameter is independent of sheet length. The same parameter controls the inner layer of a growing tearing mode only if its own clock is intermediate. A six-field spectral calculation checks the predicted similarity. Net flux transfer follows the connecting saddle and a signed storage and supply budget. The analysis specifies the local transport and geometry needed to turn the scalings into an absolute rate.

Run `python3 -B verify.py` using Python 3.12, NumPy and SciPy with BLAS threads set to one. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Ji et al., coupling regimes and open multiscale problem](https://arxiv.org/pdf/2202.09004), [Malyshkin and Zweibel, Sec. 4 and Eq. 72](https://arxiv.org/pdf/1105.1559), [Pucci et al., tearing with friction](https://arxiv.org/pdf/2006.03957), [Jara-Almonte et al., kinetic results](https://w3.pppl.gov/~hji/paper/Jara-Almonte19.pdf), [Wang et al., three-fluid equations and parameter scan](https://arxiv.org/html/2602.23683v2).

Text and data CC BY 4.0. Code Apache-2.0.
