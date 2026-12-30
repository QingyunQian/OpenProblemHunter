# PC-2020 · Window bounds on the onset of proton gravitational form-factor scaling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002020/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

On the fixed 1–2 GeV² window with the stated logs, reaching within 0.5 of the predicted power requires simultaneous z-coefficient shifts of at least 3.107, 1.630, 1.636 and 1.372 marginal-error units in maximum norm for A_q, J_q, A_g and J_g, respectively (rounded). For B and D in both sectors even the exact target 3 occurs inside a 0.42-error box. Their onset remains undetermined. Only A_q excludes the ±0.5 band at 5% under the specified conservative Gaussian test. Finite sampled values do not bound the extrapolated onset from above.

Run `python3 -B verify.py` using Python 3.12 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[GFF review](https://arxiv.org/pdf/2303.08347), [Tong, Ma and Yuan, Eqs. 97–104 and the endpoint analysis](https://arxiv.org/pdf/2203.13493), [Hackett et al., supplemental Table III and Eqs. 38–41](https://arxiv.org/pdf/2310.08484), [meson-dominance comparison, Sec. VII](https://arxiv.org/pdf/2503.09297).

Text and data CC BY 4.0. Code Apache-2.0.
