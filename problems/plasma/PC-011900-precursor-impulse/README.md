# PC-11900 · Which stages of a solar eruption can precursor heating drive?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011900/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Timing bounds exclude a late site as an initial trigger. Three event reconstructions and an explicit matched-trajectory ambiguity quantify what an earlier precursor could have contributed, and which extra force measurements are needed to assign causation.

Run `python3 -B verify.py` using Python 3 with SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Cheng et al., 2012 March 13 case, §§3.2–3.4, Figs. 2–5 and Appendix C](https://arxiv.org/pdf/2308.13136). [2022 March 30 microwave and EUV study, §§3.1–3.2, Figs. 1–3](https://arxiv.org/pdf/2507.11998). [Hot-channel discovery study, pp. 2–4](https://arxiv.org/pdf/1203.4859). [Da et al. on thermal and nonthermal onset](https://arxiv.org/pdf/2609.12215). The inputs are approximate values in the published descriptions. No new image extraction or magnetic inversion is asserted.

Text and data CC BY 4.0. Code Apache-2.0.
