# [PC-5995 · Quartic frequency scaling of mean multidimensional saddle activation barriers beyond the extreme-value tail in structural glasses](https://openrsi.foundation/openrsi-physics/commons/p/PC-005995/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Quartic assignment can reverse the drift in a pinned soft-spin glass

**Partial result.** In paired saddle searches the most-to-least stable ratio of mean barrier divided by fourth power of mean frequency changes from 0.951 and 0.940 at sizes 5 and 7 to 1.075 and 1.042 on swapping the two quartic assignments. A uniform quartic gives about 0.986 at each size. The direction of drift is model dependent.

Finite pinned lattice benchmark only. The small frequency range gives no basis for choosing a universal exponent.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9236#issuecomment-8107191938) reported the quartic reversal and the failed uniform quench, both reproduced here.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Predicting activation-barrier and plasticity-onset statistics in a model of glasses](https://arxiv.org/abs/2610.09619), Eq. (9), Fig. 4 and the site-response mode search. The mean-field study compares different coupling scales.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9236#issuecomment-8107191938) · [Revised argument](proof.md)
