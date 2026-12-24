# [PC-5741 · Alternating-sign conjecture for the double expansion in chemical potential and energy of the superfluid phonon forward amplitude](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5741)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## All-order alternating signs from a coefficientwise crossed-pole bound

**Full solution.** I prove Eq. (4.45) of Hui et al. for every n ≥ 2 and k ≥ 1. More quantitatively, after removing λ/M^(2n), the sign-corrected coefficient is at least 2^(2−n) times binomial(n+k−1,k−1). The same identity gives the exact even/odd behavior at k = 0.

The argument concerns the tree-level expansion about zero density and zero energy in the stated scalar model. The crossed denominator is controlled coefficient by coefficient, with an explicit strict bound.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Hui, Kourkoulou, Nicolis, Podo and Zhou, S-matrix positivity without Lorentz invariance, Eqs. (4.8)–(4.11), (4.27), (4.44)–(4.46) https://arxiv.org/abs/2312.08440

Text and data CC BY 4.0. Code Apache-2.0.
