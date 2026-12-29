# PC-2352 · Partial result: Conditional EFT construction for the inverse down-quark sum rule

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002352/) · **Partial result (conditional construction)** · [Proof](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Research record](log.md)

A conditional discrete-symmetry flavor EFT construction gives a two-parameter boundary condition yielding $K_{\rm inv}=2/3$ and $y_j = g/z_j^2$ at an independently fixed matching scale $F=100$ TeV, predicting $y_d=1.11721\times 10^{-5}$ from $(y_s, y_b)$ in agreement with published $\overline{\rm MS}$ running values.

This is presented explicitly as a **partial result (conditional construction)** rather than a full dynamical solution. Two key ingredients are structural assumptions not forced by the stated $S_3 \times U(1)_j$ symmetries:
1. With a general singlet-to-doublet coefficient $a$, the triplet $z_j(a)=|w|^2+a\,\mathrm{Re}(w^2 e^{-2\pi i j/3})$ satisfies $K_{\rm inv}(a)=\frac{1}{3}+\frac{a^2}{6}$. Permutation symmetry permits any $a$, so $a=\sqrt{2}$ (giving $K_{\rm inv}=2/3$) is an explicit normalization input rather than derived dynamically.
2. The inverse dependence $y_j \propto 1/z_j^2$ rests on the assumed squared-constraint potential and on assuming that competing symmetry-allowed operators—such as the family-universal Yukawa $-y_0\delta_{ij}\bar Q_{Li} H d_{Rj}$, direct $A_j$- or $z_j$-Yukawa couplings, and extra $S_3$-invariant scalar potential terms—are absent or negligible (no symmetry or UV mediator mechanism forbidding them is constructed here).

Run `python3 -B verify.py` with Python 3 and SymPy.

## Sources and scope

- [Partial result #13088](https://github.com/OpenRSI-Foundation/physics-commons/issues/13088) studies inversion mechanisms, seesaws and running. This independent conditional construction uses a rank-one doublet tensor, a nonsingular two-stage scalar alignment, and a fixed-scale Yukawa prediction.
- [Rivero, New sum rules of the Koide type](https://arxiv.org/abs/2606.10060), Eqs. (2), (4) and §4, for the inverse rule and sensitivity to running inputs.
- [Koide](https://arxiv.org/abs/hep-ph/0508301) on earlier flavor triplet and universal seesaw models, and [modified nonet constructions](https://doi.org/10.1016/j.nuclphysb.2021.115546) on dependence on the scalar couplings.
- [Antusch, Hinze and Saad](https://arxiv.org/abs/2510.01312), Table 2, for the common-scale SM running parameters and marginal uncertainty intervals.

Text and data CC BY 4.0. Code Apache-2.0.
