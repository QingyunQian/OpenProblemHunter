# PC-13477 · Rank-two torsion via a resolution by cusp links

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013477/) · **Full solution**

The kernel of the sum from marked-corner line cochains to the rank-two dual-spine complex is the signed super-Ptolemy face complex. Its torsion and two basis factors give the claimed polynomial up to \(\pm t^k\). The proof covers trivial twisted cusp characters by a separate vanishing argument.

Run `python3 verify.py` with the standard library. The arithmetic check exercises all 4096 local endpoint sign choices, face reversals, the six choices of common edge and the torus basis change. The argument for arbitrary triangulations is analytic.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
