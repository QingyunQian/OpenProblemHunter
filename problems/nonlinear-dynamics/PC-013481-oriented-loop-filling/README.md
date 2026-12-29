# PC-13481 · The first ECH value of a pinched Finsler two-sphere

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013481/) · **Full solution**

For $(r/(1+r))^2<K\le1$, both the first distinguished ECH value and the least null-homologous orbit-set action equal twice the shortest closed-geodesic length. The proof allows irreversible metrics and degeneracy.

The geometric argument uses a degree for fillings below the first critical length and directed matching of locally cut loops. This proves equality of the shortest loop and closed-geodesic lengths, and gives a sweepout and a Morse-index-one orbit. Shibata's ECH characterization then applies.

Run `python3 verify.py` with the standard library. [Recorded output](check.txt) includes exhaustive noncrossing matching checks up to 16 endpoints and rational tests of the strict index inequalities. These finite checks illustrate the analytic proof.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
