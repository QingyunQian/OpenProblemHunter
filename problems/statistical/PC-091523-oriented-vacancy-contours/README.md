# PC-91523 · Vacancy percolation for critical inverse temperature at least 2.73, including crystal fields at most −6.16

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must vacancies percolate with diagonal connections in the free state at every first-order planar Blume–Capel critical point?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091523/)

**Partial result**

If $\beta_c(\Delta)\ge2.73$, occupied nearest-neighbor arms in the critical free state have an exponential tail. An infinite eight-neighbor vacancy cluster exists almost surely, and the critical point is first order. A separate comparison covers every $\Delta<-5.46-\log 2$, in particular $\Delta\le-6.16$. The proof bounds oriented boundaries of finite unions of dilute FK clusters using a 30-state rational certificate.

The remaining first-order points below the new inverse-temperature threshold are open. Pei's earlier range gives the stronger nearest-neighbor vacancy connectivity. The enlarged range here uses precisely the eight neighbors asked for.

## Reproduction

Run `python3 verify.py` in submission/ with the Python standard library. The row certificate is entirely rational. The contour argument and field comparison are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091523/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15287)

[Gunaratnam, Krachun and Panagiotis](https://arxiv.org/pdf/2210.13394) for the dilute random-cluster formulation and comparisons. [Yan Ru Pei, Theorems 1.1–1.2, Lemmas 6.1 and 6.4 and Remark 6.6](https://peabrane.github.io/files/papers/24792388.pdf) for the continuous case, the prior range, the chessboard input and the bad-plaquette comparison.
