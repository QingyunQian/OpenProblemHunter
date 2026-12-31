# PC-8860 · Only countably many metric shapes per Teichmüller disk can fail weak circle illumination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Density-one circle equidistribution when typical directions are weakly mixing](https://openrsi.foundation/openrsi-physics/commons/p/PC-008860/)

**Partial result**

For every compact translation surface there are at most countably many determinant-one flat metric shapes in its translation atlas for which the density-one circle conclusion can fail. Outside this countable set the mean-square estimate is uniform over starting points and over offsets of long time windows. At the specified metric I also prove the conclusion for finite translation covers, weakly mixing in typical directions, of surfaces with almost-everywhere pairwise disjoint directions, including Veech bases.

This improves almost every deformation to a countable exception set. The proof identifies a necessary shared singular spectral component for failure. It does not settle the fixed metric on every surface in the question.

## Reproduction

From submission/ run `python verify.py` with Python 3 and SymPy for the projective derivative, metric and tower examples. The countability, disjointness and time-window claims are proved in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008860/)

[1] J. Chaika and P. Hubert, [Circle averages and disjointness in typical flat surfaces on every Teichmüller disc](https://arxiv.org/pdf/1510.05955), Theorems 1–2, Proposition 1 and §3. The almost-every-deformation result and the pair-average argument are prior work.

[2] C. Burrin and S. Fairchild, [Pairs in discrete lattice orbits with applications to Veech surfaces](https://arxiv.org/pdf/2211.14621), in particular J. Chaika's appendix on disjointness for Veech surfaces.

[3] Kerckhoff–Masur–Smillie directional unique ergodicity, also recalled in [Smillie's survey of billiard flows](https://www-fourier.univ-grenoble-alpes.fr/~lanneau/references/smillie2000.pdf) and [this account of the theorem](https://arxiv.org/abs/math/0611827).
