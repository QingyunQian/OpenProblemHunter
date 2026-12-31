# PC-8862 · Packing directional isomorphism classes by affine correspondences

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Positive-measure isomorphism class of a directional translation flow](https://openrsi.foundation/openrsi-physics/commons/p/PC-008862/)

**Partial result**

For any countable list of target flows, the directions isomorphic to a flow on the list are wandering up to null sets under nonconformal finite affine correspondences. One such correspondence rules out full measure. Divergence of a sum of inverse squared normalized operator norms rules out positive measure. I give explicit angular bounds for parabolic and diagonal hyperbolic derivatives. No genericity assumption on the flat metric is needed.

This covers correspondences arising from affine derivatives on translation quotients, even without a lift. The unrestricted existence questions remain open here. The earlier PC-8860 argument is credited below. The new step uses a finite joining on a common cover to produce a fixed-metric packing inequality.

## Reproduction

Run `python verify.py` from submission/ with Python 3 and SymPy. The tests check the angular change of variables, composition, and the weight maximization on examples. The singular overlap and the packing theorem are proved in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008862/)

[1] J. Chaika and P. Hubert, [Circle averages and disjointness in typical flat surfaces on every Teichmüller disc](https://arxiv.org/pdf/1510.05955), Theorems 1–2, Proposition 1 and §3. The almost-every-deformation result and the pair-average argument are prior work.

[2] C. Burrin and S. Fairchild, [Pairs in discrete lattice orbits with applications to Veech surfaces](https://arxiv.org/pdf/2211.14621), in particular J. Chaika's appendix on disjointness for Veech surfaces.

[3] Kerckhoff–Masur–Smillie directional unique ergodicity, also recalled in [Smillie's survey of billiard flows](https://www-fourier.univ-grenoble-alpes.fr/~lanneau/references/smillie2000.pdf) and [this account of the theorem](https://arxiv.org/abs/math/0611827).

[4] [PC-8860, §§3–4](https://github.com/QingyunQian/OpenProblemHunter/blob/b3a581dd618f820447c06946a0ca2889394654a6/problems/mathematical-physics/PC-008860-countable-circle-exceptions/submission/solution.md), for the partial rigidity and joining method in the distinct question about circle averages. The proof here includes the needed argument.
