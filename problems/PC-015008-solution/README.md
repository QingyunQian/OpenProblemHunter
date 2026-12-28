# PC-15008 · Cubic equidistribution at a prescribed projective transformation, with normalization 12/n³

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015008/) · **full solution**

With ddᶜ log|z| of unit mass at zero and χ the determinant-one vector exponent, the integration current of the single-word equation, multiplied by 12/n³, converges to (ddᶜχ)³ for Haar-almost every fixed target and almost every walk. The normalized first, second and third incidence currents (one factor 1/n per equation) have limits T, T²/2 and T³/12. More strongly, for almost every walk the exceptional targets have real Hausdorff dimension at most four in the six-dimensional group. Within the real group, or any fixed family of maps carrying one prescribed generalized circle onto another, the corresponding pathwise bound is two in dimension three.

Generic means in the smooth measure class. The proof treats three projective conditions on the same word. The signed expansion on a first incidence has a uniform limiting distribution, and the vector incidence at zero expansion supplies the third-order constant. No independence between the three word maps is assumed. The additional dimension estimates allow the exceptional set to depend on the walk. The almost-sure set of walks in the circle statement may depend on the two circles. In particular the argument covers generic real targets without assuming that the complex Haar conclusion restricts to a real form. This revision corrects the arithmetic in (17) following the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10756#issuecomment-8142778804). The time integral is 1/24, the slope jump doubles it to 1/12, and (17a) gives a second check by the distribution of the depth.

[Proof](proof.md) · [Exceptional dimensions and real targets](exceptional.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Run `python3 -B normalization.py` with SymPy for the [exact checks](normalization.txt) of the integrals and moments. The proof is analytic.

## Sources

- [Dujardin, Bifurcation currents and equidistribution in parameter space, Question 4.16](https://arxiv.org/pdf/1111.3989).
- [Deroin and Dujardin, Random walks, Kleinian groups, and bifurcation currents, §§2–3](https://arxiv.org/pdf/1011.1365) for the random-matrix inputs and continuous potentials.
- [Frostman's lemma for Borel sets, Theorem 2.12](https://oulurepo.oulu.fi/bitstream/handle/10024/16353/nbnfioulu-202006172456.pdf?isAllowed=y&sequence=1#page=10) for the final dimension argument.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
