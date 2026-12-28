# PC-6282 · BQP-hardness at SU(2) level three for single-knot surgery, including integral homology spheres

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006282/) · **full solution**

Yes, already for k = 3 and a single zero-framed knot. A classical polynomial-time reduction gives |Z| > 0.8 on YES and |Z| < 0.2 on NO under the specified cap-weighted surgery normalization. Thus even constant accuracy suffices. A second construction restricts to one smoothly slice knot. For either fixed unit framing its surgery is an integral homology sphere bounding a smooth contractible four-manifold, with |Z| > 0.65 versus |Z| < 0.002. For zero framing on the slice knot, Z is real nonnegative with Z > 0.9 versus Z < 0.002.

I compile in the spin-1 Fibonacci sector, use the Jones-polynomial permutation correction at the cap end to make one component, and impose odd cap count and zero writhe. The parity identity aligns the two dimension-φ colors, giving Z = (1 + φ^(n+1) a_X)/(1 + φ^(n+1)). All caps are included. No genus-to-surgery loss enters. For the additional promises I join the plat to a rotated inverse sharing exactly one vacuum pair. This converts the spin-1 amplitude to its absolute square up to an explicit crossing phase, keeping the color prefactor bounded away from zero. See slice.md for the construction and checkplat.py for the finite cross-checks.

[Proof](proof.md) · [Slice-knot and integral homology sphere cases](slice.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

* [FLW] M. Freedman, M. Larsen and Z. Wang, [The two-eigenvalue problem and density of Jones representation of braid groups](https://arxiv.org/abs/math/0103200), Section 6, Theorem 6.2.
* [F] L. Hormozi, G. Zikos, N. Bonesteel and S. Simon, [Topological Quantum Compiling](https://arxiv.org/abs/quant-ph/0610111), SU(2) at level three and the spin-1 Fibonacci sector. For the twists see [Sullivan, Iadecola and Williamson](https://arxiv.org/abs/2010.15127), Appendix C, SU(2) anyon layers.
* [K] G. Kuperberg, [How Hard Is It to Approximate the Jones Polynomial?](https://theoryofcomputing.org/articles/v011a006/v011a006.pdf), p. 206, pure-braid permutation correction.
* [AA] D. Aharonov and I. Arad, [The BQP-hardness of approximating the Jones Polynomial](https://arxiv.org/abs/quant-ph/0605181), local compilation and plat encoding.
* [Alagic et al.](https://arxiv.org/abs/1003.0923) and [Garnerone et al.](https://arxiv.org/abs/quant-ph/0703037), for the distinction between input models. The cap-weighted estimator used in the proof is the one defined in PC-6282.
* [Etnyre and Tosun, p. 3](https://etnyre.math.gatech.edu/preprints/papers/SmoothSymplecticEmbeddings.pdf) for the classical slice-disk exterior and meridian-handle construction.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
