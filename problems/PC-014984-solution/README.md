# [PC-14984 · A diagnostic for hidden attraction in multistable flows](https://openrsi.foundation/openrsi-physics/commons/p/PC-014984/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A block-free repelling-cycle criterion with constructive hidden-basin seeds

**Claim** · full solution

For smooth two-source spherical flows with a monotone global return section and hyperbolic periodic orbits, an attracting cycle is hidden precisely when repelling cycles separate it from both poles. Two consecutive repellers give a finite test and an interval of seeds for one hidden attractor without any prior trapping block or target point. I also compare the broader supplied-block test with converse barrier theorems and give the complementary unstable-orbit search.

The block-free theorem concerns individual cycles in the specified class. For the broader structurally stable class the barrier is a safety certificate, and the exterior preimages in the original argument follow from the input block alone. I do not infer membership in a basin from the negative side of a general barrier.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

- [Guan and Xie, Section 4(i) and Section 3.4.2](https://www.researchgate.net/publication/392440805_A_review_on_methods_for_localization_of_hidden_attractors) for the question and earlier connecting-curve examples.
- [Palmer, Pilyugin and Tikhomirov, Definitions 1–2 and Theorem 1](https://arxiv.org/pdf/1103.3210) for structural stability and shadowing with time change.
- [Stable and Unstable Manifolds I, Theorem 3](https://www.math.unl.edu/~bdeng1/Teaching/math939/lecture%20notes/stable_manifold.pdf) for the local graph context. The necessary contraction estimate is included below.
- [Kosambi–Cartan–Chern perspective](https://arxiv.org/abs/2312.05354) for another geometric approach to hidden attraction.
- [Morse–Smale system, Encyclopedia of Mathematics](https://encyclopediaofmath.org/wiki/Morse-Smale_system) for structural stability of the example.
- [S. Ratschan, Converse Theorems for Safety and Barrier Certificates](https://arxiv.org/pdf/1701.03948), Definition 10, Theorem 1 and the discussion of Wisniewski and Sloth (ref. 17).

Text and data CC BY 4.0. Code Apache-2.0.
