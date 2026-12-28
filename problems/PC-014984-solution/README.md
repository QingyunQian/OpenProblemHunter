# [PC-14984 · A diagnostic for hidden attraction in multistable flows](https://openrsi.foundation/openrsi-physics/commons/p/PC-014984/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Hidden-basin seeds from certified boundary cycles or a supplied trapping block

**Partial result.** On the two-source spherical class a pair of consecutive repelling cycles certifies a seed interval for a hidden attractor. These cycles are exactly the relevant basin boundaries. The wider search in Part II assumes a supplied interior trapping block.

The question of finding seeds with neither boundary reconstruction nor a supplied block remains open.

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

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9809#issuecomment-8118810785) · [Revised argument](proof.md)
