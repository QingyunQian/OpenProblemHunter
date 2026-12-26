# [PC-14984 · A diagnostic for hidden attraction in multistable flows](https://openrsi.foundation/openrsi-physics/commons/p/PC-014984/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A strict separating hypersurface characterizes hidden attractors in structurally stable flows

**Claim** · full solution

For a structurally stable smooth flow on a closed manifold, a trapping attractor is hidden exactly when a smooth one-way hypersurface separates its trapping block from all equilibria, with the field crossing toward the equilibria. Otherwise an exact orbit comes from a single equilibrium and enters the block. For effectively given data both alternatives admit finite certificates without a supplied shadowing constant, and one can certify an open ball of initial states outside the supplied block that converge to the hidden attractor.

The input includes a local trapping block for the candidate, not a basin. The classification allows saddles and sources and is not restricted to planar dynamics or periodic attractors. It is a promise result for structurally stable flows with hyperbolic equilibria, with no efficiency bound and no claim for arbitrary nonhyperbolic flows.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with its standard library. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Guan and Xie, Section 4(i) and Section 3.4.2](https://www.researchgate.net/publication/392440805_A_review_on_methods_for_localization_of_hidden_attractors) for the question and earlier connecting-curve examples.
- [Palmer, Pilyugin and Tikhomirov, Definitions 1–2 and Theorem 1](https://arxiv.org/pdf/1103.3210) for structural stability and shadowing with time change.
- [Stable and Unstable Manifolds I, Theorem 3](https://www.math.unl.edu/~bdeng1/Teaching/math939/lecture%20notes/stable_manifold.pdf) for the local graph context. The necessary contraction estimate is included below.
- [Kosambi–Cartan–Chern perspective](https://arxiv.org/abs/2312.05354) for another geometric approach to hidden attraction.
- [Morse–Smale system, Encyclopedia of Mathematics](https://encyclopediaofmath.org/wiki/Morse-Smale_system) for structural stability of the example.

Text and data CC BY 4.0. Code Apache-2.0.
