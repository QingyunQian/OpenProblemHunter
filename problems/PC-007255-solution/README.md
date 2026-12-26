# [PC-7255 · Uniqueness of geodesic-flow invariant probabilities with uniform position marginal in dimensions ≥ 3](https://openrsi.foundation/openrsi-physics/commons/p/PC-007255/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Ergodic geodesic flows with singular uniform-projection measures in every dimension at least three

**Claim** · full solution

No. In every dimension at least three, two products of a surface with a flat torus can be glued so that Liouville-almost every geodesic has rank one, yet almost every position lies on a circle geodesic of the same fixed length. The circle velocities carry a singular invariant probability with normalized volume as position marginal.

The examples are smooth, compact, connected and nonpositively curved. They contain zero-curvature planes and leave open the strictly negatively curved special case. The singular probability need not be ergodic, as allowed in the question.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 and SymPy 1.14.0. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Han, Problem 1 and Section 4](https://arxiv.org/pdf/2611.18817) for the projection problem and the distinction from strictly negative curvature.
- [Gromov, Manifolds of negative curvature, Section 5.1](https://www.ihes.fr/~gromov/wp-content/uploads/2018/08/321.pdf) for the geometry of gluing surface–circle products.
- [Constantine, Lafont, McReynolds and Thompson, Fat Flats in Rank One Manifolds, proof of Theorem 5.1(3)](https://people.math.osu.edu/lafont.1/MMJ-2019.pdf) and [Verjovsky, Eq. (2)](https://arxiv.org/pdf/2611.02106) for the classical regular-set ergodicity criterion.

Text and data CC BY 4.0. Code Apache-2.0.
