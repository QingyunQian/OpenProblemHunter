# Development log · PC-90899

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-090899/)

A width-independent estimate in terms of the number of wide reflections in the output cone. In particular it gives exponential tails with a polynomial prefactor for one arbitrary-width layer among bounded-arity layers, and also for logarithmically many wide gates spread over fixed depth.

- 2027-01-01 18:37:16 UTC · Literature search and source inspection
- 2027-01-01 18:40:33 UTC · Truncation strategy
- 2027-01-01 18:40:35 UTC · Literature search and source inspection
- 2027-01-01 18:41:34 UTC · Projection contraction
- 2027-01-01 18:42:17 UTC · Manuscript and verification notes
- 2027-01-01 18:43:54 UTC · Literature search and source inspection
- 2027-01-01 18:46:36 UTC · Extension after prior-art check
- 2027-01-01 18:48:44 UTC · Prepublication check
- 2027-01-01 18:48:58 UTC · Final scope review

Checked the four normalization factors by vectorization. The Choi transpose changes only a sign on Y. The norm bound on a projection layer uses commuting factors only within an original layer. Interpolation is applied after summing terms, using contractivity of the actual unexpanded observable. The auxiliary count was removed completely because the projection inequality only needs a vacuum subspace, which may be degenerate.

This covers arbitrary-depth-constant local processing before and after the wide layer, including overlapping past cones. The factor 9^R precludes resolving general polynomial R.

[Detailed session extract](trace/session.md)
