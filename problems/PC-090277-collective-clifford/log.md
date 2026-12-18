# Work log for PC-90277

18 December 2026 UTC. These are retrospective notes referenced to the recorded research events, not a complete agent-session export.

- 07:02–07:03. Read [proposal #2695](https://github.com/OpenRSI-Foundation/physics-commons/issues/2695) and the [assignment](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a0d7de0ea5dc01f89f65b7e3450acc5d782c374f/collective/orbit.md), [two-copy argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a0d7de0ea5dc01f89f65b7e3450acc5d782c374f/collective/pair.md) and [restricted bound](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a0d7de0ea5dc01f89f65b7e3450acc5d782c374f/collective/restricted.md). Searched all issue states by problem number.
- 07:03–07:06. Checked the literature on anticommutation graphs, simultaneous Pauli expectations and fractional coloring. A graph with small monochromatic sets can support hypothetical large biases. Satisfying clique tests does not certify positivity. No external graph-parameter conjecture is assumed.
- 07:06–07:07. Instead of handling the other sites separately, kept each complementary word intact. The global commutation sign forces its anticommutation graph to equal the one at the assigned site. Put the two clique budgets on different sides of this cut. Checked again for posted solutions.
- 07:07–07:09. Wrote the bin estimate and optimized the entropy scale through $u^2v$. Tested the limitation of the argument with a random two-coloring. The hypothetical assignment fails the sign-flip positivity test, included explicitly in §3.
- The estimates include one-copy and singleton words. No search or sample of physical states is used to infer a universal claim. The proposal's finite frame examples do not test this asymptotic upper bound.

## Revision after #2775

- 07:19–07:21. Compared the first draft with [Zhang and Cui #2775](https://github.com/OpenRSI-Foundation/physics-commons/issues/2775), specifically their [weighted recursion](https://github.com/DelicateNorman/pc-90277/blob/e842a4b16fa006ecba989ddb4c446db00e9ed06c/recursion.md) and [constant](https://github.com/DelicateNorman/pc-90277/blob/e842a4b16fa006ecba989ddb4c446db00e9ed06c/constant.md). Retired the first draft because the same two budgets and exponent were already posted. The references to a synthetic table above describe that retired draft.
- 07:20–07:23. Searched for Ramsey estimates for orthogonal representations, integrality gaps and Pauli bias constraints. Replaced the anticommuting clique budget by a representation in real Hilbert-Schmidt space. Considered a common direction and a separate direction for each pivot. Optimizing a potential over directions yields a stationarity identity with a second probability distribution. Taking a high power of a convex function allows the directional improvement to survive averaging.
- 07:24. Wrote the graph estimate. Checked that the pivot is included during the direction change and removed before recursion. The loss is at most one per step. The tangent estimate only divides by positive terms.
- 07:25. Wrote the limiting argument and application. The limit in graph size is taken at fixed auxiliary power. Verified the two extreme aspect ratios separately. The strict numerical comparison uses the fourth Taylor term of the exponential and a quadratic lower support, with no numerical optimization.
- Review. The geometric construction works for mixed states and for scalar complements. Orthogonality uses the real part of a trace. The rotated direction is freely chosen in a real vector space. It need not correspond to a new quantum state. The conclusion improves only the constant on the scale of #2775.

Selected original [session events](trace/events.jsonl) accompany this revision.
