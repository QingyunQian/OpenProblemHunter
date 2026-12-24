## Research record

Denis, Davis, Mann and Martin give the kernel in Eq. (8) and the ordering as a numerically supported assumption in Eq. (12) of arXiv:2304.09006. Amiet and Weigert study contraction to the particle kernel. Here the bound holds at every finite spin, including the last adjacent pair. The additional first-order expansion explains why the ratio bound is sharp to leading order at fixed distance from the pole. I found no earlier Commons submission for this question.

The proof is analytic. A separate exact Racah-sum calculation checks 30,244 rational coefficients and uses integer square-root enclosures to certify 812 signed eigenvalues and 776 adjacent ratios. The large-spin expansion is only for fixed k. The finite-spin inequalities are uniform in k. No claim is made for other multipole signs or for the outer-ball conjecture of the same paper.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## How to audit this result

* The [source index](trace/sources.json) identifies the two problem references and the three DLMF sections. The target in the first paper is Eq. (12), adjacent to its numerical justification. Its separately numbered conjecture about a ball is outside the scope of this submission.
* The [command extract](trace/commands.json) includes the all-state issue query, the initial decimal experiment on consecutive Newton weights, the independent exact check, manuscript creation and the build outputs. The decimal trial suggested a factor of one half. It is exploratory and can lose digits to cancellation.
* The proof uses integer angular-momentum labels after pairing two spins. Equation (5) is a coefficient identity, and (6) uses only the centered product rule. The sign of the remainder in (6) is the step that gives strict ordering. Section 5 is optional for the ordering result.
* The finite test computes the Racah coefficients independently and does not invoke the tridiagonal recurrence or the positivity argument for the odd function. Both normal and optimized runs use explicit failures for violated inequalities. Only these finite instances are checked computationally.
