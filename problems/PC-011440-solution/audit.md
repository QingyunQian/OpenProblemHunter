# Checks and scope

* [verify.py](verify.py) uses exact decimal strings and Gaussian rational expressions. All six upper-triangular entries are in the order $`01,02,03,12,13,23`$ with indices from zero. It fills in the conjugate entries before taking the trace.
* The quaternion norm enters the white-noise term. The rank-one term already contains this factor through the norm of $`w`$. In particular the unused trace is exactly $`1-q`$.
* The transpose operation swaps the low bits of the row and column indices. The eigenvalue margin applies to the **unnormalized** residual and its partial transpose.
* No local filtering, postselection, discarded outcome, ancillary shared entanglement or multiple-copy model is used.
* The proof invokes the two December 2026 preprints linked in [the references](README.md) as mathematical inputs, including their computer-assisted results. The small script verifies the reduction for this state. It does not independently repeat the general proofs in those papers.
* The statistical interpretation of the experimental estimate, and the behavior in the broadcast network, are outside the claim.

## Independent finite checks for the additional bounds

* [Method and proof](robustness.md) give the two convex families and the reduction to the tests appended to `verify.py`. All strict matrix inequalities use the leading principal minors of the actual Hermitian matrices. The checker uses exact rational squares for norm comparisons and never selects an eigenvector numerically.
* The first and second calls to `source` use different quaternion data. The first tests the upper bound on the required visibility. The second gives the one fixed orientation for the entire ball, with a weight depending on the perturbation. The original simple certificate remains at the start.
* For the separating inequalities, the tested partial-trace constraint holds on the **untouched** qubit. The two local traceless corrections are constructed independently. The two-sided channel relaxation explored in the search is outside the theorem.
* The ball calculation treats every traceless Hermitian perturbation, including changes of both local marginals. Squaring the distance from the center gives a quadratic reserve exactly in the direction of the balanced supporting operator. This is used before the Schur complement step.
* Numerical SDP output and nonlinear solves, including any solver accuracy warnings, concern discovery only. Neither proof interval uses a floating-point comparison.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
