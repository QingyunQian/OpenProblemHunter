# Checks and scope

* [verify.py](verify.py) uses exact decimal strings and Gaussian rational expressions. All six upper-triangular entries are in the order $`01,02,03,12,13,23`$ with indices from zero. It fills in the conjugate entries before taking the trace.
* The quaternion norm enters the white-noise term. The rank-one term already contains this factor through the norm of $`w`$. In particular the unused trace is exactly $`1-q`$.
* The transpose operation swaps the low bits of the row and column indices. The eigenvalue margin applies to the **unnormalized** residual and its partial transpose.
* No local filtering, postselection, discarded outcome, ancillary shared entanglement or multiple-copy model is used.
* The proof invokes the two December 2026 preprints linked in [the references](README.md) as mathematical inputs, including their computer-assisted results. The small script verifies the reduction for this state. It does not independently repeat the general proofs in those papers.
* The statistical interpretation of the experimental estimate, and the behavior in the broadcast network, are outside the claim.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
