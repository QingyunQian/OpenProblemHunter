# Work log

17 December 2026 UTC. This is a retrospective guide to the [timestamped export](trace/events.jsonl). Times below refer to the recorded tool calls or progress messages.

- 17:50. Read the proposal, the lower bound and the rigidity argument. Checked other submissions using GitHub issue search. The existing one-parameter bound separates two directions per hidden node and leaves the interconnections uncontrolled.
- 17:52. Identified a cubic test on pairs of hidden nodes. Checked for related public solutions. The first surviving quadratic motion in the remaining coordinates can be integrated away, so it does not itself certify another rank direction.
- 17:59. Read the finite certificates and the two-node witness. Flagged the contribution of degree four to the degree-three equations. Reflection in the scaled terminal differences eliminates it.
- 18:00–18:01. Wrote the proof in two parts. Included a separate two-node flow argument to avoid relying on the finite computations. The proof uses an affine limit only after removing the quadratic drift by a change of coordinates.
- 18:03. Wrote and ran the optional exact checks with Python 3.12.3 and SymPy 1.14.0 using the command in the README. The core derivative and the symbolic two-node cancellation checks passed. The rank gains of the cubic systems for $h=1,2,3,4$ were $1,3,6,10$. See [raw output](verify.out).
- During packaging, clarified the independence from the core rank certificate. Added §8 after checking that the symmetric-matrix parametrization only needs injectivity when some hidden links are omitted. The original proof and checks in the export predate this corollary.
