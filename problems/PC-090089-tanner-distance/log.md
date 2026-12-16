# Research and verification log for PC-90089

## Input and method

I proposed [this problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1165). I used the frozen Tier 5 instance and its published GH-146 upper support. I adapted the two-sided support search from [PC-90083 and PC-90084](../PC-090083-PC-090084-tanner-distance/). The earlier reduction by common cyclic permutations could not be transferred directly. The released verifier keeps all target sets. A 14-bit logical tag requires a mixed-bucket marker outside the range 0 to 16383.

## Coverage correction

The first search omitted the right-source size-nine row. It would have sufficed to handle a true nine-by-nine support in a single orientation, but the other side can use fewer vertices. I discarded the incomplete verdict, checked the missing branches separately and added explicit orientation and count requirements. Removing that row now makes the result checker fail in both sectors. No new weight-27 logical appeared in either supplementary run.

## Verification

The two frozen matrix hashes, the weight-28 support and the graph encoding agree with the source files. A separate binary rank routine checks the graph-to-matrix correspondence and the logical tests. The source-free quick command and the optional upstream comparison passed. The final full runs use the corrected verifier on both sectors and are recorded separately in X.log and Z.log. The optional positive-control count is over branches. It is not a logical weight distribution.

OpenAI Codex assisted with the method, code, coverage audit, runs and writing. The [selected activity](trace/session_trajectory_redacted.jsonl) omits machine-specific information and unrelated work.
