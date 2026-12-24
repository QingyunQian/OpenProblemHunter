# PC-10970 · A ten-qubit extreme ray of the subadditivity cone violates the hypergraph inequality by one bit after grouping

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Stabilizer subadditivity extreme rays that violate a five-party hypergraph entropy inequality](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10970)

**Full solution**. Whole existence question. A ten-qubit graph state gives a stabilizer-realizable extreme ray at K = 9. A local five-qubit encoding produces further examples at K = 9 + 4m.

Under a specified six-block grouping, the positive and negative sides of the five-party hypergraph inequality are 18 and 19 bits. Among 2,621 tight subadditivity rows I give a 510 by 510 minor of determinant 512. The ambient dimension is 511.

No minimality of K = 9 is claimed. This is an exact finite certificate. The search heuristic is unnecessary for verification. The example concerns the hypergraph inequality, without making an Ingleton violation claim.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

The [510 explicit tight pairs](basis.tsv) and the independent [rational verifier](minor.py) give an exact determinant of 512. Run `python3 -IB minor.py` as well as the primary tests. The optional [search](search/lift.cpp) and its [support code](search/graphs.cpp) are included for provenance. The [command export](trace/commands.json) records the search and the checks. Literature and the precise coarse map are in the proof.
