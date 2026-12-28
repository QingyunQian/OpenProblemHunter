# Selected dated artifacts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial AI-assisted record, 2026-12-28 UTC. Times refer to the computations or development steps. The linked files consolidate the results.

| Time | Task | Record |
|---|---|---|
| 14:50–15:04 | Compare demand charges and select the priority rule | [Earlier controls](https://github.com/QingyunQian/OpenProblemHunter/blob/0d24037e4f82e3000b64e3969050c15e6295fe8d/problems/quantum-information/PC-090091-weight38/result.txt), [new inequality](../proof.md#weighted-demand-with-a-separate-priority-for-each-private-row), [producer](../priorities.patch) |
| 15:05–15:27 | Launch the enumeration and implement a separate grouped-load check | [Reader patch](../patch40.py), [driver and controls](../replay40.py) |
| 16:02–16:04 | Exercise the partial replay interface on part 10 | [Work record](../log.md), [digest and counts](../result.txt#L28) |
| 17:25–17:55 | Check coverage, compare every upper decision and remove duplicate visits | [Partition proof](../proof.md#combining-the-certificates), [full record](../result.txt) |
| 17:45–18:02 | Extract closed supports and resolve the two return orders | [Instrumentation](../closures.py), [support log](../closures.txt) |
| 17:48–18:02 | Check the two raw matrix files and express all closed supports as X-row sums | [Independent calculation](../basis.py), [row decompositions](../decompositions.txt) |

The full exclusion depends on the decision-tree replay. Instructions to regenerate it and to run the shorter checks separately are in the [README](../README.md).
