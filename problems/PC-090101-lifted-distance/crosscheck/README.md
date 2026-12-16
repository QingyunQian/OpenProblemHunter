# PC-90101 · Cross-check of both distances by occupied vertex count

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

For the [fixed case 7](https://github.com/OpenRSI-Foundation/physics-commons/issues/1186) we obtain **$d_X=d_Z=d=38$**. This supplements the [exact solution](https://github.com/QingyunQian/OpenProblemHunter/tree/ce9891d2f43defabe7329c03f4ccc63f6882bbee/problems/PC-090101-lifted-distance/exact) in [#1743](https://github.com/OpenRSI-Foundation/physics-commons/issues/1743). The exclusion below partitions supports using **both** sides of the Tanner graph and uses restricted local spaces and connected search for large supports. The implementations share the original matrix conventions, some elimination and matching routines, and the two upper witnesses. Their coverage arguments differ.

## Input and upper bound

Use the [frozen case 7](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L247-L276) with second permutation $[1,2,6,5,4,3]$ and [translation constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L158). See the [original coordinate definitions](../proof.md#the-matrices). The qubit index is $18(6i+j)+g$, with all indices starting at zero and group elements ordered lexicographically. [check.py](check.py) compares the endpoint construction against a direct row construction. It checks CSS orthogonality, ranks 428 and 428, the all-ones vector in both row spaces, and the order-three translation $g\mapsto g+6\bmod18$.

In the X sector take $(H,S)=(H_Z,H_X)$ and reverse these for Z. [Both supports](witness.txt) have weight 38, vanish under $H$ and increase the rank of $S$ to 429. Thus both upper bounds are 38. All kernel words have even weight by the all-ones check, so it remains to exclude nontrivial words through 36.

## Exclusion

On each qubit the column of $H$ is an edge with a 12-bit label at each endpoint. At each occupied vertex the sum of selected labels must vanish. All 48 incident labels are nonzero and distinct there, forcing degree at least three. The eight tag rows extend the rows of $H$ to a basis of $\ker S$ after discarding dependent rows of $H$. Consequently a zero-syndrome word has tag zero exactly when it belongs to $\operatorname{row}S$. The two input files differ only by exchanging endpoint and label pairs. The driver reconstructs and checks both.

Suppose a logical of weight at most 36 exists and choose one of minimum weight. It must be connected. Each component separately satisfies every local equation, and a nonzero total tag requires a nonzero tag on at least one component. Let $s$ be the smaller number of occupied vertices on the two sides. Then $s\le12$. The following exhaustive checks cover both sectors. For $s\le10$ we test both orientations and leave the opposite side unrestricted.

| Cases | Coverage argument and code | Recorded result |
|---|---|---|
| $s\le8$ | [Four free vertices and degree schedules](small/small.md) | [4,080 systems](small/totals.txt) |
| $s=9$ | [Five free vertices, four exterior words](mid/proof.md) | [11,424 orbit records, including skips](mid/totals.txt) |
| $s=10$, at most four degrees above three | [Four unrestricted vertices and one restricted to the span of triples](large/proof.md) | [4,080 systems](large/audit.txt) |
| $s=10$, five degrees above three | [Complementary restrictions on the five high degrees](large/proof.md) | [22,848 systems](large/audit.txt) |
| $s=10$, six degrees above three | [Four triples and six quadruples](structure/ten_six.md) | [53,040 systems](structure/totals.txt) |
| $s=11,12$ | [Connected search with local syndrome bounds](large/proof.md#at-least-eleven-on-both-sides) | [70,413,160 recursive calls](large/audit.txt) |

At ten vertices the available excess over degree three is at most six. This explains the three cases at ten. None of the searches found a nonzero-tag word in range. The upper witnesses and parity therefore give both equalities.

## Reproduction

From this directory use Linux, Python 3.10 or newer, GNU C++20 with OpenMP and GNU coreutils. No network access or third-party Python packages are required. Keep assertions enabled.

```sh
sh run.sh quick
OMP_NUM_THREADS=2 sh run.sh full
```

Quick mode checks the matrices, witnesses, selected schedules and records, and artificial positive controls. Only full mode reruns every exhaustive search and compares all outputs to the archived records or the exact digests. See [the development and verification record](log.md). Original code is under Apache-2.0 and original text and data under CC BY 4.0. See [NOTICE](NOTICE) and [LICENSE](LICENSE).
