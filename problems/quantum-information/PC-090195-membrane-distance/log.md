# Work and verification log for PC-90195

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope

The [main theorem](endpoint.md) is an existence result proved by the probabilistic method and linear algebra. No step assumes a successful search at the asymptotic parameters. The tests here target small, independently checkable identities. They cannot establish the existence of the infinite families or exclude every mistake in the argument.

## Reproduction

Use Python 3.12.3 or a compatible Python with assertions enabled. The source files use the standard library. Run from this directory, with each output file written separately from the pinned reference files.

```sh
set -e
for t in circuit endpoint local strips
do
    python3 -IB -Werror "check_${t}.py" > "rerun_${t}.txt"
    cmp "${t}_checks.txt" "rerun_${t}.txt"
done
```

The recorded run took place on a remote CPU on 2026-12-29 from 05:40:33 to 05:40:42 UTC. A second remote CPU ran the same four programs with the same Python version and compared the results byte for byte, finishing at 05:48:46 UTC. All four comparisons succeeded. The second run confirms reproducibility of the scripts. It uses the same algorithms.

| Script | Recorded results | What it exercises |
|---|---|---|
| [check_circuit.py](check_circuit.py) | [Output](circuit_checks.txt) | Direct field arithmetic and binary matrices. All 64 one-input two-gate triangular circuits plus 110 seeded examples. The 174 projection tests include 9,096 direct kernel words. All 64 erased sets deliberately containing a kernel support were rejected. |
| [check_endpoint.py](check_endpoint.py) | [Output](endpoint_checks.txt) | Double projection on 468 coordinates, 1,131 valid observation factorizations and three rejections. Full operator identities for (8)–(10) on twelve examples, 2,886 recurrence windows and several negative controls. |
| [check_local.py](check_local.py) | [Output](local_checks.txt) | Three pairs of small port codes, each with 65,536 decompositions. All 65,536 assignments on four simultaneous centers recover the original tensor fragments. Sixteen single-entry disturbances fall outside the tensor code. |
| [check_strips.py](check_strips.py) | [Output](strips_checks.txt) | Exact rational average over 135,168 ordered choices for the two-vertex rank-one inverse, including a shared neighbor. |

In the first circuit test version, none of the seeded individual-coordinate orbits stayed on a sufficiently small erased set. Its nonvacuity assertion failed. The test now also probes a duplicated last-gate check vector, a fixed vector of the check Gram matrix by (4) in the [circuit proof](circuit.md). This gives 99 nonzero erased orbits for which a shorter observation identity is detected. The assertion remains enabled. The toy circuits test the matrix identities and do not have the asymptotic layer expansion parameters.

## Mathematical review

The review covered the disjoint base marginals and incoming-message entropy estimate, the terminal equation used to recover all pivot messages, the simultaneous two-point spectral repair, the independent binary components on the two repaired axes, the endpoint support of the local fragments, and the order of quantifiers for the control classes.

Two details are essential in [the proof](endpoint.md). First, stage $j$ pays for the increase in weight when filtering by $1+C^{L_j}$. The powers $K_*,B_*$ depend on this cost. Second, the final projection uses the original pair fixed after stripping. The recurrence assigned to a removed slice is the product of filters through its removal stage. A surviving slice need not have low weight at the end of the iteration.

The [development record](trace/README.md) identifies the earlier results and intermediate changes to the proof. Reviews were AI-assisted. No formal proof checker was used.
