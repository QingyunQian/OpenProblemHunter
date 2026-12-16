# PC-1400 · Local support obstructions and exact single-site Pauli barriers in planar CSS projector memories

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1400) · Stable two-dimensional commuting-projector memories outside the local-topological-order condition

## Scope

Given commuting CSS checks on a rectangular array, this checker requires unequal global and local reduced-projector supports on a specified rectangle and computes the exact X and Z distances and Pauli barriers. The smaller barrier also bounds the unrestricted barrier from above. No inference of asymptotic stability or perturbative robustness is made.

## Verification argument

Restrict the global and touching stabilizer groups to products supported in the patch by a rank subtraction. Lift a search tree through the reachable syndrome graph and test the endpoint paths of every closing edge modulo stabilizers. A shortest-path search finds the distances and a minimax search finds the barriers. The program retains dependent checks in the energy.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

A 25-site rotated planar code with one check multiplied by a disjoint check has global and local patch ranks 1 and 0, corresponding to reduced support dimensions 8 and 16. Both distances are 5 and both barriers are 1. Four modified cyclic Shor controls encode one qubit with distances 3 through 6 and barriers 2. Fourteen negative tests include the matched-support control, anticommutation, false distance and both directions of barrier error.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

No prior submission for PC-1400 was found in the repository search. The matching-support condition is Definition 1 of Landon-Cardinal and Poulin. The certificate concerns one finite instance and the constants for the Shor controls are not uniform in their size.

- https://arxiv.org/pdf/1209.5750

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
