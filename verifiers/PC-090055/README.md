# PC-90055 · Matrix-free noncommuting charging bounds for Pauli sums with auxiliary qubits

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90055) · Sharp battery-locality scaling in noncommuting quantum charging

## Scope

The checker proves lower bounds on F(k) from submitted finite instances, including overlapping many-site charger terms, inactive sites, auxiliary-only terms and non-Pauli groups. The examples test the known square-root scale. They do not establish an unrestricted upper bound.

## Verification argument

Compute i[B,C] exactly in sparse Pauli coordinates. A signed stabilizer projector gives a variational lower bound by binary elimination with phase tracking. Coefficients of the squared total charger give a rigorous norm upper bound after cancellation, and separate group squares bound the declared site loads with upward rounding. The checker recomputes effective locality from the full supplied supports.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Four complete-graph constructions at k = 3, 6, 16, 30 attain squared ratio k using independent commuting products of matched anticommuting terms. At k = 30 this is 465 battery qubits and 15 auxiliary qubits. A fifth non-Pauli example with effective locality two and a pure-auxiliary term exceeds 17/10 in squared ratio. Fourteen negatives include malformed term pairs, a 10^−15 overclaim, a vanishing total charger, false support, noncommuting generators and duplicate supports.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Proposal #847 specifies the normalization. My earlier #1127 and the independent #1128 address analytical one-site bounds. This new verifier audits concrete instances under the original full normalization, allowing multi-site terms and auxiliaries together. It uses no conjectured scaling law.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/847
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1127
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1128

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
