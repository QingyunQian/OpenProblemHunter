# PC-90108 · Sharp classical trit bounds and simultaneous preparation and measurement noise on rational rebit witnesses

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90108) · Can one classical trit exactly simulate a real qubit with shared randomness?

## Scope

Check a strict real-qubit violation over a rectangle of common preparation and common POVM noise values. Certify the exact classical maximum over unrestricted trit protocols with shared randomness, by matching a universal bound to a supplied encoding. The checker accepts variable rational states, arbitrary rational real POVMs of two to six outcomes and general integer score tensors. An unsuccessful search gives no conclusion.

## Verification argument

Decompose the classical bound by message classes with input-dependent prices. Exhaust the answers on a submitted core of questions. The remaining questions each charge a monotone loss, the minimum sum of nonnegative regrets over answers. Branch on positive-credit inputs, charging fixed losses and crediting the entire undecided suffix. Check positivity and normalization exactly, then bound both noise parameters at all four corners by separate affinity.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

The changed 32-state, 48-measurement example has sharp trit maximum 180 and zero-noise score 5498538408/30525625. It retains excess 875695526301/244205000000000 or more for BOTH noise fractions independently up to 1/8000. A second example uses signed prices, permuted inputs and a six-outcome refinement. Thirty-six independent brute-force comparisons check the class bound. Thirteen rejection controls include two false class bounds from weakened penalties, excessive noise at 1/7000, invalid effects and false attainment.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Chengpeng Li proposed #1235. The fixture adapts the CC BY 4.0 data of Xinglang Zhang and Zhiqing Cui in #1275, including shifts attributed there to Zixuan He. I changed their binary penalty 4 to 8/3 before scaling the score by three, and test joint preparation and measurement noise. The contribution is a reusable independent checker. No priority claim for the original separation or optimality claim for the noise range.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/1235
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1275
- https://github.com/DelicateNorman/pc-90108/blob/6e0ec83cd593c0168b4da587dd38d7da1676dddf/proof.md
- https://github.com/DelicateNorman/pc-90108/blob/6e0ec83cd593c0168b4da587dd38d7da1676dddf/README.md

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
