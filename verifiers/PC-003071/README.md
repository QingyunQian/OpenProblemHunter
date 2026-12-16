# PC-3071 · Two-sided feedback heat and dissipation certificates with overlapping jump budgets

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3071) · Discrete Wasserstein optimal-transport speed limits and finite-time Landauer bounds under measurement and feedback control

## Scope

On finite Markov graphs with retained noisy labels, the verifier brackets optimal corrected dissipation at given positive joint endpoints or optimal dimensionless bath heat with only the final vertex marginal prescribed. Budgets may share the same jumps with different label-dependent prices. Each certificate also verifies a lower time bound for meeting a cost ceiling. The accounting covers the feedback stage with controllable affinities, excluding measurement and memory reset.

## Verification argument

The upper proof interpolates joint laws using the submitted integrated directed traffic. For the lower proof each label-edge current uses a tangent of the perspective cost, with shared resource prices controlling every traffic coefficient. The heat branch also applies an entropy tangent and a terminal transportation dual over all couplings, including alternatives with zeros. An explicit rational log-series remainder makes every bound one-sided.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

A four-vertex diamond with a cross-edge, two opposite record currents and two overlapping budgets gives optimal βQ in [−0.005826478292, −0.005826478291] at T=1. Achieving the upper endpoint requires T ≥ 0.999999999. The specified joint-output dissipation lies in [0.004291454252, 0.004291454253]. Six positives include label-dependent weights and an unassisted two-state test. There are 33 log reciprocity tests and 17 rejections including a change of 10^−15 in a dual potential.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Issues #254 and #394 study pooled budgets, #871 studies intervention on fresh jump marks and #1268 studies edge caps shared among retained labels. This independent program permits an arbitrary nonnegative cost array indexed jointly by resource, label and edge, and verifies upper, lower and speed claims together.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/1268
- https://github.com/OpenRSI-Foundation/physics-commons/issues/254
- https://github.com/OpenRSI-Foundation/physics-commons/issues/394
- https://github.com/OpenRSI-Foundation/physics-commons/issues/871

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
