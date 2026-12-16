# PC-1737 · Exact detector distances and minimum fault multiplicities for repeated noisy CSS extraction circuits

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1737) · Constant-overhead spacetime-code fault tolerance for wide circuits

## Scope

The checker certifies the full silent-logical distance and exact counts of minimum pure-sector fault patterns across up to one billion repeated rounds, including preparation, measurement, CNOT and idle faults. It treats an encoded memory gadget with an ideal terminal syndrome boundary and all-to-all connectivity. It does not claim efficient decoding, universality or a threshold.

## Verification argument

A binary circuit identity checks nondestructive extraction on the reachable input subspace. Reverse propagation tabulates each location's possible report and residual errors modulo stabilizers. A minimum-cost transfer matrix with exact tie counts enforces silent measurements and composes the entire time history by repeated squaring.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

In a 17-wire rotated patch the two distances are 3,3. Exchanging the two middle CNOT layers keeps ideal readout correct but drops both distances to 2, with 20 X and 28 Z minimum pairs in one round. Independent forward enumeration confirms both pair counts and zero such pairs for the first schedule. The original schedule at a billion rounds has 5375999995712 and 5111999995720 minimum X and Z patterns respectively. Six positive controls and fourteen rejections pass.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

No earlier submission for PC-1737 appeared in the repository search. The circuit model reflects the spacetime fault-tolerance setting of Gottesman and the detector and logical-action viewpoint of Xu, Wang and Liu. This finite certificate specifically addresses composition and fault counting.

- https://arxiv.org/abs/2210.15844
- https://arxiv.org/abs/2609.39758

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
