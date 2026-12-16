# PC-1734 · Weighted simultaneous-cut certificates for depth and diamond error on a planar qLDPC chip

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1734) · Finite-dimensional fault-tolerant layouts for high-rate quantum LDPC codes with few or no long-range gates

## Scope

A verifier for layout-specific lower bounds on depth and half-diamond error of a full nondestructive CSS syndrome measurement. It covers adaptive matching schedules, general two-qubit gates, arbitrary local noise, prepaid Bell pairs, extra fixed long links and free nonlocal classical communication. No threshold or universal lower bound over code families is asserted.

## Verification argument

Compute the Schmidt ranks of the ideal labelled Bell-probe outputs across many cuts by binary elimination. Endpoint prices bound the weighted crossing budget of any layer. Every fine-grained branch then has a deficient cut, possibly a different one in each branch. A single syndrome-conditioned projector test bounds success across all those branches.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

The 12 by 12 example interleaves 36 four-qubit blocks, carrying 72 logical qubits. Total cut demand is 864 and the general layer budget is 144. At depth 5 the half-diamond error is at least 127/128. One added corner-to-corner link gives a bound of 63/64 at depth 4. The suite includes prepaid resource, rank-two gate and redundant-check controls, seven further grid sizes, and thirteen negative cases.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

PC-1734 and #372 concern planar hardware and noisy interfaces. This independent checker uses the intrinsic cut rank discussed in #372 and adds simultaneous hardware pricing across many cuts with a branch-dependent deficit and a common test. The control family has high rate and constant distance in a deliberately dispersed layout.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/372
- https://arxiv.org/abs/2210.15844
- https://arxiv.org/abs/2404.17676

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
