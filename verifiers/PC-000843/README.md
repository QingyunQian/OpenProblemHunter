# PC-843 · Exact all-length square-lattice walk growth bounds from customizable local obstacle automata

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-843) · Prove or disprove μ < 2.65 for square-lattice self-avoiding walks

## Scope

The verifier certifies an upper bound on the infinite connective constant. A separate strict flag enforces the proposed target μ < 53/20. A radius-six stencil proves μ ≤ 2691/1000 from scratch. This calibration remains weaker than the published upper bounds in #97. No record or resolution is claimed.

## Verification argument

Remember any specified symmetric stencil of visited sites, discard a transition only if its component cannot reach the rim before the bounded final tail, then forget selected marks and canonically transport the frame. A direct prefix injection bounds all lengths without bridge asymptotics. Integer transfer powers and a componentwise comparison certify the growth rate including zero entries and symmetry multiplicities.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

The 65-site example yields 28,986 states and μ ≤ 2699/1000. For the larger test, use every [a,b] with 0 ≤ b ≤ a and a+b ≤ 6 in lexicographic order, rounds 30, potential null, upper [2691,1000], strict false. The 393,760 states and 866,858 edges give maximum ratio 254873794533/94731567605. Four regression certificates and thirteen rejection controls cover missing directions, bad potentials, exact target equality and a false strict claim.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

The original question #97 suggests a positive-vector automaton criterion. The implemented construction is independent and covers ordinary walks through a bounded-tail argument. Arbitrary rational bounds, stencil choices and positive seeds are supported within declared work limits.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/97

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
