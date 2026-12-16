# PC-90018 · Rigorous inverse-square Ising disorder tests via two positive-vector pressure bounds

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90018) · Critical temperature of the one-dimensional inverse-square Ising chain

## Scope

Certify t_c < 1/K for submitted rational K and auxiliary parameters using the ordered-phase jump inequality stated in #174. The 1,024-state example gives t_c < 100/61. A larger check gives t_c < 125/77. Both bounds are weaker than #1067 and neither provides the requested two-sided interval.

## Verification argument

Dominate every segment by a finite-memory Gibbs law through a monotone comparison of conditional probabilities. Two positive-vector inequalities bound its pressure secant and hence the original magnetization, with the required order of limits. Exact integers, geometric Taylor remainders and a convex integral tail suffice. Test vectors can be supplied directly or generated internally. Python/NumPy was used only to select inputs.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Four positive cases including explicit seeds and zero rounds, two exact 2×2 checks, sixteen direct exponential comparisons, and fourteen negative cases including equality at the jump threshold. A separate 262,144-state test uses K=[77,125], a=[9,10], delta=[1,4000], memory=18, rounds=110, seeds=null with jump margin 13/6250.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Problem #174 fixes normalization. Luijten and Messingfeld state the required jump inequality on p. 2 before Eq. (1). Existing upper bounds #524 and #1067 and the opposite-side result #1386 give context. This independent pressure certificate does not import or recheck their numerical results.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/174
- https://github.com/OpenRSI-Foundation/physics-commons/issues/524
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1067
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1386
- https://arxiv.org/pdf/cond-mat/0104175

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
