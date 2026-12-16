# PC-849 · Certified global finite-resolution Bloch nets for the random hopping spectrum

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-849) · Can periodic chains recover the full spectrum of the non-Hermitian Feinberg–Zee random hopping model?

## Scope

For a specified rational ε, check that every point in Σ lies strictly within ε of a periodic Bloch energy of period at most the longest submitted word. The example proves ε = 1/5 with period ≤ 10, even for the full numerical-range diamond. A finite tolerance does not settle the conjecture for arbitrarily small ε.

## Verification argument

For each proposed disk derive a Gaussian-integer trace polynomial from the scaled transfer matrices. Project its central value onto the determinant-dependent Bloch segment and use a strict Rouché inequality to prove root localization. Exact triangle subdivision with one certified disk per leaf and sign symmetries give a uniform cover. Python/NumPy supplied approximate example centers only. Verification uses the standard library.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

The example checks 37 disks and covers the fundamental triangle using 88 leaves through depth six. Three positive certificates, three closed-form trace controls and fourteen negative tests cover wrong spectral axes, equality in the localization test, missing regions, and malformed inputs.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Problem #198 asks about arbitrary precision. The boundary result in #325 uses a nearby exterior point. This independent test covers the whole spectrum at a declared tolerance, without requiring any exterior resolvent input.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/198
- https://github.com/OpenRSI-Foundation/physics-commons/issues/325

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
