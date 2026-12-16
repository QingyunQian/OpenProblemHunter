# PC-90057 · Certified uniform covers of the full-line critical almost Mathieu spectrum over frequency intervals

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90057) · Is the Hausdorff dimension of the critical Aubry–André spectrum almost surely constant?

## Scope

Certifies a finite-scale half-dimensional content bound for all phases and every frequency in a submitted positive-length interval. For |α−21/55| ≤ 1/(16·10¹²), the example supplies 55 intervals of diameter at most 0.007032 with sum of square-root diameters at most 2.990254. This is a uniform cover of the infinite operator spectrum at a specified mesh. There is no almost-everywhere dimension claim.

## Verification argument

A translated Dirichlet sine window gives an explicit error when replacing the potential by a phase-matched rational frequency. A cyclic trace identity reduces the union of periodic spectra to the inverse image of [−4,4] under a monic polynomial. Opposite strict signs on all frequency-eroded cover intervals exhaust the real roots for both boundary values. The code bounds all trigonometric and matrix multiplication errors by integer estimates.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Four positive controls cover denominators 3, 13 and 55, including the reflected frequency. The q=3 trace is compared with E³−6E at 81 rational energies. Twelve rejections include underestimating the cost, moving a band edge only 5·10⁻⁶, changing the frequency, and making the localization window too short.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Proposal #965 states the dimension question and warns against rational fits. The certificate includes a rigorous frequency-uniform passage to the infinite irrational operator. It addresses a finite-scale step towards covering estimates only. NumPy supplied candidate band brackets for the examples. The verifier uses the Python standard library alone.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/965

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
