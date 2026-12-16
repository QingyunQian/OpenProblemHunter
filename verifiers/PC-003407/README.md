# PC-3407 · Exact mixing, stationary leakage and exit-time enclosures for nonlinear diffusive qubit feedback

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3407) · Invariant probability measures and mixing rates of nonlinear feedback-controlled stochastic master equations

## Scope

A certificate for arbitrary polynomial raising and lowering intensities through degree eight and a diffusive qubit readout. For a=1, b=1+4z and squared output contrast 2, the trace-cost Wasserstein distance to the unique stationary law is at most 3 exp(−5t/4) from every initial state. The stationary excited fraction is in [0.3008224650,0.3008224652] and the mean time from z=0 to z=1/2 is in [2.3198417,2.3198418]. This covers state feedback, without an auxiliary observer.

## Verification argument

The determinant equation preserves positivity. Scalar order, drift contraction and transverse damping give mixing. A stationary generator identity and a stopped generator inequality certify both sets of bounds. Each polynomial residual is checked over an entire interval by exact dyadic Bernstein subdivision. Candidate coefficients were initially located with NumPy and SciPy. Only rational standard-library calculations enter the verifier.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

The suite verifies the nonlinear example and two analytically solvable constant-rate controls. Fifteen rejections include an interior violation of a rate floor with both endpoints passing, a false mixing rate, a truncated certificate, wrong start and exit values, incorrect stationary and exit bounds and malformed inputs.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Issue #339 gives a qubit cooling law, mixing estimates and numerical values including the mean near 0.300822465. This checker builds independent simultaneous enclosures using polynomial test functions and extends the input family to nonlinear pumping as well as nonlinear cooling.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/339

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
