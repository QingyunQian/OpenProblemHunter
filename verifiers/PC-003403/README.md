# PC-3403 · Uniform sampled qubit contraction and explicit violation tests for state-dependent transverse gain

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3403) · Sampled-data closed-loop stability bounds for finite-bin quantum instrument feedback

## Scope

For a held transverse feedback gain 1+5(x²+y²)/4, unit damping, Z monitoring of strength 1/4 and detuning of magnitude at most 2, the certified mean-infidelity decay rate is at least 1/100 for all periods through 1.2, and at least 1/10000 through 1.215. At period 1.218 a certified pure state gives a one-step ratio above 1.0006. This tests the exact finite-bin instrument in a specified feedback family. Loss of one-step contraction alone does not imply long-term instability.

## Verification argument

Condition on detector bins and average the next posterior by the tower property. At fixed squared transverse radius the normalized evolution is affine in a second initial-state parameter, so the entire Bloch ball is covered by a pure-state boundary test. Rational Taylor bounds and tensor Bernstein tests enclose the continuum of initial states, periods and detunings. A separate mode certifies point violations from below. NumPy and SciPy were used to locate trial parameters only.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Six valid controls include the nonlinear gain, a zero-gain check and fixed-gain comparisons on both sides of the #1105 threshold. The period 1.218 witness has initial Bloch coordinates (√3/2,0,1/2) and detuning 2. The self-test also rejects 18 cases including zero detuning for the same witness, a limiting non-witness, excessive claimed rate, insufficient expansion order and invalid parameters.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Issues #326 and #511 give held-gain results and a drift obstruction. Issue #1105 gives a sharp fixed-gain threshold. This independent program tests rational affine-in-squared-radius gains over a continuous uncertainty band with an explicit uniform exponential rate. It does not seek a drift-independent rule or supersede the sharper fixed-gain result.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/326
- https://github.com/OpenRSI-Foundation/physics-commons/issues/511
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1105

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
