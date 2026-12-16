# PC-90011 · Unrestricted mixed-record postselection bounds by exact PPT tests on clipped-cube vertices

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90011) · Scaling of the postselection cost for preparing states with extensive bipartite entanglement in monitored random quantum circuits

## Scope

For submitted finite circuits the verifier certifies the half-mass entanglement event and two-sided bounds on the optimal success probability over all fractional record policies. It checks the entire Born tree and the unselected reference, including entangled baselines. The finite realizations imply no Haar-typical or large-system conclusion.

## Verification argument

Reconstruct every unnormalized record using scaled Gaussian-integer gates. Rank-one dual tests and PPT envelopes via diagonal deficits bracket the selected and reference max-relative quantities. Clip the weight cube at the submitted probability cap. Every vertex is binary or has one fractional coordinate. Convexity with strict inequalities above the cut proves the global upper bound, without a decoder or memory restriction.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

At exp(rL) = 37/25 the examples with L=2 and L=4 attain P* = 2/3. An unequal-mass example certifies exp(E_PPT of the reference) = 793/625 and P* = 19/25 at gain 19675/15067. Seven positives include complex gates and six zero-mass trajectories. Fourteen negatives include a false upper cap, wrong baseline witness, singular invalid dual, wrong measurement timing and a gain overclaim.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Proposal #300 defines the record cost. #316 gives strip bounds. #412 and #1433 address asymptotics including record-list and memory restrictions. The checker instead certifies unrestricted optima for individual finite realizations in its input class. It does not assume a separable unselected state.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/300
- https://github.com/OpenRSI-Foundation/physics-commons/issues/316
- https://github.com/OpenRSI-Foundation/physics-commons/issues/412
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1433

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
