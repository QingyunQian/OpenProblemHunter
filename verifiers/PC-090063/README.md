# PC-90063 · Uniform energy-drift obstructions to Gibbs memory with feedback on moving Pauli supports

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90063) · Can measurement feedback preserve an unknown Gibbs state beyond the heating time?

## Scope

For a submitted affine family of sparse feedback operators, this verifier can prove that memory on the requested interval requires γT → 0. The moving sites sD+j may recede arbitrarily with D → ∞ and γD → 0. For example, for F = aY₀ + (1−a)Z_D with 3/5 ≤ a ≤ 7/10 the checker proves that at least one of X₀, Z₀, Z₀Z₁ changes in expectation by at least 160/1227 somewhere before or at 1/γ, starting at β = 0. This is a sufficient obstruction on the specified families only.

## Verification argument

Derive the energy drift of the full feedback generator, including the Hamiltonian correction, in exact Pauli coordinates. Translation invariance lets us shift each word to a common origin in expectation. Separate the constant, fixed-diameter and receding terms. Pauli squares and Bernstein subdivision certify feedback norm and a signed margin even with arbitrary distant correlations. The integrated energy inequality gives a lower bound on actual local deviations.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Six positive controls include products of central and distant spins and terms joining two receding sites. Eleven rejections include a margin overclaim, a feedback norm violation on the parameter interval, commuting feedback and a pure distant-gain word. A separate direct 16×16 Lindblad calculation agrees on all 256 translation-averaged product controls with dyadic coefficients.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Proposal #1004 gives the model and the bounded-range obstruction. #1084 concerns unital controllers and #1452 studies growing spatial averages. The proposed verifier directly handles sparse affine-site Pauli controllers, including nonunital families with order-one terms at moving locations, without assuming those results.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/1004
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1084
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1452

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
