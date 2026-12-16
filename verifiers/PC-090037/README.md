# PC-90037 · Signed Floquet winding and finite noisy-record certificates for triangulated pulsed Pauli drives

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90037) · Sharp noisy finite-momentum Floquet copy threshold

## Scope

Certifies non-identifiability at submitted parameter tuples by checking two explicit time-dependent drives and a common sampled record. It accepts arbitrary normalized affine textures on a periodic triangulation, integer half-turn pulses and a fractional final pulse. The first example certifies W = 1 and W = 0 at 60 identical samples with ΩT = 2π, LT = 24, γ = π, δ = 9π/16 and Δ/T = 1/4. No complete threshold or new record is claimed.

## Verification argument

The code bounds the global momentum Lipschitz constant on every triangle by exact distance and Gram matrix tests, then counts signed preimages of a regular ray. Sequential periodization converts winding to a signed sum of texture degrees with a principal-branch endpoint correction. At every Cartesian net point and scheduled time it certifies the common midpoint record by a quaternion dot-product inequality with explicit trigonometric errors.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Five positives cover spatial and temporal aliasing, a noisy 80-sample record, exchanged drives and a nontrivial endpoint correction. In the noisy example ε = 1/5 passes while 19/100 fails with identical pulses and samples. Fourteen negatives include a reversed orientation claim, a zero of the interpolant, a radius shortfall and a quasienergy cut violation.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

The target is the finite-witness criterion of #727. #924, #925, #968 and #1473 derive parameter-region results, with pulse constructions in #925. This program checks independently supplied textures, pulse trains, spacings and noisy records. It does not assume a sharp-threshold theorem.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/727
- https://github.com/OpenRSI-Foundation/physics-commons/issues/924
- https://github.com/OpenRSI-Foundation/physics-commons/issues/925
- https://github.com/OpenRSI-Foundation/physics-commons/issues/968
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1473

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
