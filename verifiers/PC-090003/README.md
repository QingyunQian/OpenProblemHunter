# PC-90003 · Exact translated-pair and density certificates for periodic regular-heptagon packings

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90003) · Is the double-lattice packing of regular heptagons globally densest?

## Scope

Checks the periodic witness branch of #96 over Q(2 cos(π/7)) in scaled coordinates. A candidate supplies two periods and up to 16 independently placed, independently rotated heptagons. The checker proves disjoint interiors for the infinite periodic packing and compares its exact disk density with d. Modes distinguish equality, a strict counterexample and a rational lower bound ≥ 0.89. The example attains d exactly. No strict counterexample or general upper bound is claimed.

## Verification argument

Work with x=2 cos(π/7), x³=x²+2x−1 and physical coordinates (X, sin(π/7)Y). Reduce field arithmetic exactly and isolate signs by rational bisection. The inverse lattice determinant bounds every potentially intersecting translation, including for nonreduced bases. After exact circumdisk pruning, check the separating axes of both convex polygons, allowing boundary contact. A boundary-annulus argument identifies the limsup disk density with the cell area fraction. The example constructs the Kuperberg double lattice using an exact chord of the doubled heptagon.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Five positives include an exact match, a rational half-angle parameter rotation in scaled coordinates, a seven-step basis shear, a four-tile supercell and an expanded near-contact lower bound. Field controls and 13 negatives include equality mislabelled as a strict win, a 10⁻²³ contraction, a hidden collision at shift (7,−1), duplicate tiles, wrong orientation, a singular basis and malformed inputs. Tested with and without Python optimization.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

The benchmark and the periodic counterexample criterion come from #96. The Marshall audit posts #537 and #986 address the unrestricted upper bound, with #986 also checking the reference witness. This proposal targets reusable, independently specified multi-tile periodic candidates with a general collision test. It does not assess the correctness of either audit or reproduce their sweeps.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/96
- https://github.com/OpenRSI-Foundation/physics-commons/issues/537
- https://github.com/OpenRSI-Foundation/physics-commons/issues/986

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
