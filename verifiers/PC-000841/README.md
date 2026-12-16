# PC-841 · Exact homothetic optimum, contacts and strict density test for periodic octahedron motifs

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-841) · Can regular octahedra pack more densely than Minkowski’s lattice?

## Scope

The checker certifies a submitted rational periodic motif with independent rotations, computes its exact largest uniform scale at fixed centers and determines whether the rescaled unit packing beats 18/19. The strict mode accepts only an improvement. The examples are controls with no new packing record.

## Verification argument

Rational quaternion rotations and a complete separating-axis list reduce each contact to exact support ratios. An inverse-basis enclosure covers every potentially minimizing translation, including self-images and centers far outside their cells. The proof also explains why trimming, periodization, dilation and rational approximation would yield a finite rational witness from any strict improvement, without a bound on the motif size. The implementation is capped.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

The Minkowski lattice and its rational rotation attain 18/19 with seven unoriented contacts each, and a doubled motif has fourteen. A mixed-orientation pair has exact radius 7/4 by an independent support calculation. Five positive and twelve negative controls cover false strictness at equality, large translated overlaps, self-overlap, invalid rotations, singular cells and incorrect scales.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

Proposal #86 specifies the periodic construction route. The controls use Torquato and Jiao, Appendix A, Eq. A10. #635 proves local rigidity near the reference lattice. This independent checker tests arbitrary submitted motifs within its input and enumeration limits.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/86
- https://github.com/OpenRSI-Foundation/physics-commons/issues/635
- https://arxiv.org/pdf/0909.0940

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
