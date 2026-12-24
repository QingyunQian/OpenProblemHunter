# [PC-8127 · At least two periodic wire-billiard trajectories per winding number](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8127)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Two closed trajectories per winding by sliding a vertex above the collision boundary

**Full solution.** I prove the conjecture for every smooth embedded wire with nowhere zero curvature, every return time q ≥ 2 and every winding 1 ≤ p ≤ q/2. A sliding extra vertex gives either a second critical polygon directly or an essential loop strictly above every collision polygon. The rounding argument includes doubly tangent passages.

The argument uses q as a return time and admits repetitions, as in the problem. It applies to the multivalued correspondence, including chords with other points of intersection.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Primary question in [Wire billiards, the first steps](https://arxiv.org/abs/1905.13617), Section 8.4. Related variational and twist-map background in https://arxiv.org/abs/math/0604236 and https://arxiv.org/abs/2307.01485. The present proof is self-contained.

Text and data CC BY 4.0. Code Apache-2.0.
