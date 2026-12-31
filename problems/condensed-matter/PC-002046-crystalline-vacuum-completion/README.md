# PC-2046 · From symmetric short-range-entangled states to uniformly gapped boundary Hamiltonians

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Criterion for an anomalous boundary of an interacting crystalline SPT phase](https://openrsi.foundation/openrsi-physics/commons/p/PC-002046/)

**Partial result**

Partial result. Given a symmetric short-range-entangled state whose one-site defects decay rapidly into the interior in the cut preparation frame, I construct a symmetric local parent with a volume-independent gap. Conversely, for the canonical positive bulk parent, arbitrary local boundary modifications force rapid interior defect decay in any ground state. Condition (1) expresses an existence problem for states and supplies no decision procedure or obstructed example.

Assume uniformly local preparation after forgetting the protecting symmetry and allow rapidly decaying interactions. Exact bounded-depth data with exact agreement outside a boundary collar give finite-range terms. The result does not decide whether the required state exists for a given crystalline phase and boundary geometry.

## Reproduction

Run `python3 verify.py` from submission/. The exact finite tests check the shell correction in the proof and a reflection-symmetric termination with a nontrivial fixed-point character. The uniform estimates are analytical.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002046/)

[1] Thorngren and Else, [Gauging Spatial Symmetries and the Classification of Topological Crystalline Phases](https://arxiv.org/abs/1612.00846), §IX, on the boundary question and the fixed-point obstruction to an overly simple criterion.

[2] Shiozaki, Xiong and Gomi, [Generalized homology and Atiyah-Hirzebruch spectral sequence in crystalline symmetry protected topological phenomena](https://arxiv.org/abs/1810.00801), §3.1.1. Their connecting homomorphism already gives the criterion within generalized homology. See also [Crystalline Equivalence Principle for Anomalies](https://arxiv.org/abs/2611.15857).

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), especially §5. This supplies the locality and restriction estimates for ordinary smooth gapped spectral flows.
