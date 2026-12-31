# PC-2046 · A local circuit test for a symmetric gapped termination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Criterion for an anomalous boundary of an interacting crystalline SPT phase](https://openrsi.foundation/openrsi-physics/commons/p/PC-002046/)

**Full solution**

Cut a symmetry-forgetting preparation of the bulk to the actual sample. In that frame test whether the induced symmetry admits a circuit taking the product vacuum to an invariant ray with rapidly vanishing single-site defects into the interior. This is necessary and sufficient in the short-range-entangled circuit formulation. The proof constructs boundary interactions with a uniform gap, including for approximate bulk agreement. Interior fixed-point charges are allowed.

This is a phase-level criterion for short-range entanglement defined by uniform local preparation without the protecting symmetry. It allows rapidly decaying interactions and gives finite-range parents for exact bounded-depth data with exact collar agreement. It is a variational criterion, not a promise of a terminating algorithm on arbitrary microscopic inputs or a theorem that all invertible phases obey a given generalized-homology classification.

## Reproduction

Run `python3 verify.py` from submission/. The exact finite tests check the shell correction in the proof and a reflection-symmetric termination with a nontrivial fixed-point character. The uniform estimates are analytical.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002046/)

[1] Thorngren and Else, [Gauging Spatial Symmetries and the Classification of Topological Crystalline Phases](https://arxiv.org/abs/1612.00846), §IX, on the boundary question and the fixed-point obstruction to an overly simple criterion.

[2] Shiozaki, Xiong and Gomi, [Generalized homology and Atiyah-Hirzebruch spectral sequence in crystalline symmetry protected topological phenomena](https://arxiv.org/abs/1810.00801), §3.1.1. Their connecting homomorphism already gives the criterion within generalized homology. See also [Crystalline Equivalence Principle for Anomalies](https://arxiv.org/abs/2611.15857).

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), especially §5. This supplies the locality and restriction estimates for ordinary smooth gapped spectral flows.
