# PC-3250 · A particulate East model in which the inactive entropy crosses below the crystal curve

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bounding the active-inactive dynamical phase transition between liquid and stoichiometric crystal configurational entropies](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3250)

**Full solution**. A constructed one-species lattice particle model at fixed pressure with an exactly enumerable crystal, a disordered metastable packing and a bias on favored neighbor separations. The coexistence is at zero bias in the space-time limit.

The active entropy equals that of the metastable liquid. The inactive branch retains a disordered two-spacing entropy $`\log 2`$ per particle. At temperature 0.5 the entropy sequence inactive, crystal, liquid is 0.6931, 0.9183, 1.3587. At 0.2 the inactive entropy is above the crystal value. The proposed bracketing fails even without crystalline order on the inactive branch.

A deliberately constrained one-dimensional lattice fluid, with volume-changing moves and hard segregation between packing sectors. It is not a model of a particular molecular liquid. Entropies are Shannon densities of instantaneous basins in the long-trajectory bulk, not entropy production or counts of distinct basins visited by one frozen trajectory.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
