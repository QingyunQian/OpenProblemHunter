# PC-9600 · A dynamical robustness measure on factorizations and an exact limit on intrinsic selection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical weighting of coexisting quasi-classical subsystem factorizations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9600)

**Full solution**. Finite closed systems with fixed ordered factor dimensions. A conditional principle for assigning weights, plus symmetry and nonuniqueness theorems for what the Hamiltonian alone can select.

Weight each tensor structure by the volume-averaged survival of product purity. The resulting probability measure is basis invariant, computable by spectral pinching, and distinguishes two interacting structures with complete pointer bases by a density ratio of $`16/15`$. No Hamiltonian-only covariant rule can distinguish a structure from its images under the commutant. For two nontrivial factors it cannot even pick a single ordered structure deterministically.

The robustness axiom is a proposed physical preference. Closed-system unitarity does not imply unique prior odds. The weighting is over subsystem algebras and makes no assumption about a spatial partition, an observer or an actual initial state.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
