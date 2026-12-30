# PC-14441 · Oriented hypersemitoric leaf data with a smooth cusp test

**Partial result.** A marked quotient, oriented partition and phase class reduce the comparison problem to isomorphism of that marked data. The gluing argument assumes a smooth scalar u inducing the partition and suitable local changes g at cusps. I have no independent test for the existence of u and g, or decision invariants for the remaining equivalence problem at focus-focus, hyperbolic, flap and pleat pieces. The general realization and classification questions remain open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014441/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The reduction retains a quotient with slice charts and circle phases. Conditional on scalar data, the proof supplies a relative cusp equation and the obstructions to gluing the circle phases.

The invariant has functional data. Run `python3 -B verify.py` with SymPy for checks of the local identities.

## Sources and scope

- [Hohloch and Palmer](https://arxiv.org/abs/2105.00523), [Efstathiou, Hohloch and Santos](https://arxiv.org/abs/2411.17509), and [Palmer's survey](https://arxiv.org/abs/2510.05337) give the extension problem, the affine invariant and the classification context.
- [Kudryavtseva and Martynchuk](https://arxiv.org/abs/2110.13758) give smooth local and flap invariants by actions. The test below uses a relative differential equation for the precise symplectic model specified by PC-14441.
- The orbit descent method for nondegenerate systems is from [PC-14442](https://github.com/QingyunQian/OpenProblemHunter/tree/16d6b699787a164fb1966fa9f5d8ab9cab1b4386/problems/mathematical-physics/PC-014442-complexity-one). We specialize the chart calculation and extend it to the oriented partition and exact parabolic condition. We also separate an integer obstruction from a real linear one.

Text and data CC BY 4.0. Code Apache-2.0.
