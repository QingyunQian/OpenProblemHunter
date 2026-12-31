# PC-14927 · Identical condensate data admit different orders and different critical spectra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Direct continuous transitions and universality classes for SymTFT-constructed anyon proliferation transitions](https://openrsi.foundation/openrsi-physics/commons/p/PC-014927/)

**Partial result**

There is no single-valued decision from $(\mathcal T,A)$. With the same two gauged Ising fields and the same endpoints, quadratic paths give either one continuous transition or two with an intermediate toric code. A local controller gives an exact first-order path and also works for the doubled-Fibonacci diagonal condensate. Even a specified computable boundary path admits no general decision algorithm in the precision-oracle model.

The negative result concerns the requested general decision and assignment of a fixed point. It uses the single gauged Ising transition given in the question. The first-order construction is a different boundary action from the bare Fibonacci string-tension or a particular Chern–Simons–Higgs trajectory. It makes no prediction for those fixed dynamics. The computability statement explicitly specifies its input model. No general classification of specified strongly coupled actions is claimed.

## Reproduction

From submission/ run `python3 verify.py`. Exact rational arithmetic checks the interpolation identities, positive domain-wall penalty and a local electric-condensation endpoint on a small lattice. The proof uses no extrapolated finite-size exponents.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014927/)

[1] [Proliferation Transitions for Non-Abelian Anyons](https://arxiv.org/abs/2608.12303) and [The SymTFT and Quantum Phases of Matter](https://arxiv.org/abs/2611.21715). The symmetry boundary bears the matter dynamics while the slab bulk and physical face stay fixed.

[2] [Field theories and critical excitations at anyon condensation transitions](https://arxiv.org/abs/2610.28148), especially the split mass discussion in §II and doubled-Fibonacci string tension example. [Self-dual Higgs transitions](https://arxiv.org/abs/2601.20945) and [the statement discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/7671) describe a distinct dynamical question.

[3] Kos, Poland, Simmons-Duffin and Vichi, [Precision Islands in the Ising and O(N) Models](https://arxiv.org/abs/1603.04436) for illustrative estimates of the three-dimensional Ising dimensions. No numerical exponent is used to locate a crossing.

[4] Levin and Wen, [String-net condensation](https://arxiv.org/abs/cond-mat/0404617), for the commuting-projector endpoints.
