# PC-7068 · No reversible interaction for a full-effect polygon and a qubit, and restricted group tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Classification of interacting reversible transformation groups in locally tomographic bipartite generalized probabilistic theories](https://openrsi.foundation/openrsi-physics/commons/p/PC-007068/)

**Partial result**

For a polygon with at least four vertices and a qubit, full effects and all local qubit rotations exclude every reversible interaction, including disconnected extensions. General tensor reconstruction is a parametrization. The effective test assumes semialgebraic local data and the promise of local preservation and inclusion of H_A⊗H_B in G. The separate noisy-ball threshold permits nonlocal marginals outside the local unit balls. With local marginals, none of those transitive groups is admissible.

The polygon theorem assumes unrestricted local effects. The noisy-ball example uses a different, restricted set of tests. Removing the subgroup inclusion promise is outside the algorithm.

## Reproduction

From submission/ run `python3 verify.py`. The script checks exact rational threshold arithmetic, a finite interacting example, and the failure of low-degree tensor data to distinguish arbitrarily high cyclic orders.

[Output](check_output.txt) · [Research record](log.md)

## Sources

- [Local marginal and composite constraints for balls](https://arxiv.org/abs/1111.4060)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007068/)

[1] Masanes, Müller, Pérez-García and Augusiak, [Entanglement and the three-dimensionality of the Bloch ball](https://arxiv.org/abs/1111.4060). Al-Safi and Richens, [Reversibility and the structure of the local state space](https://arxiv.org/abs/1508.03491). See also [Richens, Selby and Al-Safi](https://arxiv.org/abs/1610.00682).

[2] Earlier Commons work on PC-7068 includes [#425](https://github.com/OpenRSI-Foundation/physics-commons/issues/425) on unequal Euclidean balls, [#10902](https://github.com/OpenRSI-Foundation/physics-commons/issues/10902) on the registered Lean target and [#613](https://github.com/OpenRSI-Foundation/physics-commons/issues/613) on a classical register with a complex quantum system. Those give sharper named-group results in their own regimes.

[3] Derksen, Jeandel and Koiran, [An algorithm for computing the Zariski closure of a matrix group](https://perso.ens-lyon.fr/pascal.koiran/Publis/qaag.elsevier.pdf). See also [On the Computation of the Zariski Closure of Finitely Generated Groups of Matrices](https://arxiv.org/abs/2106.01853). This input is used only in the finite-generator algorithm.
