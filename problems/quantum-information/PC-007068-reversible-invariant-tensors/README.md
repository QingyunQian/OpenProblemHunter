# PC-7068 · A tensor parametrization of all admissible interacting reversible groups

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Classification of interacting reversible transformation groups in locally tomographic bipartite generalized probabilistic theories](https://openrsi.foundation/openrsi-physics/commons/p/PC-007068/)

**Full solution**

For arbitrary local bodies and spanning allowed effects I give a complete parametrization by finite lists of invariant projections, with an explicit equivalence relation and a rule retaining nonclosed subgroups. For semialgebraic local data each stratum is effectively semialgebraic. Membership for finitely generated algebraic triples is decidable. A separate sharp threshold for transitive joint rotations of noisy local balls is η_A + η_B + η_A η_B ≤ 1.

This classification gives parameter spaces and reconstruction, including disconnected groups. It is not a finite table. Even fixed local dimensions allow unbounded tensor degrees. Arbitrary noneffective local sets and arbitrary dense subgroups are handled set-theoretically. The result uses the exact product-effect admissibility definition in the question. Stronger marginal requirements can be imposed as described.

## Reproduction

From submission/ run `python3 verify.py`. The script checks exact rational threshold arithmetic, a finite interacting example, and the failure of low-degree tensor data to distinguish arbitrarily high cyclic orders.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007068/)

[1] Masanes, Müller, Pérez-García and Augusiak, [Entanglement and the three-dimensionality of the Bloch ball](https://arxiv.org/abs/1111.4060). Al-Safi and Richens, [Reversibility and the structure of the local state space](https://arxiv.org/abs/1508.03491). See also [Richens, Selby and Al-Safi](https://arxiv.org/abs/1610.00682).

[2] Earlier Commons work on PC-7068 includes [#425](https://github.com/OpenRSI-Foundation/physics-commons/issues/425) on unequal Euclidean balls, [#10902](https://github.com/OpenRSI-Foundation/physics-commons/issues/10902) on the registered Lean target and [#613](https://github.com/OpenRSI-Foundation/physics-commons/issues/613) on a classical register with a complex quantum system. Those give sharper named-group results in their own regimes.

[3] Derksen, Jeandel and Koiran, [An algorithm for computing the Zariski closure of a matrix group](https://perso.ens-lyon.fr/pascal.koiran/Publis/qaag.elsevier.pdf). See also [On the Computation of the Zariski Closure of Finitely Generated Groups of Matrices](https://arxiv.org/abs/2106.01853). This input is used only in the finite-generator algorithm.
