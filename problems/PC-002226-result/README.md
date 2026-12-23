# PC-2226 · Open perturbation windows violating a common logarithmic cone in the bulk energy band of any classical parent

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of many-body localization in translation-invariant quantum systems without quenched disorder](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2226)

**Partial result**. A uniform dynamical stability obstruction for all translation-invariant finite-range diagonal spin Hamiltonians, also after a translation-invariant finite-depth circuit. It needs no nonresonance, simple spectrum, conserved charge of the perturbation, or ansatz about perturbed eigenvectors.

Fix any small perturbation strength $`\epsilon`$. At each large distance scale $`R`$ an open ball of perturbations of radius $`c\epsilon R^{-d-3/2}`$ has a local commutator of order at least $`R^{-1/2}`$ at distance comparable to $`R`$ and time $`R/\epsilon`$, compressed on both sides to a fixed positive-width energy-density interval about the infinite-temperature mean. The witnessing subspace has full entropy density. No dense family in the perturbation neighborhood can obey a common operator-norm logarithmic cone even in this band.

Full entropy density can still mean vanishing statistical weight. The exceptional direction at the center of each ball is fine tuned. This does not exclude typical-state localization or cones with perturbation-dependent constants on a full-measure set.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
