# PC-9616 · Continuous torsion bounds and loss of localization under larger measurement errors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009616/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13419#issuecomment-8203458275) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/31222ffcd1ef9ecdf8f43ca311281cf35a0a67a7/problems/biophysics/PC-009616-ensemble-certificates)

**Partial result.** In a synthetic torsion model, error 1e-6 per normalized reading confines the left population to [0.39618,0.40280]. At 1e-4 and 1e-3 certified outer ranges widen to [0.22674,0.52270] and [0.11933,0.64232]. At either larger error all mass may lie outside both radius-1/8 neighborhoods.

A semialgebraic inference procedure with a synthetic one-torsion demonstration. Recovery from real macromolecular data is open.

The support argument uses Richter and is related to Owhadi et al. The contribution is the geometry-specific rational certificate and the new inner and outer population bounds.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SymPy, NumPy and SciPy. Check the [rational certificates](check.txt). Different LP versions can return alternative feasible witnesses.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-009616/)

[Mattingly et al.](https://arxiv.org/abs/2606.14449), [maximum occurrence](https://pubmed.ncbi.nlm.nih.gov/20822180/), [Di Dio and Schmüdgen](https://arxiv.org/abs/1809.00584).

[Owhadi et al., Optimal Uncertainty Quantification, Theorem 4.1](https://arxiv.org/abs/1009.0679)

Text and data CC BY 4.0. Code Apache-2.0.
