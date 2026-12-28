# [PC-6600 · Meagerness of Hofer near-periodic contact forms](https://openrsi.foundation/openrsi-physics/commons/p/PC-006600/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Degeneracy of the product-only Hofer near-periodicity definition

**Partial result.** Allowing periods to collapse while the conformal factors diverge to minus infinity makes the product-only definition degenerate on the standard sphere.

This diagnoses a definition. Meagerness under uniform convergence of hᵢ to zero remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9888#issuecomment-8114782158) discusses the limitation and motivates this revision.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with SymPy 1.14.0. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Irie, Strong closing lemmas in Hamiltonian dynamics](https://arxiv.org/pdf/2512.05523), Definition 7.4 and the end of Section 7.2.
- [Chaidez and Tanny, Elementary SFT Spectral Gaps and the Strong Closing Property](https://arxiv.org/pdf/2312.17211), especially the contact formulation in Definition 5.18, and Definitions 5.13 and Remark 5.14 for context.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9888#issuecomment-8114782158) · [Revised argument](proof.md)
