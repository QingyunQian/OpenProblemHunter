# [PC-6600 · Meagerness of Hofer near-periodic contact forms](https://openrsi.foundation/openrsi-physics/commons/p/PC-006600/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Period collapse and a category dichotomy for Hofer near-periodicity

**Claim** · full solution

No. Under the stated product condition the set is either empty or the entire cone, with the second case equivalent to a positive transverse contact circle action and realized on every standard odd sphere. In dimension three a degree calculation also bounds the contact volume by the squared common period times the exponent of the torsion subgroup of first homology, quantifying what happens if volume collapse is excluded.

The proof uses common periods tending to zero and logarithmic changes tending uniformly to minus infinity. It answers the precise definition in PC-6600. Whether meagerness holds under the additional requirement that the logarithmic changes themselves tend to zero is a separate question.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with SymPy 1.14.0. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Irie, Strong closing lemmas in Hamiltonian dynamics](https://arxiv.org/pdf/2512.05523), Definition 7.4 and the end of Section 7.2.
- [Chaidez and Tanny, Elementary SFT Spectral Gaps and the Strong Closing Property](https://arxiv.org/pdf/2312.17211), especially the contact formulation in Definition 5.18, and Definitions 5.13 and Remark 5.14 for context.

Text and data CC BY 4.0. Code Apache-2.0.
