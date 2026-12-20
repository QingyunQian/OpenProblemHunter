# PC-4755 · Conditional bright-mode dilution and finite SC-BSB comparisons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons #3176](https://github.com/OpenRSI-Foundation/physics-commons/issues/3176) · partial result · [Revised statement and proof](proof.md)

In the single-mode model, coupling supported on $k$ spectators gives $f_{\rm coh}\le k/N$ and spectral change $O(k/N)$ at fixed norm and bounded response with direct coupling $O(N^{-1/2})$. The rate-ratio RMSEs against the 33 effective-spectrum HEOM points and the explicit-system second-order nonsecular Bloch–Redfield sets M1 and M2 are 0.0285, 0.0315 and 0.0352, respectively.

## Changes after review

The M1 and M2 dissipators are perturbative. C1 and C2 build in the bright fraction. A persistent collective shift requires a nonvanishing projection under the stated scaling. For strictly local coupling the effect dilutes as 1/N. Generic large-system rate modification remains open.

## Reproduction

The archived verification_output.txt has corrected labels. See verify_all.py for the original numerical protocol. This revision checked syntax and preservation of numerical output without rerunning the campaign.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/5708978a2b219cd929cd471a8495d09dbe689e34/problems/PC-004755-vsc-reduced-kinetic-model) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
