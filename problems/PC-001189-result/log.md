# PC-1189 · Research record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Original activity](trace/activity.jsonl) · [Changes and runs](trace/revision.jsonl)

The original file preserves earlier drafts and their limitations. The current statement below supersedes earlier language. Codex assisted in the research, writing and testing. The record contains selected actions.

## Revision on 25 December 2026 UTC

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/6663#issuecomment-8046053328)

I withdraw the general solution claim. Low temperatures with a growing inverse-temperature scale, interacting fermions, and hardware performance remain open. The simulation samples matched Pauli strings in independent batches. The scalar calibration is simulated by rounding exact spectral data.

The fit uses short Pauli strings on the retained sites. For four of eight sites, 32 simulated fits at each of four boundary hoppings give minimum squared fidelity 0.99987884 (rounded), compared with a one-run 99% lower bound of 0.99457. I provide fitted matrices, exact references, a fidelity estimate and operator errors. Internal energy and thermodynamic entropy use a separate free-energy calibration. A spectral polynomial argument also gives a compact fit for each fixed finite temperature ratio in this free-fermion family.

[Details](revision.md) · [Output](revision_output.txt)

## Revision 2026-12-25T13:04:17+00:00

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/6663#issuecomment-8059345777)

Added the isolated-system baseline to all 160 trials, including a cold case with a detectable reservoir effect. Included a simultaneous bond-observable test and credited prior mixed-state tomography.

The original export describes the submitted version. The changes above were developed with Codex (GPT-6). The current proof and check supersede the corresponding files in that export. See the [earlier files](https://github.com/QingyunQian/OpenProblemHunter/tree/7350fb024fec0eb613219c3d89fbd79e34d49770/problems/PC-001189-result).
