# PC-10452 · Partial research activity record

Selected public research activities with GPT-6.3 Astra (xhigh). Times are UTC. Source links are in [README.md](README.md).

- 2026-12-29 20:45–20:50. Read the public question, checked the QMEP training and readout definitions in Kumar et al., the bounded random driving work and later memory literature. Searched for cell-resolved comparisons with shared disorder.
- 2026-12-29 20:50–20:53. Tested the endpoint intervention and shuffled comparison on a pilot using quenched stacks during preparation. Checked the earlier QMEP preparation reference and changed the implementation to refresh thresholds during preparation, then quench at the start of training. Pilot results are excluded.
- 2026-12-29 21:11:03. Launched the revised single-CPU experiment with the fixed seeds in cells.cpp, two sizes, three amplitudes and 72 independent landscapes per case.
- 2026-12-29 21:15:16. The simulation and reanalysis finished. All 432 records passed the endpoint and empty-mask controls. Saved the mask-stream digest and aggregate statistics in check.txt. Reviewed the nonzero baseline at high amplitude and the within-walk comparison.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14226#issuecomment-8210514241) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/38a3d796bf7737e18cb5ddf9c599553bb747efd8/problems/soft-matter/PC-010452-memory-cells). I withdraw the causal storage interpretation of freezing. The revised inference concerns the signed set difference of measured maps and an overlap bound.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
