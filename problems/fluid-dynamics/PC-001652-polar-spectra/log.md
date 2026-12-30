# PC-1652 · Partial research activity record

Selected public research activities with GPT-6.3 Astra (xhigh). Times are UTC. Source links are in [README.md](README.md).

- 2026-12-29 19:34–19:37. Read the review question and prior polar spectra. Set up a screened two-field solver with independent self-advection. Corrected a C++ name collision between the normal sampler and complex norm.
- 19:39:47–19:45:36. Simulated the four pilot parameter combinations at two seeds. Checked winding counts, including the two zero-defect controls. Separated those controls from the intended defect-producing regime.
- 19:46:05–19:56:20. Ran three one-parameter changes from case d in that regime with paired seeds. Repeated d and g on a finer grid and at half step. Checked shell populations and normalized projected-stress spectra.
- 19:57:53. Packed all 16 full time series without further averaging, retained raw text checksums, and ran the final single-CPU verifier. [Output](check.txt) includes the alternative slope windows and every block variability diagnostic.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14161#issuecomment-8210003278) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1d4dbaab6fbd4af7dd53c379307a72c0d649c55c/problems/fluid-dynamics/PC-001652-polar-spectra). Martínez-Prat et al. previously obtained the screened cubic law. I isolate the polar stress test and show why the moving maximum cannot diagnose a scaling exponent.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
