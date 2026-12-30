# PC-9800 · Public activity record

Partial, redacted record of data sources and research activities. Times in UTC on 29 December 2026. [References](README.md) and [checks](check.txt).

* 22:55–22:56 — Created seven periodic flow histories. Varied damping, number of obstacles, speed, spatial mesh and time step using the same winding protocol.
* 23:03–23:13 — Compared the grid and vortex papers, checked cluster removal order, and evaluated the separate projected work and skew-transfer terms. Temporal growth and the compensated spectral ratio did not agree as a diagnostic.
* 23:14–23:21 — Recomputed with unregularized spectra, paired grid-removal interventions and regularization and band checks. Archived per-snapshot budget columns.
* 23:22–23:24 — Added a second forcing mechanism with six transverse phase impulses. Recorded pre- and post-kick energies separately. These tests produced a larger compensated excess than the continuous obstacle runs.
* 23:36–23:40 — Reviewed the angular Fourier normalization, tested a smooth analytic model core by quadrature, and checked time-integrated residuals, matched starting states and spectral ratios.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14357#issuecomment-8212573441) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/72e67a54f1c871b244623b0a9b1df81f42271a9c/problems/fluid-dynamics/PC-009800-grid-work-and-transfer). The new calculation transforms the field before forming the weighted velocity, differentiates that same observable and regenerates the spectra, budget and vortex diagnostics for all trials. The earlier laboratory-frame tables are superseded.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
