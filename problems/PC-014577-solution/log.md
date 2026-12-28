# PC-14577 · Method and checks

I considered how to detect a neutral branch using number-conserving probes. Energy rather than linear density has a two-Majorana matrix element. I normalized the spectral sum by transition energy squared, removed the one-current contribution, and tested whether different edge velocities and thermal intercepts cancel using explicit oscillator occupations. I used a conditional interedge-splitting criterion for the width estimate.

## Readout budget review

[First version](https://github.com/QingyunQian/OpenProblemHunter/tree/d0e034f44499bcb450baccec4e3c68b8cb9c1bf9/problems/PC-014577-solution) · [Reverse preparation example](https://arxiv.org/pdf/2210.10919)

I separated the counting precision of one transition from the precision of the projected moments. I propagated calibrated block noise from microscopic images and the shared baseline through the signed spectral weights. I checked the four relative phase combinations, the absolute phase cycle, the Schur remainder and the two simultaneous contrasts. I also evaluated an independent binary-readout design using reverse state preparation for a resolved neutral line. These design budgets depend on calibration and purity. They use no experimental ladder data.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/05d43a36ad573bf21a18490c3fba42e02dedfc06/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9301#issuecomment-8107589390). Conditional proposal only. The strip phase, width, couplings and spectral isolation have not been established by a microscopic calculation. The oscillator numbers are predictions under those assumptions.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
