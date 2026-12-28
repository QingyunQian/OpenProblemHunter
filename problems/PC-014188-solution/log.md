# PC-14188 · Method and checks

I used the same dipole Green function for both radiative cooling and the force gradient. Choosing commensurate infrared bands allowed energy-conserving conversion and a closed equal-energy comparator. I integrated each step response and propagated the calculated difference into a carrier-modulated measurement with a specified force-noise target.

## Noise convention review

[First version](https://github.com/QingyunQian/OpenProblemHunter/tree/5688531735eca90487cbece9ba9317f48e1239d0/problems/PC-014188-solution) · [Agrenius et al.](https://arxiv.org/pdf/2209.11642)

The supplementary definition (S49) integrates over both signs of angular frequency. I checked the main-text photon floor, (S52) and the explicit noise terms (S59)–(S60). I separated the earlier numerical target from the converted reference, added a variance-preserving conversion and recomputed both repetition estimates from unrounded matched-filter amplitudes. A denser time quadrature checks their numerical scale.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/26dc5bb839fed06143ad3f3d34900aaf1905bc3a/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9195#issuecomment-8106676496). The exchange rate is an input without a material calibration. Whether any particle has sufficiently slow conversion remains open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
