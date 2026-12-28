# PC-4650 · Method and checks

I chose principal axes at 45 degrees to permit an exact off-diagonal stress and unforced affine motion. A sticking-energy expansion showed the need to control transverse buckling. I used a Schur complement to compute the threshold and assembled real-space matrices to check the mode calculation. I then inverted the stress to compare fixed-load and fixed-strain limits.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/9baa3dcf450fbe354a387491a7f7b57b849e98d8/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9073#issuecomment-8105195961). The cap on sliding never activates on the affine path. The path is rate independent by construction, the rate test ensures local contraction, and reversal unloads an elastic compression at most 0.01. Generation of fragile states in disordered shear is open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
