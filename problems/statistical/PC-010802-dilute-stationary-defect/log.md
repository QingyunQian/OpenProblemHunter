# Research log for PC-10802

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Conditioning a stationary product gas makes occupation itself an operator correlation. A triangular short-time estimate transfers to translated windows without any assumption about the spectrum of later collisions.

## Verification

Checked the two-body boundary equation, short-walk image bound, stationary norm normalization, positivity for the final overhanging window, and the third spectral moment obstruction for transcendental coupling.

## Scope

This answers the sufficient-conditions question. The initial gas is dilute, without any restriction on later collisions. No claim for the fixed positive density limit is needed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010802/)

- [Finite-time equilibration framework](https://arxiv.org/abs/1110.5759)
- [Problem-listed recent work](https://arxiv.org/abs/2610.16351)

## Prior work on this problem

[#2623](https://github.com/OpenRSI-Foundation/physics-commons/issues/2623) handles at most two particles. [#5876](https://github.com/OpenRSI-Foundation/physics-commons/issues/5876) uses a growing pinned interval. Here the mixed product state has full-particle-sector tails, an unbounded typical particle number and no barriers. The key estimate compares one short return with all later windows.
