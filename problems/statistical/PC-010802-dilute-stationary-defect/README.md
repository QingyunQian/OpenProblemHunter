# PC-10802 · Polynomial local equilibration in interacting chains with a diverging number of particles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-time equilibration bounds from locality in interacting spin lattices](https://openrsi.foundation/openrsi-physics/commons/p/PC-010802/)

**Full solution**

On a periodic XXZ chain with arbitrary fixed density interaction, start from an occupied site in a Bernoulli gas of density p tending to zero, with Np allowed to diverge. For every fixed region containing that site I prove a translated-window mean trace-distance bound C[log(2+W)/W + p W]^(1/4) to the same ring’s infinite-time average, for T≥W and W≤cN. Times and sufficient sizes are polynomial for p=N^(−α), 0<α<1.

This answers the sufficient-conditions question. The initial gas is dilute, without any restriction on later collisions. No claim for the fixed positive density limit is needed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010802/)

- [Finite-time equilibration framework](https://arxiv.org/abs/1110.5759)
- [Problem-listed recent work](https://arxiv.org/abs/2610.16351)

## Prior work on this problem

[#2623](https://github.com/OpenRSI-Foundation/physics-commons/issues/2623) handles at most two particles. [#5876](https://github.com/OpenRSI-Foundation/physics-commons/issues/5876) uses a growing pinned interval. Here the mixed product state has full-particle-sector tails, an unbounded typical particle number and no barriers. The key estimate compares one short return with all later windows.
