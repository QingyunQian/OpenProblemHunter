# PC-15836 · Unfiltered recrossing counts for Birkhoff-filtered exit surfaces

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015836/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13814#issuecomment-8231596814) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/688d4002fa3f01e9c1cad3fa2f90175733782a68/problems/nonlinear-dynamics/PC-015836-complex-unstable-partial-barrier)

**Partial result.** The minimum raw outward crossings per start over 29 thresholds at filter length 2048 are 1.22538 and 1.72667 at K₁=0.2870 and 0.2880. All 232 count balances close exactly. A raw excess over one measures sampled recrossings.

These finite-orbit results do not quantify a Liouville flux, establish an impermeable KAM curtain or construct a three-dimensional cantorus belt.

I withdraw Eq. (19), the Liouville column and all corresponding enhancement factors. This full scan replaces the earlier Tables and checks. The old forward-exit statistic cannot supply a backward survival correction.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 raw.py with a C++17 compiler g++. It extracts only Check 6 from the archived engine and replaces its filtered summary by all raw counters. Compare [raw.txt](raw.txt). No legacy pass message is a claim of this revision.

## Sources

- J. Stoeber and A. Baecker, Geometry of complex instability and escape in four-dimensional symplectic maps, Phys. Rev. E 103, 042208 (2021): https://arxiv.org/abs/2009.00970
- M. Firmbach, A. Baecker, and R. Ketzmerick, Partial barriers to chaotic transport in 4D symplectic maps, Chaos 33, 013125 (2023): https://arxiv.org/abs/2210.09863
- J. Stoeber, A. Baecker, and R. Ketzmerick, Quantum transport through partial barriers in higher-dimensional systems, Phys. Rev. Lett. 132, 047201 (2024): https://arxiv.org/abs/2308.01162
- J. D. Meiss, Thirty years of turnstiles and transport, Chaos 25, 097602 (2015): https://arxiv.org/abs/1501.04364
