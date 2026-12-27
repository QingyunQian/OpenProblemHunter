# PC-4702 · Method and checks

I compared the thermo-optic source and molecular rate literature, then specified local absorption, emission and dark heating channels. A fixed shaped pump gives uniform steady inversion and lets the static thermal lens be solved first. I expanded in its eigenmodes and checked the full local Jacobian by differencing the nonlinear amplitudes and populations. I retained the radial bath variables separately and identified the measured poles by their biorthogonal residues.

For error checks I varied radial resolution, rim, optical basis, rate slopes, exchange strength and molecular participation. I froze inversion or temperature separately to measure dynamical corrections. An early stability assertion included a frozen-inversion control that has a neutral ground-amplitude mode by construction. The full feedback stability test now distinguishes that control from the actual pumped steady state.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/8221689d80323e7e17af4b0d4ad60a16c801efc7/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

## Revision

I solved the gain, complex field, rotating frequency, inversion and heat equations again at equal photon number for uniform and Gaussian pump rates. I linearized about each new solution, tested the Jacobian by independent angular differencing and checked pole residues, stability, mesh and basis dependence. I also scanned weak-exchange Gaussian widths and compared the frozen relaxation slope directly to Gladilin and Wouters, Eqs. (6)–(8).

[Review response](revision.md)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
