# PC-7138 · Finite-window signed Elsässer budgets with a nonstationary comparison run

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007138/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14320#issuecomment-8211670612) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c4d370ed477bd74dcc91d2ed7638a59662381ef7/problems/plasma/PC-007138-signed-elsasser-budget)

**Partial result.** In one full-forcing trajectory the weak velocity-dominated subset supplies 0.4499 of the total normalized real moment 0.4961. The direct uniform-guide energy contribution vanishes shell by shell, even when guide exchange dominates the signed residual budget. In the comparison trajectory the shell-5 energy grows by a factor of 17.62 across the four blocks.

The result concerns finite-window balances. I withdraw the slope contrast as evidence for a forcing effect. Separating propagation in a locally varying Alfvén speed from all other magnetic nonlinearities remains open.

The new block audit measures the drift identified in review. Cho and Lazarian studied forcing and condensation. The contribution here is the signed decomposition with the storage term retained.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The input is [check.txt](check.txt), the archived simulation output. The earlier programs and their printed interpretations are historical. Only the revised conclusions in [proof.md](proof.md) apply.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-007138/)

[Skalidis et al.](https://arxiv.org/abs/2512.11973) report forced weakly compressible residual spectra. [Cho and Lazarian](https://arxiv.org/abs/2612.27571) compare guide-plane forcing and inverse transfer. [Lazarian and Cho](https://arxiv.org/abs/2612.27583) describe velocity condensation. [Skalidis](https://arxiv.org/abs/2607.15347) treats the geometry of second-order Elsässer statistics. The new calculations resolve simultaneous signed transfers and measure the difference between excluding modes from the diagnostic and excluding them from the forcing.

Text and data CC BY 4.0. Code Apache-2.0.
