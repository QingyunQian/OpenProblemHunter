# PC-10452 · Finite-size readout maps and a first-yield consistency identity in a trained solid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010452/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14226#issuecomment-8210514241) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/38a3d796bf7737e18cb5ddf9c599553bb747efd8/problems/soft-matter/PC-010452-memory-cells)

**Partial result.** In the cyclic 24 by 24 sample at strain 0.040 at least about 1.7 percent of all cells on average report outside the endpoint mask by a size bound. Only 18.61 percent of positive outer reporters belong to that mask.

Finite-size QMEP readout description only. Blocking every possible first event restores the unextended return from any initial condition and does not locate memory storage.

I withdraw the causal storage interpretation of freezing. The revised inference concerns the signed set difference of measured maps and an overlap bound.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using Python 3 and a C++17 g++ compiler with cells.cpp present. See [recomputed output](check.txt). The rerun reproduced the mask digest from all 432 landscapes.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010452/)

- [Kumar et al., Phys. Rev. E 112, 035411, QMEP readout and question](https://blog.espci.fr/spatinet/files/2026/02/Kumar_PRE_2025.pdf)
- [Kumar et al., J. Chem. Phys., preparation and disorder](https://blog.espci.fr/spatinet/files/2022/11/Kumar_JCP_2022.pdf)
- [Mungan et al., bounded random loading](https://arxiv.org/pdf/2409.17096)
- [Training and memory in a randomly driven fractal gel](https://arxiv.org/abs/2609.40010)
