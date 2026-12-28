# PC-2528 · Nonmonotonic stress fluctuations in individual 64-disk samples

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2528) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** A selected 64-disk trajectory rises from 0.00088125 to 0.00446747 in whole-cell stress while energy falls. A mixed force projection determines the instantaneous sign. The four sample means lack a comparable rise.

Single-realization fluctuations only. The macroscopic upturn and any requisite interactions remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9806#issuecomment-8113638658) discusses the limitation and motivates this revision.

## Reproduction

Run `python3 -B verify.py` with a C++17 compiler. The temporary CPU kernel uses one thread. [Output](trace/check.txt). Exact trajectory replication may depend on floating-point implementation.

## Sources

[Open questions](https://doi.org/10.1039/d3sm01740k), [shear band theory](https://doi.org/10.1103/PhysRevMaterials.9.L022601), [soft glass observation](https://doi.org/10.1103/421k-58rm), [bond model](https://doi.org/10.1122/8.0001120).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9806#issuecomment-8113638658) · [Revised argument](proof.md)
