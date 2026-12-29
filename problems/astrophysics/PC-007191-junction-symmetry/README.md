# PC-7191 · A conditional envelope for the entrainment-induced neutron junction current only

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7191) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/9a9d8e97b2b8f174786d9147dd6e13617b4f238e/problems/astrophysics/PC-007191-junction-symmetry) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12055#issuecomment-8175258232)

**Partial result.** For the assumed g=.01, ε=.03 and London depth 60 fm, the transverse entrainment contribution has a width- and conductivity-uniform bound of 5.77 × 10¹⁶ W. At ε=.15 and 228 fm the bound is 1.91 × 10¹⁹ W at the same g and rises quadratically in g.

This concerns the specified projected neutron source only. It does not bound the proton-pair flux-tube channel in Eqs. (16), (17) and (24), or decide whether the star can be heated.

## After review

Separated the sources and evaluated the coupling at which the envelope ceases to exclude the comparison power. The inputs specify an example, without microphysical calibration.

[Proof](proof.md) · [Checks](checks.md) · [Record](log.md) · [Sources](sources.md)

Run with Python 3 standard library and a single thread for each numerical library.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
