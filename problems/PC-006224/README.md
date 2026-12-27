# PC-6224 · Cooling and recoil of a screened Janus sphere from a common Maxwell response

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6224) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For the specified 100 nm Drude gold and polar dielectric benchmark the initial power is about 26 pW and axial recoil about -8.5e-25 N. Cooling from 600 to 300.3 K takes about 1.8 s with drift about 1.2 nm/s toward the dielectric. The estimated photon drag time exceeds 1e11 s.

Same dissipative volume solve for the energy and momentum moments, integrated through cooling. Extinction from that solve bounds bath drag including elastic scattering.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy and SciPy. [Mesh, extinction and trajectory output](trace/check.txt).

Full numerical benchmark for the stated constitutive laws and deterministic axial drift. Mesh and interface tests give an empirical sensitivity, without a certified continuum error. A rotating particle and environmental gas require separate modeling.

## Sources

[Milton et al.](https://arxiv.org/abs/2405.15061), [related weak-response calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/9943).
