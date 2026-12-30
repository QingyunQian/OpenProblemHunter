# PC-13642 · An adverse stress and displacement test for Gaussian filtering

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013642/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13516#issuecomment-8204216701) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/cfc981c27d52684711a20622d53a421701818135/problems/fluid-dynamics/PC-013642-uncertainty-transfer)

**Partial result.** The exact field condition restates the filter identity. In the Galerkin example even an optimized scalar accounts poorly for the projected excess force. The residual norm fraction is 0.828–0.928 at six snapshots, while shell powers can agree early. Matched low-mode tracers also disagree with isotropic sweeping.

Conditional identities and a negative test at low resolution. A dynamical explanation of the reported high-resolution filtering remains open.

The review called for testing the actual excess-stress vector. I add an exact projection lower bound, a direct measurement including forcing, and a distinct relative-displacement diagnostic.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy. In [check.txt](check.txt) the stress rows give time, three norms, optimal coefficient, residual fraction and relative field error. The probes rows give time, RMS, eigenvalue ratio, minimum and maximum characteristic moduli and the Gaussian comparator.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013642/)

- [Vela-Martín, The uncertainty cascade in isotropic turbulence](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/uncertainty-cascade-in-isotropic-turbulence/D5A3EB00170F36B52136A729ECF25224), §§2–3, on the forcing, ensemble construction and Gaussian filtering observation.
- [Random sweeping discussion, §3.3](https://arxiv.org/pdf/2205.02588) and [Gorbunova et al., Spatio-temporal correlations in 3D homogeneous isotropic turbulence](https://arxiv.org/abs/2102.02858), for the related two-time decorrelation mechanism. The ensemble here is at a common forecast time.

Text and data CC BY 4.0. Code Apache-2.0.
