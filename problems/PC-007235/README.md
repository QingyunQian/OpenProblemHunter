# PC-7235 · Absolute-error control for screened interpolation with explicit regular-response derivatives

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7235) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Full solution.** A regular response solve and matched Taylor data yield uniform absolute convergence in the punctured electrostatic chart. A moving-eigenvector, three-density test compares raw and matched response interpolation with raw and matched screened factors. Both matched methods control the near-origin growth. Direct response interpolation is already better on the original dimers.

Finite-basis static insulating response with smooth perturbation inputs. The construction gives a derivative recipe, an absolute-error bound and a target evaluation without a dense Dyson solve. No general numerical accuracy superiority is claimed.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9712#issuecomment-8112305487) proposed the direct-response baseline and the test with moving eigenvectors.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` using NumPy and SciPy. [Recorded results](trace/check.txt) include maximum relative and absolute errors. Final digits can depend on numerical libraries.

## Sources

[Partially screened interaction](https://arxiv.org/abs/2610.41091), [related microscopic dielectric interpolation for the Bethe–Salpeter problem](https://arxiv.org/abs/2611.00928), [DFPT background](https://doi.org/10.1103/RevModPhys.73.515).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9712#issuecomment-8112305487) · [Revised argument](proof.md)
