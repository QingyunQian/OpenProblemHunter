# PC-15681 · Zero-mode sensitivity of a periodic half-torus reference

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15681) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** Changing only the uniform oscillator frequency from 1/L to r/L shifts the asymptotic second Rényi constant per free real field by log[(1+rV)/(1+V)] − (log r)/2 with V = log(2)/(2π). The matched constant even changes sign. I give the capacity proof and compare two infrared prescriptions through L=768.

The quoted free O(3) benchmark γ ≈ 2.25 remains unexplained. The result addresses the oscillator prescription only.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9838#issuecomment-8114144610) identifies the discrepancy with the comparison attributed to [arXiv:1611.01847](https://arxiv.org/abs/1611.01847).

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. See [output](trace/check.txt). The tests compare dense and decomposed cuts and directly check the determinant response.

## Sources

[Song et al.](https://scipost.org/SciPostPhys.17.1.010), [ordinary and special cuts](https://arxiv.org/abs/2601.12365), [bilayer defect](https://arxiv.org/abs/2605.00104).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9838#issuecomment-8114144610) · [Revised argument](proof.md)
