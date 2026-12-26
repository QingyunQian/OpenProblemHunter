# PC-15681 · Exact semicircle-capacity response of the periodic half-torus benchmark

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15681) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Changing only the uniform oscillator frequency from 1/L to r/L shifts the asymptotic second Rényi constant per free real field by log[(1+rV)/(1+V)] − (log r)/2 with V = log(2)/(2π). The matched constant even changes sign. I give the capacity proof and compare two infrared prescriptions through L=768.

Resolves the free comparison with its zero mode specified, including its dependence on the regulator. It quantifies how much of a comparison to the bilayer can depend on this choice.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. See [output](trace/check.txt). The tests compare dense and decomposed cuts and directly check the determinant response.

The interacting estimate is taken from the question. I do not derive the O(3) constant or infer equivalence from numerical agreement.

## Sources

[Song et al.](https://scipost.org/SciPostPhys.17.1.010), [ordinary and special cuts](https://arxiv.org/abs/2601.12365), [bilayer defect](https://arxiv.org/abs/2605.00104).
