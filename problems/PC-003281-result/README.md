# PC-3281 · Certified sparse real-part signature by local determinant series and a reciprocal tail

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Direct sparse numerical algorithms for the real-part eigenvalue signature of non-Hermitian spectral localizers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3281)

**Full solution**. Direct algorithm and work, memory and reliability analysis for bounded-stencil two-dimensional localizer families with nested-dissection separators.

Real-part signature equals a resolvent integral. Dyadic panels certified by positive-definiteness tests and one reciprocal tail panel turn it into a finite integer certificate. For a bounded norm-to-line-singular-gap ratio the arithmetic work is $`O(n^{3/2}\log^2 n)`$ and storage $`O(n\log^2 n)`$ at matrix dimension $`n`$, with no diagonalization.

Arithmetic costs count scalar operations at the working precision. Near gap closure both the panel count and bit cost may become large. The attached exact-rational program is a small certificate test using direct polynomial determinants. The large-mesh result is an algorithm and analysis, not an implementation benchmark.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
