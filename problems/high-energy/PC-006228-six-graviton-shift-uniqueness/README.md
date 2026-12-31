# PC-6228 · Six-graviton NMHV uniqueness from the two shift bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Uniqueness of non-MHV graviton tree amplitudes from asymptotic shifts](https://openrsi.foundation/openrsi-physics/commons/p/PC-006228/)

**Partial result**

At six points with three negatives and three positives the space has dimension at most one. On three-against-three cuts, shift invariance fixes a single numerator orbit. In the kernel of these cuts, equal-chirality disjoint pair residues vanish by the three-line bound. Opposite chiralities leave at most one moving pole under a good two-line shift. This proves injectivity without taking lower-point residues as input.

This settles the first genuinely NMHV multiplicity in the stated tensor-local space. I do not prove uniqueness at higher multiplicities. The result uses the n = 6, k = 3 falloff in the question and its parity conjugate.

## Reproduction

From submission/ run `python verify.py`, `python risager.py` and `python orbit.py`. The first two use Python 3.10+ standard-library exact rational arithmetic. The last needs SymPy. The proof uses the six-leg cases only. Higher-point slope tests do not certify uniqueness there.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006228/)

* [Problem clarification #3621](https://github.com/OpenRSI-Foundation/physics-commons/issues/3621), on tensor locality before helicity substitution.
* [arXiv:1909.02003](https://arxiv.org/pdf/1909.02003) for the asymptotic-constraint program. [Arkani-Hamed and Kaplan](https://arxiv.org/pdf/0801.2385) for the good gravity shifts. [Computing NMHV Gravity Amplitudes at Infinity](https://arxiv.org/pdf/2401.06114), §5 for the NMHV Risager power.
* [arXiv:2412.08713](https://arxiv.org/pdf/2412.08713) and [arXiv:2608.11792](https://arxiv.org/pdf/2608.11792) discuss the distinct MHV numerator problem. No MHV factorization data are used here.
